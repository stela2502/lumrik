use crate::cellrep::{
    AlignmentGeometry, BamFeatureEvidence, BamFeatureSequenceParts, CellEvidence, CellEvidenceVdj,
    EvidenceId, MapperEvidence, RawBamFeatureEvidence, RawCellEvidence, SequencePart,
};
use crate::index::{SegmentKind, VdjIndex};
use crate::recombination::{
    process_chain_work_report, rescue_missing_constants_from_bam,
    rescue_missing_constants_from_bam_with_report,
    rescue_missing_constants_from_bam_with_report_and_progress, ChainWork, Recombination,
    RecombinationEvidenceRescanProgress, RecombinationEvidenceRescanReport,
};
use anyhow::{Context, Result};
use int_to_dna::IntToDna;
use rayon::prelude::*;
use run_stats::RunStats;
use rust_htslib::bam::record::{Aux, Cigar};
use rust_htslib::bam::{self, Read};
use sc_primer::ReadTagRecord;
use scdata::CellHash;
use std::collections::{HashMap, HashSet};
use std::path::Path;
use std::time::{Duration, Instant};

const EVIDENCE_BATCH_SIZE: usize = 1_000_000;
const UNMAPPED_IGH_SEED_LEN: usize = 13;
const UNMAPPED_IGH_MIN_J_SEEDS: usize = 2;
const UNMAPPED_IGH_MIN_J_SEED_SPAN: usize = UNMAPPED_IGH_SEED_LEN;
const UNMAPPED_IGH_MIN_HARVEST_SEEDS: usize = 2;
const UNMAPPED_CANDIDATE_BATCH_SIZE: usize = 100_000;

#[derive(Debug, Clone)]
struct BamFetchRegion {
    chromosome: String,
    start: u32,
    end: u32,
}

fn merged_vdj_fetch_regions(index: &VdjIndex) -> Vec<BamFetchRegion> {
    let mut by_chr = HashMap::<String, Vec<(u32, u32)>>::new();
    for segment in &index.segments {
        by_chr
            .entry(segment.chromosome.clone())
            .or_default()
            .push((segment.start, segment.end));
    }

    let mut out = Vec::new();
    for (chromosome, mut spans) in by_chr {
        spans.sort_unstable_by_key(|&(start, end)| (start, end));
        let mut merged = Vec::<(u32, u32)>::new();
        for (start, end) in spans {
            if let Some(last) = merged.last_mut() {
                if start <= last.1 {
                    last.1 = last.1.max(end);
                    continue;
                }
            }
            merged.push((start, end));
        }
        out.extend(merged.into_iter().map(|(start, end)| BamFetchRegion {
            chromosome: chromosome.clone(),
            start,
            end,
        }));
    }
    out.sort_by(|a, b| (&a.chromosome, a.start, a.end).cmp(&(&b.chromosome, b.start, b.end)));
    out
}

enum BamInput {
    Sequential(bam::Reader),
    Indexed {
        reader: bam::IndexedReader,
        regions: Vec<BamFetchRegion>,
        next_region: usize,
        active_region: bool,
        unmapped_started: bool,
        done: bool,
    },
}

impl BamInput {
    fn open(path: &Path, index: &VdjIndex) -> Result<Self> {
        match bam::IndexedReader::from_path(path) {
            Ok(reader) => Ok(Self::Indexed {
                reader,
                regions: merged_vdj_fetch_regions(index),
                next_region: 0,
                active_region: false,
                unmapped_started: false,
                done: false,
            }),
            Err(_) => Ok(Self::Sequential(
                bam::Reader::from_path(path)
                    .with_context(|| format!("opening {}", path.display()))?,
            )),
        }
    }

    fn set_threads(&mut self, threads: usize) -> Result<()> {
        match self {
            Self::Sequential(reader) => reader.set_threads(threads),
            Self::Indexed { reader, .. } => reader.set_threads(threads),
        }
        .context("configuring multithreaded BAM decoding")
    }

    fn header(&self) -> bam::HeaderView {
        match self {
            Self::Sequential(reader) => reader.header().to_owned(),
            Self::Indexed { reader, .. } => reader.header().to_owned(),
        }
    }

    fn next_record(&mut self, record: &mut bam::Record) -> Option<Result<()>> {
        match self {
            Self::Sequential(reader) => {
                reader.read(record).map(|result| result.map_err(Into::into))
            }
            Self::Indexed {
                reader,
                regions,
                next_region,
                active_region,
                unmapped_started,
                done,
            } => loop {
                if *done {
                    return None;
                }
                if *active_region {
                    if let Some(result) = reader.read(record) {
                        return Some(result.context("reading indexed V(D)J BAM region"));
                    }
                    *active_region = false;
                }
                if *next_region < regions.len() {
                    let region = &regions[*next_region];
                    *next_region += 1;
                    if reader
                        .fetch((
                            region.chromosome.as_bytes(),
                            region.start as i64,
                            region.end as i64,
                        ))
                        .is_err()
                    {
                        continue;
                    }
                    *active_region = true;
                    continue;
                }
                if !*unmapped_started {
                    *unmapped_started = true;
                    if let Err(error) = reader.fetch(bam::FetchDefinition::Unmapped) {
                        eprintln!(
                            "[nelrune vdj] indexed BAM unmapped fetch unavailable; skipping unmapped IGH rescue: {}",
                            error
                        );
                        *done = true;
                        return None;
                    }
                    *active_region = true;
                    continue;
                }
                *done = true;
                return None;
            },
        }
    }
}

#[derive(Debug, Clone, Copy, Default)]
pub struct BamIngestTiming {
    pub bam_read: Duration,
    pub evidence_processing: Duration,
}

#[derive(Debug, Clone)]
struct UnmappedReadCandidate {
    cell_id: u64,
    id: EvidenceId,
    bases: Vec<u8>,
    qualities: Vec<u8>,
    umi: Option<Vec<u8>>,
    is_last_in_template: bool,
    is_secondary: bool,
    is_supplementary: bool,
}

#[derive(Default)]
struct SeedSupport {
    distinct: HashSet<Vec<u8>>,
    min_read_pos: usize,
    max_read_pos: usize,
    initialized: bool,
}

impl SeedSupport {
    fn observe(&mut self, seed: &[u8], read_pos: usize) {
        self.distinct.insert(seed.to_vec());
        if self.initialized {
            self.min_read_pos = self.min_read_pos.min(read_pos);
            self.max_read_pos = self.max_read_pos.max(read_pos);
        } else {
            self.min_read_pos = read_pos;
            self.max_read_pos = read_pos;
            self.initialized = true;
        }
    }

    fn distinct_hits(&self) -> usize {
        self.distinct.len()
    }

    fn start_span(&self) -> usize {
        self.max_read_pos.saturating_sub(self.min_read_pos)
    }
}

/// Exact IGH germline seeds used only for the deferred unmapped-read rescue.
///
/// BAM ingestion deliberately retains every barcoded unmapped record without
/// deciding whether it is receptor evidence. After the mapped evidence pass is
/// complete, candidates are searched in parallel. Admission is strict and
/// IGHJ-driven: at least two distinct J-specific seeds must support the same J
/// segment across a real span of the read. Once admitted, V/D/J/C support is
/// harvested more broadly and handed to the ordinary CellEvidenceVdj compactor.
struct UnmappedIghSeeds {
    by_seed: HashMap<Vec<u8>, Vec<crate::index::SegmentId>>,
    j_specific_by_seed: HashMap<Vec<u8>, Vec<crate::index::SegmentId>>,
}

impl UnmappedIghSeeds {
    fn new(index: &VdjIndex) -> Self {
        let mut all_vdj_by_seed = HashMap::<Vec<u8>, Vec<crate::index::SegmentId>>::new();
        for segment in &index.segments {
            if segment.sequence.len() < UNMAPPED_IGH_SEED_LEN {
                continue;
            }
            for seed in segment.sequence.windows(UNMAPPED_IGH_SEED_LEN) {
                let ids = all_vdj_by_seed.entry(seed.to_vec()).or_default();
                if !ids.contains(&segment.id) {
                    ids.push(segment.id);
                }
            }
        }

        let mut by_seed = HashMap::<Vec<u8>, Vec<crate::index::SegmentId>>::new();
        for kind in [
            SegmentKind::V,
            SegmentKind::D,
            SegmentKind::J,
            SegmentKind::C,
        ] {
            for segment in index.segments_for(crate::index::Chain::Igh, kind) {
                if segment.sequence.len() < UNMAPPED_IGH_SEED_LEN {
                    continue;
                }
                for seed in segment.sequence.windows(UNMAPPED_IGH_SEED_LEN) {
                    let ids = by_seed.entry(seed.to_vec()).or_default();
                    if !ids.contains(&segment.id) {
                        ids.push(segment.id);
                    }
                }
            }
        }

        let j_specific_by_seed = all_vdj_by_seed
            .into_iter()
            .filter_map(|(seed, ids)| {
                let all_igh_j = ids.iter().all(|id| {
                    index.segment(*id).is_some_and(|segment| {
                        segment.chain == crate::index::Chain::Igh && segment.kind == SegmentKind::J
                    })
                });
                all_igh_j.then_some((seed, ids))
            })
            .collect();

        Self {
            by_seed,
            j_specific_by_seed,
        }
    }

    fn rescue_candidate(
        &self,
        candidate: UnmappedReadCandidate,
        index: &VdjIndex,
    ) -> Option<(u64, BamFeatureEvidence)> {
        let reverse = crate::index::reverse_complement(&candidate.bases);

        let forward_j = self.j_support(&candidate.bases);
        let reverse_j = self.j_support(&reverse);
        let (read_is_reverse_to_transcript, mut support, j_support) =
            if self.has_strong_j(&forward_j) {
                (false, self.all_support(&candidate.bases), forward_j)
            } else if self.has_strong_j(&reverse_j) {
                (true, self.all_support(&reverse), reverse_j)
            } else {
                return None;
            };
        // Preserve every J segment that passed the strict admission gate even
        // if family-shared seeds make its broad-support count less impressive.
        for (id, j) in j_support {
            support.entry(id).or_insert(j);
        }

        let mut segment_ids = Vec::new();
        for kind in [
            SegmentKind::V,
            SegmentKind::D,
            SegmentKind::J,
            SegmentKind::C,
        ] {
            let best = support
                .iter()
                .filter(|(id, evidence)| {
                    evidence.distinct_hits() >= UNMAPPED_IGH_MIN_HARVEST_SEEDS
                        && index.segment(**id).is_some_and(|s| s.kind == kind)
                })
                .map(|(_, evidence)| evidence.distinct_hits())
                .max()
                .unwrap_or(0);
            if best == 0 {
                continue;
            }
            segment_ids.extend(support.iter().filter_map(|(id, evidence)| {
                (evidence.distinct_hits() == best
                    && index.segment(*id).is_some_and(|s| s.kind == kind))
                .then_some(*id)
            }));
        }
        segment_ids.sort_unstable();
        segment_ids.dedup();
        if !segment_ids
            .iter()
            .any(|id| index.segment(*id).is_some_and(|s| s.kind == SegmentKind::J))
        {
            return None;
        }

        let mappings = segment_ids
            .into_iter()
            .map(|segment_id| {
                let segment_is_reverse = index
                    .segment(segment_id)
                    .is_some_and(|segment| matches!(segment.strand, crate::index::Strand::Minus));
                MapperEvidence {
                    segment_id,
                    alignment: AlignmentGeometry {
                        tid: -1,
                        start: 0,
                        end: 0,
                        // summarize_chain_work converts mapper orientation back
                        // to transcript orientation by XORing the segment strand.
                        is_reverse: read_is_reverse_to_transcript ^ segment_is_reverse,
                        is_secondary: candidate.is_secondary,
                        is_supplementary: candidate.is_supplementary,
                        mapq: 0,
                        ref_blocks: Vec::new(),
                    },
                }
            })
            .collect();
        let cell_id = candidate.cell_id;
        let part = SequencePart {
            bases: candidate.bases,
            qualities: candidate.qualities,
        };
        let mut sequence_parts = BamFeatureSequenceParts::default();
        if candidate.is_last_in_template {
            sequence_parts.r2 = Some(part);
        } else {
            sequence_parts.r1 = Some(part);
        }

        Some((
            cell_id,
            BamFeatureEvidence {
                id: candidate.id,
                sequence: sequence_parts,
                umi: candidate.umi,
                mappings,
                intronic_constant_segments: Vec::new(),
            },
        ))
    }

    fn has_strong_j(&self, support: &HashMap<crate::index::SegmentId, SeedSupport>) -> bool {
        support.values().any(|evidence| {
            evidence.distinct_hits() >= UNMAPPED_IGH_MIN_J_SEEDS
                && evidence.start_span() >= UNMAPPED_IGH_MIN_J_SEED_SPAN
        })
    }

    fn j_support(&self, sequence: &[u8]) -> HashMap<crate::index::SegmentId, SeedSupport> {
        self.support_from_table(sequence, &self.j_specific_by_seed)
    }

    fn all_support(&self, sequence: &[u8]) -> HashMap<crate::index::SegmentId, SeedSupport> {
        self.support_from_table(sequence, &self.by_seed)
    }

    fn support_from_table(
        &self,
        sequence: &[u8],
        table: &HashMap<Vec<u8>, Vec<crate::index::SegmentId>>,
    ) -> HashMap<crate::index::SegmentId, SeedSupport> {
        let mut support = HashMap::<crate::index::SegmentId, SeedSupport>::new();
        if sequence.len() < UNMAPPED_IGH_SEED_LEN {
            return support;
        }
        for (read_pos, seed) in sequence.windows(UNMAPPED_IGH_SEED_LEN).enumerate() {
            if let Some(ids) = table.get(seed) {
                for &id in ids {
                    support.entry(id).or_default().observe(seed, read_pos);
                }
            }
        }
        support
    }
}

fn bam_umi(record: &bam::Record) -> Option<Vec<u8>> {
    // External single-cell BAMs normally carry corrected/raw UMI tags.
    for tag in [b"UB", b"UR"] {
        if let Ok(Aux::String(umi)) = record.aux(tag) {
            if !umi.is_empty() {
                return Some(umi.as_bytes().to_vec());
            }
        }
    }

    // Native Lumrik mapper BAMs retain the complete ReadTagRecord in the QNAME.
    // The quantifier already restores CB/UB from this metadata; sc-vdj reads the
    // mapper BAM directly, so recover the UMI here instead of silently losing it.
    let qname = std::str::from_utf8(record.qname()).ok()?;
    let read_tag = ReadTagRecord::from_qname(qname).ok()?;
    (!read_tag.umi_seq.is_empty()).then_some(read_tag.umi_seq)
}

pub trait BamIdentityResolver {
    fn cell(&self, record: &bam::Record) -> Option<String>;
}
#[derive(Debug, Clone, Copy, Default)]
pub struct NelruneIdentityResolver;
fn normalize_bam_cell_barcode(cell: &str) -> &str {
    // Cell Ranger appends the GEM-group identifier to corrected CB tags
    // (for example ACGT...-1).  Lumrik stores DNA barcodes as 2-bit values,
    // so keep only the DNA barcode while accepting any numeric GEM group.
    if let Some((barcode, gem_group)) = cell.rsplit_once('-') {
        if !barcode.is_empty()
            && !gem_group.is_empty()
            && gem_group.bytes().all(|base| base.is_ascii_digit())
        {
            return barcode;
        }
    }
    cell
}

impl BamIdentityResolver for NelruneIdentityResolver {
    fn cell(&self, record: &bam::Record) -> Option<String> {
        if let Ok(Aux::String(s)) = record.aux(b"CB") {
            return Some(normalize_bam_cell_barcode(s).to_string());
        }
        let fields: Vec<_> = record.qname().split(|b| *b == b'|').collect();
        decode_hex_ascii(fields.get(1).copied()?)
    }
}

#[derive(Debug, Clone)]
pub struct VdjRunnerConfig {
    pub min_sequence_overlap: usize,
}
impl Default for VdjRunnerConfig {
    fn default() -> Self {
        Self {
            min_sequence_overlap: 12,
        }
    }
}

#[derive(Debug, Clone, Copy, Default)]
pub struct BamIngestProgress {
    pub bam_records: usize,
    pub bam_read_time: Duration,
    pub allowed_cell_records: usize,
    pub receptor_overlap_records: usize,
    pub unmapped_candidates: usize,
    pub unmapped_igh_admitted: usize,
    pub unmapped_igh_rescued_cells: usize,
    pub unmapped_igh_v_mappings: usize,
    pub unmapped_igh_d_mappings: usize,
    pub unmapped_igh_j_mappings: usize,
    pub unmapped_igh_c_mappings: usize,
}

#[derive(Debug, Default)]
struct UnmappedIghRescueStats {
    candidates: usize,
    admitted: usize,
    rescued_cells: HashSet<u64>,
    v_mappings: usize,
    d_mappings: usize,
    j_mappings: usize,
    c_mappings: usize,
}

impl UnmappedIghRescueStats {
    fn add_assign(&mut self, other: Self) {
        self.candidates = self.candidates.saturating_add(other.candidates);
        self.admitted = self.admitted.saturating_add(other.admitted);
        self.rescued_cells.extend(other.rescued_cells);
        self.v_mappings = self.v_mappings.saturating_add(other.v_mappings);
        self.d_mappings = self.d_mappings.saturating_add(other.d_mappings);
        self.j_mappings = self.j_mappings.saturating_add(other.j_mappings);
        self.c_mappings = self.c_mappings.saturating_add(other.c_mappings);
    }

    fn progress(
        &self,
        bam_records: usize,
        allowed_cell_records: usize,
        receptor_overlap_records: usize,
        bam_read_time: Duration,
    ) -> BamIngestProgress {
        BamIngestProgress {
            bam_records,
            bam_read_time,
            allowed_cell_records,
            receptor_overlap_records,
            unmapped_candidates: self.candidates,
            unmapped_igh_admitted: self.admitted,
            unmapped_igh_rescued_cells: self.rescued_cells.len(),
            unmapped_igh_v_mappings: self.v_mappings,
            unmapped_igh_d_mappings: self.d_mappings,
            unmapped_igh_j_mappings: self.j_mappings,
            unmapped_igh_c_mappings: self.c_mappings,
        }
    }
}

pub struct VdjRunner {
    pub index: VdjIndex,
    pub evidence: CellEvidenceVdj,
    pub cell_names: HashMap<u64, String>,
    pub config: VdjRunnerConfig,
    flush_id: u32,
    threads: usize,
}
impl VdjRunner {
    pub fn new(index: VdjIndex, config: VdjRunnerConfig) -> Self {
        Self {
            index,
            evidence: CellEvidenceVdj::new(),
            cell_names: HashMap::new(),
            config,
            flush_id: 0,
            threads: 1,
        }
    }
    pub fn set_threads(&mut self, threads: usize) {
        self.threads = threads.max(1);
    }

    fn consume_unmapped_candidate_batch(
        &mut self,
        candidates: &mut Vec<UnmappedReadCandidate>,
        seeds: &UnmappedIghSeeds,
        pool: Option<&rayon::ThreadPool>,
        run_stats: &mut RunStats,
    ) -> UnmappedIghRescueStats {
        if candidates.is_empty() {
            return UnmappedIghRescueStats::default();
        }

        let batch = std::mem::replace(
            candidates,
            Vec::with_capacity(UNMAPPED_CANDIDATE_BATCH_SIZE),
        );
        let candidate_count = batch.len();
        let rescue_one = |candidate: UnmappedReadCandidate| {
            let id = candidate.id;
            let result = seeds.rescue_candidate(candidate, &self.index);
            crate::cell_report::event(id, "unmapped_rescue", if result.is_some() { "YES" } else { "NO" }, || "strict IGH J-seed admission".into());
            result
        };
        let rescued: Vec<(u64, BamFeatureEvidence)> = if let Some(pool) = pool {
            pool.install(|| batch.into_par_iter().filter_map(rescue_one).collect())
        } else {
            batch.into_iter().filter_map(rescue_one).collect()
        };

        let mut stats = UnmappedIghRescueStats {
            candidates: candidate_count,
            admitted: rescued.len(),
            ..Default::default()
        };
        let mut rescued_cells = HashSet::new();
        for (cell_id, feature) in &rescued {
            rescued_cells.insert(*cell_id);
            for mapping in &feature.mappings {
                match self.index.segment(mapping.segment_id).map(|s| s.kind) {
                    Some(SegmentKind::V) => stats.v_mappings = stats.v_mappings.saturating_add(1),
                    Some(SegmentKind::D) => stats.d_mappings = stats.d_mappings.saturating_add(1),
                    Some(SegmentKind::J) => stats.j_mappings = stats.j_mappings.saturating_add(1),
                    Some(SegmentKind::C) => stats.c_mappings = stats.c_mappings.saturating_add(1),
                    None => {}
                }
            }
        }
        stats.rescued_cells = rescued_cells;

        if !rescued.is_empty() {
            self.evidence.consume_batch(
                rescued,
                &self.index,
                self.config.min_sequence_overlap,
                run_stats,
            );
        }
        stats
    }

    pub fn read_bam<P: AsRef<Path>, R: BamIdentityResolver>(
        &mut self,
        path: P,
        resolver: &R,
    ) -> Result<usize> {
        self.read_bam_with_progress(path, resolver, |_, _, _| {})
    }

    pub fn read_bam_with_progress<P, R, F>(
        &mut self,
        path: P,
        resolver: &R,
        progress: F,
    ) -> Result<usize>
    where
        P: AsRef<Path>,
        R: BamIdentityResolver,
        F: FnMut(BamIngestProgress, &CellEvidenceVdj, &VdjIndex),
    {
        self.read_bam_with_progress_for_cells(path, resolver, None, progress)
    }

    /// Read receptor evidence while optionally restricting ingestion to a
    /// preliminary set of valid cell IDs. The allowed set is only a gate: it
    /// does not pre-populate CellEvidenceVdj. Cells enter CellHash only after
    /// an allowed BAM record contributes actual receptor evidence.
    pub fn read_bam_with_progress_for_cells<P, R, F>(
        &mut self,
        path: P,
        resolver: &R,
        allowed_cells: Option<&HashSet<u64>>,
        progress: F,
    ) -> Result<usize>
    where
        P: AsRef<Path>,
        R: BamIdentityResolver,
        F: FnMut(BamIngestProgress, &CellEvidenceVdj, &VdjIndex),
    {
        let mut run_stats = RunStats::new(None, 0.0, 0);
        self.read_bam_with_progress_for_cells_limited(
            path,
            resolver,
            allowed_cells,
            None,
            &mut run_stats,
            progress,
        )
        .map(|(records, _)| records)
    }

    /// As `read_bam_with_progress_for_cells`, but optionally stop the initial
    /// evidence pass after `max_bam_records`. The limit is a soft record cap:
    /// once reached, records belonging to the current physical query are kept
    /// together and ingestion stops before the next query.
    pub fn read_bam_with_progress_for_cells_limited<P, R, F>(
        &mut self,
        path: P,
        resolver: &R,
        allowed_cells: Option<&HashSet<u64>>,
        max_bam_records: Option<usize>,
        run_stats: &mut RunStats,
        mut progress: F,
    ) -> Result<(usize, BamIngestTiming)>
    where
        P: AsRef<Path>,
        R: BamIdentityResolver,
        F: FnMut(BamIngestProgress, &CellEvidenceVdj, &VdjIndex),
    {
        let mut reader = BamInput::open(path.as_ref(), &self.index)?;
        if self.threads > 1 {
            reader.set_threads(self.threads)?;
        }
        let header = reader.header();
        let mut n = 0usize;
        let mut bam_records = 0usize;
        let mut primary = 0usize;
        let mut cellular = 0usize;
        let mut unmapped = 0usize;
        let mut unique = 0usize;
        let mut multi = 0usize;
        let mut unknown_nh = 0usize;
        let indexed = matches!(&reader, BamInput::Indexed { .. });
        let mut allowed_cell_records = 0usize;
        let mut unmapped_rescue = UnmappedIghRescueStats::default();
        let mut entry = 0u32;
        let mut batch = CellHash::<RawCellEvidence>::new();
        let mut batch_records = 0usize;
        let contig_names: Vec<String> = (0..header.target_count())
            .map(|tid| String::from_utf8_lossy(header.tid2name(tid)).into_owned())
            .collect();
        let mut unmapped_candidates =
            Vec::<UnmappedReadCandidate>::with_capacity(UNMAPPED_CANDIDATE_BATCH_SIZE);
        let unmapped_igh_seeds = UnmappedIghSeeds::new(&self.index);
        let unmapped_pool = (self.threads > 1).then(|| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(self.threads)
                .build()
                .expect("building sc-vdj unmapped rescue Rayon pool")
        });

        // Mapper BAMs emit the records belonging to one physical query together.
        // Keep only the immediately preceding query key so paired/supplementary
        // records share an EvidenceId without retaining a BAM-sized QNAME map.
        // A full batch is flushed only when a new query begins, so one physical
        // fragment is never split merely because it crossed the evidence-batch boundary.
        let mut last_query: Option<(u64, Vec<u8>)> = None;
        let mut current_evidence_id: Option<EvidenceId> = None;
        let mut timing = BamIngestTiming::default();

        let mut rec = bam::Record::new();
        loop {
            let read_started = Instant::now();
            let next = reader.next_record(&mut rec);
            timing.bam_read += read_started.elapsed();
            let Some(result) = next else {
                break;
            };
            result?;
            let cell = resolver.cell(&rec);

            let query_key = cell.as_ref().map(|cell| {
                (
                    IntToDna::new(cell.as_bytes()).into_u64(),
                    rec.qname().to_vec(),
                )
            });

            // Keep all records from one physical query together. This can exceed
            // the requested cap by a handful of records, but never splits paired
            // or supplementary evidence across the artificial boundary.
            if max_bam_records.is_some_and(|limit| bam_records >= limit)
                && query_key.as_ref() != last_query.as_ref()
            {
                break;
            }

            bam_records = bam_records.saturating_add(1);
            // Count primary records, not secondary alignments of the same read.
            if !rec.is_secondary() && !rec.is_supplementary() {
                primary += 1;
                cellular += usize::from(cell.is_some());
                if rec.is_unmapped() {
                    unmapped += 1;
                } else {
                    let nh = match rec.aux(b"NH") {
                        Ok(Aux::I8(v)) => i64::from(v),
                        Ok(Aux::U8(v)) => i64::from(v),
                        Ok(Aux::I16(v)) => i64::from(v),
                        Ok(Aux::U16(v)) => i64::from(v),
                        Ok(Aux::I32(v)) => i64::from(v),
                        Ok(Aux::U32(v)) => i64::from(v),
                        _ => 0,
                    };
                    match nh {
                        1 => unique += 1,
                        2.. => multi += 1,
                        _ => unknown_nh += 1,
                    }
                }
            }
            let Some(cell) = cell else {
                continue;
            };
            let (cell_id, query_name) = query_key.expect("resolved BAM cell has query key");
            let query_key = (cell_id, query_name);

            if last_query.as_ref() != Some(&query_key) {
                if batch_records >= EVIDENCE_BATCH_SIZE {
                    let full = std::mem::replace(&mut batch, CellHash::new());
                    batch_records = 0;
                    let processing_started = Instant::now();
                    let (accepted, batch_stats) = self.evidence.consume_raw_batch(
                        full,
                        &contig_names,
                        &self.index,
                        self.config.min_sequence_overlap,
                    );
                    n = n.saturating_add(accepted);
                    run_stats.merge(&batch_stats);
                    timing.evidence_processing += processing_started.elapsed();
                    progress(
                        unmapped_rescue.progress(
                            bam_records,
                            allowed_cell_records,
                            n,
                            timing.bam_read,
                        ),
                        &self.evidence,
                        &self.index,
                    );
                }
                if unmapped_candidates.len() >= UNMAPPED_CANDIDATE_BATCH_SIZE {
                    let processing_started = Instant::now();
                    let rescue = self.consume_unmapped_candidate_batch(
                        &mut unmapped_candidates,
                        &unmapped_igh_seeds,
                        unmapped_pool.as_ref(),
                        run_stats,
                    );
                    timing.evidence_processing += processing_started.elapsed();
                    n = n.saturating_add(rescue.admitted);
                    unmapped_rescue.add_assign(rescue);
                    progress(
                        unmapped_rescue.progress(
                            bam_records,
                            allowed_cell_records,
                            n,
                            timing.bam_read,
                        ),
                        &self.evidence,
                        &self.index,
                    );
                }
                last_query = Some(query_key);
                current_evidence_id = None;
            }

            // Do not ask STAR to decide whether an unmapped molecule deserves
            // to participate in receptor discovery. Retain every barcoded
            // unmapped record now; classify it only after the mapped evidence
            // pass, in parallel, against the receptor index. This also bypasses
            // the preliminary exonic-cell gate for genuinely rescued cells.
            let report_detail = || format!("qname={} umi={:?} tid={} pos0={} cigar={} flags={} seq={}", String::from_utf8_lossy(rec.qname()), bam_umi(&rec).map(|u| String::from_utf8_lossy(&u).into_owned()), rec.tid(), rec.pos(), rec.cigar(), rec.flags(), String::from_utf8_lossy(&rec.seq().as_bytes()));
            if rec.is_unmapped() {
                let id = *current_evidence_id.get_or_insert_with(|| {
                    let id = EvidenceId {
                        flush: self.flush_id,
                        entry,
                    };
                    entry = entry.wrapping_add(1);
                    id
                });
                crate::cell_report::record(cell_id, Some(id), "DEFERRED", report_detail);
                unmapped_candidates.push(UnmappedReadCandidate {
                    cell_id,
                    id,
                    bases: rec.seq().as_bytes(),
                    qualities: rec.qual().to_vec(),
                    umi: bam_umi(&rec),
                    is_last_in_template: rec.is_last_in_template(),
                    is_secondary: rec.is_secondary(),
                    is_supplementary: rec.is_supplementary(),
                });
                self.cell_names.entry(cell_id).or_insert(cell);
                continue;
            }

            if allowed_cells.is_some_and(|allowed| !allowed.contains(&cell_id)) {
                crate::cell_report::record(cell_id, None, "NO_exonic_gate", report_detail);
                continue;
            }
            allowed_cell_records = allowed_cell_records.saturating_add(1);

            let tid = rec.tid();
            if tid < 0 {
                crate::cell_report::record(cell_id, None, "NO_invalid_tid", report_detail);
                continue;
            }

            let id = *current_evidence_id.get_or_insert_with(|| {
                let id = EvidenceId {
                    flush: self.flush_id,
                    entry,
                };
                entry = entry.wrapping_add(1);
                id
            });

            crate::cell_report::record(cell_id, Some(id), "QUEUED", report_detail);

            // The serial BAM path deliberately records only facts already present
            // in the BAM. Receptor/index interpretation happens after the batch
            // boundary in the CellHash Rayon loop.
            batch
                .entry_cell(cell_id)
                .or_default()
                .records
                .push(RawBamFeatureEvidence {
                    id,
                    umi: bam_umi(&rec),
                    tid,
                    pos: rec.pos().max(0) as u32,
                    cigar: rec.cigar().iter().copied().collect(),
                    bases: rec.seq().as_bytes(),
                    qualities: rec.qual().to_vec(),
                    is_last_in_template: rec.is_last_in_template(),
                    is_reverse: rec.is_reverse(),
                    is_secondary: rec.is_secondary(),
                    is_supplementary: rec.is_supplementary(),
                    mapq: rec.mapq(),
                });
            batch_records = batch_records.saturating_add(1);
            self.cell_names.entry(cell_id).or_insert(cell);
        }

        if !batch.cells_are_empty() {
            let processing_started = Instant::now();
            let (accepted, batch_stats) = self.evidence.consume_raw_batch(
                batch,
                &contig_names,
                &self.index,
                self.config.min_sequence_overlap,
            );
            n = n.saturating_add(accepted);
            run_stats.merge(&batch_stats);
            timing.evidence_processing += processing_started.elapsed();
            progress(
                unmapped_rescue.progress(bam_records, allowed_cell_records, n, timing.bam_read),
                &self.evidence,
                &self.index,
            );
        }

        if !unmapped_candidates.is_empty() {
            let processing_started = Instant::now();
            let rescue = self.consume_unmapped_candidate_batch(
                &mut unmapped_candidates,
                &unmapped_igh_seeds,
                unmapped_pool.as_ref(),
                run_stats,
            );
            timing.evidence_processing += processing_started.elapsed();
            n = n.saturating_add(rescue.admitted);
            unmapped_rescue.add_assign(rescue);
            progress(
                unmapped_rescue.progress(bam_records, allowed_cell_records, n, timing.bam_read),
                &self.evidence,
                &self.index,
            );
        }

        // The complete BAM (including the final unmapped-rescue batch) is now
        // consumed. Fold every remaining 1..19-read model-local refinement
        // buffer exactly once before reconstruction starts.
        let processing_started = Instant::now();
        self.evidence.flush_pending_refinement(
            &self.index,
            self.config.min_sequence_overlap,
            run_stats,
        );
        timing.evidence_processing += processing_started.elapsed();

        self.flush_id = self.flush_id.wrapping_add(1);
        for (key, value) in [
            ("records", bam_records), ("primary", primary),
            ("cellular", cellular), ("unmapped", unmapped),
            ("unique", unique), ("multi", multi), ("unknown_nh", unknown_nh),
            ("indexed", usize::from(indexed)),
            ("limited", usize::from(max_bam_records.is_some())),
        ] {
            run_stats.report_n(format!("vdj.input.{key}"), value);
        }
        Ok((n, timing))
    }
    /// Re-scan the retained BAM with cell-specific reconstructed receptor baits.
    ///
    /// This independently rediscovers receptor reads and records direct
    /// receptor-to-constant linkage support. Missing constant calls may be
    /// filled when one constant segment has uniquely stronger direct support.
    pub fn rediscover_receptor_linkage_from_bam<P: AsRef<Path>, R: BamIdentityResolver>(
        &self,
        path: P,
        resolver: &R,
        calls: &mut [(u64, Vec<Recombination>)],
    ) -> Result<usize> {
        rescue_missing_constants_from_bam(path, resolver, &self.index, calls, self.threads)
    }

    pub fn rediscover_receptor_linkage_from_bam_with_report<
        P: AsRef<Path>,
        R: BamIdentityResolver,
    >(
        &self,
        path: P,
        resolver: &R,
        calls: &mut [(u64, Vec<Recombination>)],
    ) -> Result<RecombinationEvidenceRescanReport> {
        rescue_missing_constants_from_bam_with_report(
            path,
            resolver,
            &self.index,
            calls,
            self.threads,
        )
    }

    pub fn rediscover_receptor_linkage_from_bam_with_report_and_progress<P, R, F>(
        &self,
        path: P,
        resolver: &R,
        calls: &mut [(u64, Vec<Recombination>)],
        max_bam_records: Option<usize>,
        progress: F,
    ) -> Result<RecombinationEvidenceRescanReport>
    where
        P: AsRef<Path>,
        R: BamIdentityResolver,
        F: FnMut(RecombinationEvidenceRescanProgress),
    {
        rescue_missing_constants_from_bam_with_report_and_progress(
            path,
            resolver,
            &self.index,
            calls,
            self.threads,
            max_bam_records,
            progress,
        )
    }

    pub fn rescue_missing_constants_from_bam<P: AsRef<Path>, R: BamIdentityResolver>(
        &self,
        path: P,
        resolver: &R,
        calls: &mut [(u64, Vec<Recombination>)],
    ) -> Result<usize> {
        rescue_missing_constants_from_bam(path, resolver, &self.index, calls, self.threads)
    }

    pub fn rescue_missing_constants_from_bam_with_report<P: AsRef<Path>, R: BamIdentityResolver>(
        &self,
        path: P,
        resolver: &R,
        calls: &mut [(u64, Vec<Recombination>)],
    ) -> Result<RecombinationEvidenceRescanReport> {
        rescue_missing_constants_from_bam_with_report(
            path,
            resolver,
            &self.index,
            calls,
            self.threads,
        )
    }
    pub fn receptor_evidence_cells(&self) -> [(crate::index::Chain, usize); 7] {
        crate::index::Chain::ALL.map(|chain| {
            let evidence_cells = self
                .evidence
                .cells()
                .filter(|(_, cell)| {
                    let v_mappings = cell.segment_mappings(chain, SegmentKind::V);
                    let j_mappings = cell.segment_mappings(chain, SegmentKind::J);
                    qualifies_reconstruction_candidate(v_mappings, j_mappings)
                })
                .count();
            (chain, evidence_cells)
        })
    }

    pub fn identify(&self) -> Vec<(u64, Vec<Recombination>)> {
        self.identify_with_report(&mut RunStats::new(None, 0.0, 0))
    }

    pub fn identify_with_report(&self, stats: &mut RunStats) -> Vec<(u64, Vec<Recombination>)> {
        // Every cell with receptor evidence is allowed into reconstruction;
        // support depth is reported rather than used as a population-level gate.
        let cells: Vec<_> = self.evidence.cells().collect();
        let process_cell = |(cell_id, cell): (u64, &CellEvidence)| {
            let mut counters = Vec::new();
            let recombinations = cell
                .chains(&self.index)
                .into_iter()
                .flat_map(|chain| {
                    let mut counts = std::collections::BTreeMap::new();
                    let calls = process_chain_work_report(ChainWork {
                        cell,
                        index: &self.index,
                        chain,
                        min_overlap: self.config.min_sequence_overlap,
                    }, &mut counts);
                    counters.push((chain, counts));
                    calls
                })
                .collect::<Vec<_>>();
            (cell_id, recombinations, counters)
        };

        let mut out = if self.threads > 1 {
            rayon::ThreadPoolBuilder::new()
                .num_threads(self.threads)
                .build()
                .expect("building sc-vdj Rayon pool")
                .install(|| cells.into_par_iter().map(process_cell).collect::<Vec<_>>())
        } else {
            cells.into_iter().map(process_cell).collect::<Vec<_>>()
        };
        if std::env::var_os("LUMRIK_VDJ_DEBUG_FAILED").is_some() {
            let chain = crate::index::Chain::Igh;
            let failed: HashSet<u64> = out.iter()
                .filter(|(_, calls, counters)| !calls.iter().any(|r| r.chain == chain)
                    && counters.iter().any(|(c, _)| *c == chain))
                .map(|(id, _, _)| *id).collect();
            if let Some((id, cell)) = self.evidence.cells()
                .filter(|(id, _)| failed.contains(id))
                .max_by_key(|(id, cell)| (cell.reconstruction_records(chain), std::cmp::Reverse(*id)))
            {
                crate::recombination::dump_failed_cell(id, cell, &self.index, chain);
            } else {
                eprintln!("VDJ_DEBUG: no failed IGH cell found");
            }
        }
        out.sort_by_key(|x| x.0);
        out.into_iter().map(|(id, calls, counters)| {
            for (chain, counts) in counters {
                for (key, n) in counts {
                    stats.report_n(format!("vdj.reconstruction.{}.{key}", chain.as_str().to_ascii_lowercase()), n);
                }
            }
            (id, calls)
        }).collect()
    }
}

fn qualifies_reconstruction_candidate(v_mappings: usize, j_mappings: usize) -> bool {
    // Direct V+J evidence remains sufficient.  V-only cells are also allowed
    // when V support is repeated, because fragmented receptor reconstruction can
    // recover a J that was not directly mapped in the first pass.  Requiring at
    // least two V mappings keeps singleton/ambient V hits out of the expensive
    // reconstruction population.
    v_mappings > 0 && (j_mappings > 0 || v_mappings >= 2)
}

#[cfg(test)]
mod runner_tests {
    use super::{
        qualifies_reconstruction_candidate, UnmappedIghSeeds, UnmappedReadCandidate,
        UNMAPPED_IGH_SEED_LEN,
    };
    use crate::cellrep::EvidenceId;
    use crate::index::{Chain, SegmentKind, Strand, VdjIndex, VdjSegment};
    use rust_htslib::bam;
    use rust_htslib::bam::record::Aux;
    use sc_primer::ReadTagRecord;

    #[test]
    fn bam_umi_recovers_native_lumrik_qname() {
        let tag = ReadTagRecord::new(
            "read-1".to_string(),
            None,
            b"ACGTACGT",
            b"IIIIIIII",
            b"GATTAC",
            b"IIIIII",
        );
        let mut record = bam::Record::new();
        record.set_qname(tag.extend_qname("read-1").as_bytes());
        assert_eq!(super::bam_umi(&record), Some(b"GATTAC".to_vec()));
    }

    #[test]
    fn bam_umi_prefers_aux_tag_over_qname() {
        let tag = ReadTagRecord::new(
            "read-1".to_string(),
            None,
            b"ACGTACGT",
            b"IIIIIIII",
            b"GATTAC",
            b"IIIIII",
        );
        let mut record = bam::Record::new();
        record.set_qname(tag.extend_qname("read-1").as_bytes());
        record.push_aux(b"UB", Aux::String("CCCCCC")).unwrap();
        assert_eq!(super::bam_umi(&record), Some(b"CCCCCC".to_vec()));
    }

    fn test_segment(name: &str, kind: SegmentKind, sequence: &[u8]) -> VdjSegment {
        VdjSegment {
            id: 0,
            name: name.to_string(),
            transcript_id: name.to_string(),
            gene_id: name.to_string(),
            chain: Chain::Igh,
            kind,
            chromosome: "chr12".to_string(),
            start: 0,
            end: sequence.len() as u32,
            strand: Strand::Plus,
            exon_blocks: vec![(0, sequence.len() as u32)],
            coding_start: (kind == SegmentKind::V).then_some(0),
            sequence: sequence.to_vec(),
        }
    }

    #[test]
    fn unmapped_igh_rescue_is_j_gated_and_harvests_v_support() {
        let v = b"ACGTTGCAACCTGATCGTACCGATGCTAGCATGGA";
        let j = b"TTGACCGTATCGGATCCGATGACCTGGA";
        let index = VdjIndex::from_segments(vec![
            test_segment("IGHV-test", SegmentKind::V, v),
            test_segment("IGHJ-test", SegmentKind::J, j),
        ])
        .unwrap();
        let seeds = UnmappedIghSeeds::new(&index);

        let mut read = b"NNNN".to_vec();
        read.extend_from_slice(v);
        read.extend_from_slice(b"GGTACCTAAC");
        read.extend_from_slice(j);
        let candidate = |bases: Vec<u8>| UnmappedReadCandidate {
            cell_id: 7,
            id: EvidenceId { flush: 0, entry: 1 },
            umi: None,
            qualities: vec![30; bases.len()],
            bases,
            is_last_in_template: false,
            is_secondary: false,
            is_supplementary: false,
        };

        let (_, rescued) = seeds
            .rescue_candidate(candidate(read.clone()), &index)
            .unwrap();
        assert!(rescued
            .mappings
            .iter()
            .any(|m| { index.segment(m.segment_id).unwrap().kind == SegmentKind::V }));
        assert!(rescued
            .mappings
            .iter()
            .any(|m| { index.segment(m.segment_id).unwrap().kind == SegmentKind::J }));

        let reverse = crate::index::reverse_complement(&read);
        assert!(seeds.rescue_candidate(candidate(reverse), &index).is_some());

        let mut v_without_j = v.to_vec();
        v_without_j.extend_from_slice(b"AAAAAAAAAAAAAAAAAAAA");
        assert!(seeds
            .rescue_candidate(candidate(v_without_j), &index)
            .is_none());

        let one_j_seed = j[..UNMAPPED_IGH_SEED_LEN].to_vec();
        assert!(seeds
            .rescue_candidate(candidate(one_j_seed), &index)
            .is_none());
    }

    #[test]
    fn reconstruction_candidate_accepts_vj_or_repeated_v_only() {
        assert!(qualifies_reconstruction_candidate(1, 1));
        assert!(qualifies_reconstruction_candidate(2, 0));
        assert!(qualifies_reconstruction_candidate(56, 0));
        assert!(!qualifies_reconstruction_candidate(1, 0));
        assert!(!qualifies_reconstruction_candidate(0, 10));
        assert!(!qualifies_reconstruction_candidate(0, 0));
    }
}

#[allow(dead_code)]
fn aligned_blocks(record: &bam::Record) -> Vec<(u32, u32)> {
    let mut ref_pos = record.pos().max(0) as u32;
    let mut out = Vec::new();
    let mut block_start = None;
    for c in record.cigar().iter() {
        match *c {
            Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                if block_start.is_none() {
                    block_start = Some(ref_pos)
                }
                ref_pos = ref_pos.saturating_add(n)
            }
            Cigar::Del(n) => {
                if block_start.is_none() {
                    block_start = Some(ref_pos)
                }
                ref_pos = ref_pos.saturating_add(n)
            }
            Cigar::RefSkip(n) => {
                if let Some(a) = block_start.take() {
                    if a < ref_pos {
                        out.push((a, ref_pos))
                    }
                }
                ref_pos = ref_pos.saturating_add(n)
            }
            Cigar::Ins(_) | Cigar::SoftClip(_) | Cigar::HardClip(_) | Cigar::Pad(_) => {}
        }
    }
    if let Some(a) = block_start {
        if a < ref_pos {
            out.push((a, ref_pos))
        }
    }
    out
}
fn decode_hex_ascii(input: &[u8]) -> Option<String> {
    if input.is_empty() || input.len() % 2 != 0 {
        return None;
    }
    let mut o = Vec::with_capacity(input.len() / 2);
    for x in input.chunks_exact(2) {
        o.push((hex(x[0])? << 4) | hex(x[1])?)
    }
    String::from_utf8(o).ok()
}
fn hex(x: u8) -> Option<u8> {
    match x {
        b'0'..=b'9' => Some(x - b'0'),
        b'a'..=b'f' => Some(x - b'a' + 10),
        b'A'..=b'F' => Some(x - b'A' + 10),
        _ => None,
    }
}
