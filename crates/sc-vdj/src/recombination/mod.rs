use crate::cellrep::{CellEvidence, ReceptorSequenceEvidence};
use crate::index::{
    Chain, SegmentId, SegmentKind, VdjIndex,
};
use anyhow::{bail, Result};
use onehot_dna::OneHotSequence;

mod constant_region_linkage;
mod identifier;
mod reconstruction_profile;
mod collector_trace;
use reconstruction_profile as prof;
mod recombination_evidence_rescan;
pub use identifier::{
    DecodedNumericRecombinationId, DecodedRecombinationId, ReceptorRole, RecombinationId,
};
pub(crate) use recombination_evidence_rescan::RescanEvidenceVdj;
pub use recombination_evidence_rescan::{
    RecombinationEvidenceRescanProgress, RecombinationEvidenceRescanReport,
    RecombinationRescanCall, RecombinationRescanCandidate,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct LocalAlignment {
    pub score: i32,
    pub query_start: usize,
    pub query_end: usize,
    pub reference_start: usize,
    pub reference_end: usize,
}

/// Select the alignment engine once per process. No implicit gapped fallback.
impl LocalAlignment {
pub fn local_alignment(query: &[u8], reference: &[u8]) -> LocalAlignment {
    let _timer = prof::Timer::timer("local_alignment");
    if LocalAlignment::use_smith_waterman() {
        LocalAlignment::smith_waterman_alignment(query, reference)
    } else {
        LocalAlignment::ungapped_alignment(query, reference)
    }
}
}

impl LocalAlignment {
    fn use_smith_waterman() -> bool {
        static USE_SW: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        *USE_SW.get_or_init(|| std::env::var_os("SC_VDJ_SMITH_WATERMAN").is_some())
    }

    /// Resolve candidate geometry from packed seeds before falling back to alignment.
    fn reference_alignment(query: &[u8], reference: &[u8], _id: SegmentId,
        _summary: &ReceptorSequenceEvidence, _window_start: usize, _forward: bool) -> LocalAlignment {
        let _timer = prof::Timer::timer("reference_alignment");
        if let Some(aln) = LocalAlignment::packed_boundary(query, reference) {
            prof::Timer::add("packed_hit", 1);
            return aln;
        }
        prof::Timer::add("packed_fallback", 1);
        LocalAlignment::local_alignment(query, reference)
    }

    /// Use existing packed overlap seeds to propose offsets. Score only those
    /// diagonals, retaining the original ungapped scoring and coordinate convention.
    fn packed_boundary(query: &[u8], reference: &[u8]) -> Option<LocalAlignment> {
        use int_to_dna::IntToDna;
        if query.len().min(reference.len()) < 24 || !query.iter().chain(reference).all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T')) {
            return None;
        }
        let q = IntToDna::new(query);
        let r = IntToDna::new(reference);
        let offsets = q.overlap_offsets(&r, 24);
        let mut best: Option<LocalAlignment> = None;
        let mut second = 0;
        for offset in offsets {
            let qs = offset.max(0) as usize;
            let rs = (-offset).max(0) as usize;
            let n = (query.len()-qs).min(reference.len()-rs);
            let mut score = 0;
            let mut start = 0;
            let mut hit = LocalAlignment { score: 0, query_start: 0, query_end: 0, reference_start: 0, reference_end: 0 };
            for i in 0..n {
                score += if query[qs+i].eq_ignore_ascii_case(&reference[rs+i]) { 2 } else { -2 };
                if score <= 0 { score = 0; start = i+1; continue; }
                if score > hit.score {
                    hit = LocalAlignment { score, query_start: qs+start, query_end: qs+i+1, reference_start: rs+start, reference_end: rs+i+1 };
                }
            }
            if best.as_ref().map_or(true, |b| hit.score > b.score) {
                second = best.as_ref().map_or(0, |b| b.score);
                best = Some(hit);
            } else { second = second.max(hit.score); }
        }
        let hit = best?;
        let span = hit.query_end-hit.query_start;
        // Require a substantial, high-identity, unambiguous placement. Short or
        // divergent fragments retain the previous exhaustive ungapped search.
        if span >= 32 && hit.score as usize * 5 >= span * 8 && hit.score-second >= 12 {
            Some(hit)
        } else { None }
    }


    /// Maximum scoring ungapped local alignment over every possible offset.
    /// Pre-encode IUPAC masks once, then scan diagonals without a DP matrix.
    fn ungapped_alignment(query: &[u8], reference: &[u8]) -> LocalAlignment {
        let mut best = LocalAlignment {
            score: 0, query_start: 0, query_end: 0,
            reference_start: 0, reference_end: 0,
        };
        if query.is_empty() || reference.is_empty() {
            return best;
        }
        let q: Vec<_> = query.iter().map(|&b| onehot_dna::OneHotSequence::iupac_mask(b)).collect();
        let r: Vec<_> = reference.iter().map(|&b| onehot_dna::OneHotSequence::iupac_mask(b)).collect();
        for offset in -(r.len() as isize - 1)..q.len() as isize {
            let qs = offset.max(0) as usize;
            let rs = (-offset).max(0) as usize;
            let n = (q.len() - qs).min(r.len() - rs);
            if n < (best.score / 2) as usize { continue; }
            let mut score = 0i32;
            let mut start = 0usize;
            for (i, (&a, &b)) in q[qs..qs+n].iter().zip(&r[rs..rs+n]).enumerate() {
                score += if a & b != 0 { 2 } else { -2 };
                if score <= 0 {
                    score = 0;
                    start = i + 1;
                    continue;
                }
                if score < best.score { continue; }
                let geometry = (qs + start, qs + i + 1, rs + start, rs + i + 1);
                if score > best.score || geometry < (best.query_start, best.query_end, best.reference_start, best.reference_end) {
                    best = LocalAlignment {
                        score, query_start: geometry.0, query_end: geometry.1,
                        reference_start: geometry.2, reference_end: geometry.3,
                    };
                }
            }
        }
        best
    }

    fn smith_waterman_alignment(query: &[u8], reference: &[u8]) -> LocalAlignment {
        #[derive(Clone, Copy, Default)]
        struct Cell {
            score: i32,
            qs: usize,
            rs: usize,
        }
        if query.is_empty() || reference.is_empty() {
            return LocalAlignment {
                score: 0,
                query_start: 0,
                query_end: 0,
                reference_start: 0,
                reference_end: 0,
            };
        }
        let mut prev = vec![Cell::default(); reference.len() + 1];
        let mut curr = vec![Cell::default(); reference.len() + 1];
        let mut best = LocalAlignment {
            score: 0,
            query_start: 0,
            query_end: 0,
            reference_start: 0,
            reference_end: 0,
        };
        for (i, &q) in query.iter().enumerate() {
            curr[0] = Cell::default();
            for (j, &r) in reference.iter().enumerate() {
                let ms = if OneHotSequence::compatible_masks(OneHotSequence::iupac_mask(r), OneHotSequence::iupac_mask(q)) { 2 } else { -2 };
                let diag = prev[j].score + ms;
                let up = prev[j + 1].score - 3;
                let left = curr[j].score - 3;
                let mut c = Cell::default();
                if diag > 0 && diag >= up && diag >= left {
                    c.score = diag;
                    if prev[j].score > 0 {
                        c.qs = prev[j].qs;
                        c.rs = prev[j].rs
                    } else {
                        c.qs = i;
                        c.rs = j
                    }
                } else if up > 0 && up >= left {
                    c.score = up;
                    c.qs = prev[j + 1].qs;
                    c.rs = prev[j + 1].rs
                } else if left > 0 {
                    c.score = left;
                    c.qs = curr[j].qs;
                    c.rs = curr[j].rs
                }
                curr[j + 1] = c;
                let cand = LocalAlignment {
                    score: c.score,
                    query_start: c.qs,
                    query_end: i + 1,
                    reference_start: c.rs,
                    reference_end: j + 1,
                };
                if cand.score > best.score
                    || (cand.score == best.score
                        && cand.score > 0
                        && (
                            cand.query_start,
                            cand.query_end,
                            cand.reference_start,
                            cand.reference_end,
                        ) < (
                            best.query_start,
                            best.query_end,
                            best.reference_start,
                            best.reference_end,
                        ))
                {
                    best = cand
                }
            }
            std::mem::swap(&mut prev, &mut curr);
            curr.fill(Cell::default());
        }
        best
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct JunctionStructure {
    pub v_del_3: u16,
    pub p_v3: Vec<u8>,
    pub n1: Vec<u8>,
    pub p_d5: Vec<u8>,
    pub d_del_5: Option<u16>,
    pub d_retained: Vec<u8>,
    pub d_del_3: Option<u16>,
    pub p_d3: Vec<u8>,
    pub n2: Vec<u8>,
    pub p_j5: Vec<u8>,
    pub j_del_5: u16,
    pub pn_alternative: bool,
}
impl JunctionStructure {
    pub fn p_v3_len(&self) -> u16 {
        self.p_v3.len() as u16
    }
    pub fn n1_len(&self) -> u16 {
        self.n1.len() as u16
    }
    pub fn p_d5_len(&self) -> u16 {
        self.p_d5.len() as u16
    }
    pub fn d_retained_len(&self) -> u16 {
        self.d_retained.len() as u16
    }
    pub fn p_d3_len(&self) -> u16 {
        self.p_d3.len() as u16
    }
    pub fn n2_len(&self) -> u16 {
        self.n2.len() as u16
    }
    pub fn p_j5_len(&self) -> u16 {
        self.p_j5.len() as u16
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ConstantRegionEvidence {
    pub segment: SegmentId,
    pub supporting_features: u32,
    pub sequence: Vec<u8>,
}



#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ProductivityStatus {
    Productive,
    ProductiveReferenceJ,
    StopCodon,
    MissingVCodingStart,
    MissingVAnchor,
    MissingJAnchor,
    InsufficientJSequence,
    InvalidAnchorOrder,
    TooShort,
}

impl ProductivityStatus {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Productive => "productive",
            Self::ProductiveReferenceJ => "productive_inferred_j_reference",
            Self::StopCodon => "unproductive_stop_codon",
            Self::MissingVCodingStart => "unknown_no_v_cds",
            Self::MissingVAnchor => "unproductive_missing_v_anchor",
            Self::MissingJAnchor => "unproductive_missing_j_anchor",
            Self::InsufficientJSequence => "unknown_insufficient_j_sequence",
            Self::InvalidAnchorOrder => "unproductive_invalid_anchor_order",
            Self::TooShort => "unproductive_sequence_too_short",
        }
    }

    pub fn is_unknown(self) -> bool {
        matches!(
            self,
            Self::MissingVCodingStart | Self::InsufficientJSequence
        )
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Recombination {
    pub chain: Chain,
    pub v: SegmentId,
    pub d: Option<SegmentId>,
    pub j: SegmentId,
    pub junction: JunctionStructure,
    pub constant: Option<ConstantRegionEvidence>,
    pub observed_rearrangement: Vec<u8>,
    pub naive_recombination: Vec<u8>,
    pub observed_receptor_sequence: Vec<u8>,
    pub productive: bool,
    pub in_frame: bool,
    pub stop_codon: bool,
    /// Why productivity could or could not be determined from the observed receptor.
    pub productivity_status: ProductivityStatus,
    /// AIRR junction: conserved V cysteine through conserved J F/W, inclusive.
    pub airr_junction: Vec<u8>,
    pub airr_junction_aa: Vec<u8>,
    /// AIRR CDR3 excludes the conserved V cysteine and J F/W anchors.
    pub cdr3: Vec<u8>,
    pub cdr3_aa: Vec<u8>,
    pub supporting_features: u32,
    /// Independent corrected molecule barcodes supporting this receptor.
    pub supporting_umis: u32,
    /// BAM records that independently rediscover this cell-specific CDR3/J bait.
    pub rediscovery_reads: u32,
    /// Rescan reads with coordinate-safe overlap of the AIRR junction.
    pub junction_support_reads: u32,
    /// Rescan reads whose coordinate-safe alignment spans the complete AIRR junction.
    pub junction_spanning_reads: u32,
    /// Junction-supporting reads that disagree with the pre-rescan junction at >=1 base.
    pub junction_conflicting_reads: u32,
    /// Junction bases changed by the Stage-3 read consensus.
    pub junction_refined_bases: u16,
    /// Physical fragments that link the receptor bait to a constant region.
    pub constant_link_fragments: u32,
    /// BAM records that contain both receptor-bait and constant-region support.
    pub constant_spanning_reads: u32,
    /// Constant segment supported by the linkage evidence, if any.
    pub constant_segment: Option<SegmentId>,
    pub stable_id: RecombinationId,
}

impl CellEvidence {
    pub fn identify_cell_recombinations(&self, index: &VdjIndex,
        min_overlap: usize,
    ) -> Vec<Recombination> {
        self.chains(index).into_iter().flat_map(|chain| {
            self.identify_chain_with_report(index, chain, min_overlap, None, None,
                &mut run_stats::RunStats::new(None, 0.0, 0))
        }).collect()
    }

    pub(crate) fn identify_chain_with_report(
        &self, index: &VdjIndex, chain: Chain, _min_overlap: usize,
        cell_id: Option<u64>, cell_name: Option<&str>,
        stats: &mut run_stats::RunStats,
    ) -> Vec<Recombination> {
        const MAX_FINAL_RECOMBINATIONS_PER_LOCUS: usize = 2;
        let prefix = format!("vdj.reconstruction.{}", chain.as_str().to_ascii_lowercase());
        let mut count = |key: &str, n| stats.report_n(format!("{prefix}.{key}"), n);
        count("cells_attempted", 1);

        let phase_started = std::time::Instant::now();
        let summaries = self.summaries_for_chain(chain);

        // Short collectors remain eligible, but are tried after substantial ones.
        const PREFERRED_MIN_LENGTH: usize = 90;
        let report_all = true;
        let exhaustive = report_all || std::env::var_os("SC_VDJ_EXHAUSTIVE_IDENTIFICATION").is_some();
        let mut ranked: Vec<_> = summaries.iter().collect();
        ranked.sort_by_key(|s| (
            std::cmp::Reverse(s.len() >= PREFERRED_MIN_LENGTH),
            std::cmp::Reverse(s.supporting_umis.len()),
            std::cmp::Reverse(s.len()),
            std::cmp::Reverse(s.support_features),
        ));
        count("summaries_available", ranked.len());
        let trace = collector_trace::CollectorTrace::enabled(chain, cell_id, cell_name);
        let engine = trace.then(|| index.annotation_index(crate::index::AnnotationReference::Combined));
        let mut calls = Vec::new();
        let mut stopped_early = false;
        for (rank, summary) in ranked.iter().enumerate() {
            count("summaries_attempted", 1);
            let profile = prof::Timer::begin(cell_id);
            if trace { collector_trace::CollectorTrace::begin(); }
            let result = summary.identify_summary_result_mode(index, chain, false, true);
            if let Some(engine) = &engine {
                collector_trace::CollectorTrace::report(index, chain, cell_id, cell_name, rank + 1, ranked.len(), summary, engine, &result);
            }
            if let Some(start) = profile {
                prof::Timer::finish(start, cell_id.unwrap(), rank + 1, summary, index, chain, &result);
            }
            match result {
                Ok(call) => {
                    count("summaries_reconstructed", 1);
                    let productive = call.productive;
                    if productive {
                        count(match rank {
                            0 => "productive_rank_1",
                            1 => "productive_rank_2",
                            2 => "productive_rank_3",
                            3 => "productive_rank_4",
                            4 => "productive_rank_5",
                            _ => "productive_rank_6_plus",
                        }, 1);
                    }
                    calls.push(call);
                    if productive && !exhaustive {
                        stopped_early = true;
                        count("productive_early_stop", 1);
                        count("summaries_skipped_after_productive", ranked.len() - rank - 1);
                        break;
                    }
                }
                Err(reason) => count(reason, 1),
            }
        }

        let direct_duration = phase_started.elapsed();
        let phase_started = std::time::Instant::now();
        let rescue_duration = phase_started.elapsed();
        let phase_started = std::time::Instant::now();
        // The transient summary count may exceed two because unlinked fragments are
        // intentionally kept apart.  A cell cannot retain two resolved calls for the
        // same V-(D)-J recombination merely because their reconstructed junctions differ.
        // Prefer independent molecule support first, then raw feature/read support.
        calls.sort_by(|a, b| {
            // Preserve the productive call that justified early termination.
            (stopped_early && b.productive)
                .cmp(&(stopped_early && a.productive))
                .then_with(|| b.supporting_umis.cmp(&a.supporting_umis))
                .then_with(|| b.supporting_features.cmp(&a.supporting_features))
                .then_with(|| a.stable_id.to_string().cmp(&b.stable_id.to_string()))
        });
        let mut seen_vdj =
            std::collections::HashSet::<(SegmentId, Option<SegmentId>, SegmentId)>::new();
        let before = calls.len();
        if report_all {
            // Keep distinct rearrangement IDs, even when their V/D/J genes agree.
            // Exact ID duplicates would otherwise produce duplicate AIRR sequence IDs.
            let mut seen_ids = std::collections::HashSet::new();
            calls.retain(|r| seen_ids.insert(r.stable_id.to_string()));
        } else {
            calls.retain(|r| seen_vdj.insert((r.v, r.d, r.j)));
        }
        count("discarded_duplicate_vdj", before - calls.len());
        let before = calls.len();
        if !report_all {
            calls.truncate(MAX_FINAL_RECOMBINATIONS_PER_LOCUS);
        }
        count("discarded_locus_limit", before - calls.len());
        count(if calls.is_empty() { "cells_without_call" } else { "cells_with_call" }, 1);

        self.rescue_missing_constant_regions(&mut calls, index, chain);
        stats.add_timer_duration("diagnostic_direct_ns", direct_duration);
        stats.add_timer_duration("diagnostic_rescue_ns", rescue_duration);
        stats.add_timer_duration("diagnostic_finalize_ns", phase_started.elapsed());
        calls
    }
}

/// Diagnostic only: replay the same caller on one failed cell, without changing calls.
impl CellEvidence {
pub(crate) fn dump_failed_cell(&self, id: u64, index: &VdjIndex, chain: Chain) {
    let summaries = self.summaries_for_chain(chain);
    let umis: std::collections::BTreeSet<_> = summaries.iter()
        .flat_map(|s| s.supporting_umis.iter()).collect();
    eprintln!("VDJ_DEBUG_BEGIN cell_id={id} chain={} VJ_records={} chain_records={} unique_umis={} summaries={}",
        chain.as_str(), self.reconstruction_records(chain), self.chain_records(chain), umis.len(), summaries.len());
    let mut imgt_sequences = index.imgt().and_then(|i| match i.open_sequences() {
        Ok(r) => Some(r), Err(e) => { eprintln!("IMGT open error: {e:#}"); None }
    });
    let mut ordered: Vec<_> = summaries.iter().enumerate().collect();
    ordered.sort_by_key(|(i, s)| (std::cmp::Reverse(s.support_features), *i));
    for (i, summary) in ordered {
        let raw = summary.consensus(index);
        let rc = int_to_dna::IntToDna::reverse_complement_iupac(&raw);
        let result = summary.identify_summary_result(index, chain);
        eprintln!("SUMMARY {i} features={} umis={} length={} result={}", summary.support_features,
            summary.supporting_umis.len(), raw.len(), match &result { Ok(_) => "accepted", Err(reason) => *reason });
        eprintln!(">summary_{i}\n{}", String::from_utf8_lossy(&raw));
        for (sid, n) in &summary.segment_support {
            if let Some(seg) = index.segment(*sid) {
                eprintln!("SUPPORT {} {:?} {:?} {}:{}-{} {:?} features={n}", seg.name, seg.kind, sid,
                    seg.chromosome, seg.start, seg.end, seg.strand);
            }
        }
        eprintln!("ANCHORS {:?}", summary.germline_anchors);
        for (orientation, query) in [("forward", raw.as_slice()), ("reverse", rc.as_slice())] {
            match ReceptorSequenceEvidence::best_vj(query, index, chain, summary, orientation == "forward", true) {
                Ok((v, va, j, ja, score)) => {
                    eprintln!("ORIENTATION {orientation} score={score} V_end_minus_J_start={}", va.query_end as i64 - ja.query_start as i64);
                    for (label, sid, aln) in [("V", v, va), ("J", j, ja)] {
                        if let Some(seg) = index.segment(sid) {
                            eprintln!("ALIGN {label} {} {:?} {:?}", seg.name, sid, aln);
                            eprintln!(">reference_{label}\n{}", String::from_utf8_lossy(&seg.sequence));
                            eprintln!(">query_{label}\n{}", String::from_utf8_lossy(&query[aln.query_start..aln.query_end]));
                        }
                    }
                }
                Err(kind) => eprintln!("ORIENTATION {orientation} missing {kind:?}"),
            }
        }
        if let Some(imgt) = index.imgt() {
            let hits = imgt.candidates(&raw);
            eprintln!("IMGT candidates={} (top 10 per V/D/J/other region class within IGH)", hits.len());
            for kind in ["V-REGION", "D-REGION", "J-REGION", "other"] {
                for hit in hits.iter().filter(|h| imgt.region(h.reference_id).is_some_and(|r|
                    r.locus() == chain.as_str() && (r.region == kind || (kind == "other" && !["V-REGION", "D-REGION", "J-REGION"].contains(&r.region.as_str()))))).take(10) {
                    if let Some(r) = imgt.region(hit.reference_id) {
                        eprintln!("IMGT {} {} {} seeds={} accession={}", r.allele, r.region, r.functionality, hit.seed_hits, r.accession);
                        if let Some(reader) = imgt_sequences.as_mut() {
                            match reader.fragment(r.id, 0, r.length) {
                                Ok(seq) => {
                                    eprintln!("IMGT_ALIGN forward={:?} reverse={:?}", LocalAlignment::local_alignment(&raw, &seq), LocalAlignment::local_alignment(&rc, &seq));
                                    eprintln!(">imgt_{}\n{}", r.id, String::from_utf8_lossy(&seq));
                                }
                                Err(e) => eprintln!("IMGT fragment error: {e:#}"),
                            }
                        }
                    }
                }
            }
        }
    }
    eprintln!("VDJ_DEBUG_END");
}
}

#[cfg(test)]
fn identify_summary(
    assembled: &ReceptorSequenceEvidence,
    index: &VdjIndex,
    chain: Chain,
) -> Option<Recombination> {
    assembled.identify_summary_result(index, chain).ok()
}

impl ReceptorSequenceEvidence {
    fn identify_summary_result(
        &self, index: &VdjIndex, chain: Chain,
    ) -> std::result::Result<Recombination, &'static str> {
        self.identify_summary_result_mode(index, chain, false, false)
    }
}

/// Process-wide orientation experiment, configured before starting VDJ workers.
/// Library callers retain the historical bidirectional behaviour unless configured.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum ReconstructionOrientation {
    Both = 0,
    Forward = 1,
    Reverse = 2,
}

static RECONSTRUCTION_ORIENTATION: std::sync::atomic::AtomicU8 =
    std::sync::atomic::AtomicU8::new(ReconstructionOrientation::Both as u8);

impl ReconstructionOrientation {
pub fn set_reconstruction_orientation(mode: ReconstructionOrientation) {
    RECONSTRUCTION_ORIENTATION.store(mode as u8, std::sync::atomic::Ordering::Relaxed);
}

fn reconstruction_orientation() -> ReconstructionOrientation {
    match RECONSTRUCTION_ORIENTATION.load(std::sync::atomic::Ordering::Relaxed) {
        1 => ReconstructionOrientation::Forward,
        2 => ReconstructionOrientation::Reverse,
        _ => ReconstructionOrientation::Both,
    }
}

}

impl ReceptorSequenceEvidence {
    /// A complete seed needs a real junction and a supported downstream C alignment.
    pub(crate) fn supported_complete_summary(&self, index: &VdjIndex, chain: Chain) -> bool {
        let Ok(call) = self.identify_summary_result(index, chain) else { return false; };
        if call.airr_junction.is_empty() { return false; }
        let Some(c) = call.constant else { return false; };
        if c.supporting_features < 1 { return false; }
        let tail = &call.observed_receptor_sequence[call.observed_rearrangement.len()..];
        let aln = LocalAlignment::local_alignment(tail, &c.sequence);
        let span = aln.query_end - aln.query_start;
        span >= 24 && aln.reference_end - aln.reference_start >= 24 && aln.score >= (span as i32 * 16 / 10)
    }
}

impl ReceptorSequenceEvidence {
    fn identify_summary_result_mode(
        &self, index: &VdjIndex, chain: Chain, rescue: bool, refine_imgt: bool,
    ) -> std::result::Result<Recombination, &'static str> {
        let raw = { let _timer = prof::Timer::timer("consensus"); self.consensus(index) };
        if raw.is_empty() {
            return Err("reject_empty_consensus");
        }

        // Evaluate both transcript orientations as complete hypotheses.  The
        // summary itself is normally already transcript-oriented from mapper
        // geometry, but retaining this check makes the caller robust to ambiguous
        // or synthetic evidence.
        let caller = if rescue { ReceptorSequenceEvidence::best_vj_rescue } else { ReceptorSequenceEvidence::best_vj };
        let (observed, v_id, v_aln, j_id, j_aln, forward) = match ReconstructionOrientation::reconstruction_orientation() {
            ReconstructionOrientation::Forward => {
                let f = { let _timer = prof::Timer::timer("forward_vj"); caller(&raw, index, chain, self, true, refine_imgt) };
                prof::Timer::add(if f.is_ok() { "forward_ok" } else { "forward_failed" }, 1);
                let f = f.map_err(|e| if e == SegmentKind::V { "reject_forward_v" } else { "reject_forward_j" })?;
                (raw, f.0, f.1, f.2, f.3, true)
            }
            ReconstructionOrientation::Reverse => {
                let rc = int_to_dna::IntToDna::reverse_complement_iupac(&raw);
                let r = { let _timer = prof::Timer::timer("reverse_vj"); caller(&rc, index, chain, self, false, refine_imgt) };
                prof::Timer::add(if r.is_ok() { "reverse_ok" } else { "reverse_failed" }, 1);
                let r = r.map_err(|e| if e == SegmentKind::V { "reject_reverse_v" } else { "reject_reverse_j" })?;
                (rc, r.0, r.1, r.2, r.3, false)
            }
            ReconstructionOrientation::Both => {
                let rc = int_to_dna::IntToDna::reverse_complement_iupac(&raw);
                let f = { let _timer = prof::Timer::timer("forward_vj"); caller(&raw, index, chain, self, true, refine_imgt) };
                let r = { let _timer = prof::Timer::timer("reverse_vj"); caller(&rc, index, chain, self, false, refine_imgt) };
                prof::Timer::add(if f.is_ok() { "forward_ok" } else { "forward_failed" }, 1);
                prof::Timer::add(if r.is_ok() { "reverse_ok" } else { "reverse_failed" }, 1);
                match (f, r) {
                    (Ok(f), Ok(r)) => if f.4 >= r.4 { (raw, f.0, f.1, f.2, f.3, true) } else { (rc, r.0, r.1, r.2, r.3, false) },
                    (Ok(f), Err(_)) if rescue => (raw, f.0, f.1, f.2, f.3, true),
                    (Err(_), Ok(r)) if rescue => (rc, r.0, r.1, r.2, r.3, false),
                    (Err(e), _) => return Err(if e == SegmentKind::V { "reject_forward_v" } else { "reject_forward_j" }),
                    (_, Err(e)) => return Err(if e == SegmentKind::V { "reject_reverse_v" } else { "reject_reverse_j" }),
                }
            }
        };
        // Overlapping germline annotations are not conflicting observed sequences.
        // For an overlap, require independent mapper nominations and ordered,
        // non-contained V/J spans; do not force a breakpoint by realigning J.
        if v_aln.query_end > j_aln.query_start
            && (!v_aln.ordered_vj(j_aln)
                || self.segment_support(v_id) == 0
                || self.segment_support(j_id) == 0)
        {
            collector_trace::CollectorTrace::event(|| format!("V/J overlap rejected: V={v_aln:?} J={j_aln:?} ordered={} V_support={} J_support={}", v_aln.ordered_vj(j_aln), self.segment_support(v_id), self.segment_support(j_id)));
            return Err("reject_unsupported_vj_connection");
        }

        let (d_id, d_aln) = if chain.has_d() {
            ReceptorSequenceEvidence::best_d_bounded(
                &observed,
                index,
                chain,
                v_aln.query_end,
                j_aln.query_start,
                self,
            )
        } else {
            (None, None)
        };
        // A productive observed junction does not require an identifiable D.
        // Keep the locus and leave D unresolved rather than rejecting the call.

        let v = &index.segment(v_id).ok_or("reject_missing_reference")?.sequence;
        let j = &index.segment(j_id).ok_or("reject_missing_reference")?.sequence;
        let d = d_id
            .and_then(|id| index.segment(id))
            .map(|s| s.sequence.as_slice());
        collector_trace::CollectorTrace::event(|| format!("Selected geometry: V={v_aln:?} D={d_aln:?} J={j_aln:?}"));
        let measured = JunctionStructure::measure_junction(&observed, v, v_aln, d, d_aln, j, j_aln).ok_or("reject_junction_geometry")?;
        let constant = ReceptorSequenceEvidence::best_constant(&observed, index, chain, j_aln.query_end, self, forward);
        let rearr_end = j_aln.query_end.min(observed.len());
        let observed_rearrangement = observed[..rearr_end].to_vec();
        let observed_receptor_sequence = observed.clone();
        let productivity = ProductivityAssessment::assess_productivity(
            &observed,
            v_aln,
            j_aln,
            index.segment(v_id).and_then(|s| s.coding_start()),
            j,
        );
        let in_frame = productivity.in_frame;
        let stop = productivity.stop_codon;
        let productive = productivity.productive;
        let junction = measured.junction;
        let mut recomb = Recombination {
            chain,
            v: v_id,
            d: d_id,
            j: j_id,
            junction,
            constant,
            observed_rearrangement,
            naive_recombination: measured.naive,
            observed_receptor_sequence,
            productive,
            in_frame,
            stop_codon: stop,
            productivity_status: productivity.status,
            airr_junction: productivity.junction.clone(),
            airr_junction_aa: productivity.junction_aa.clone(),
            cdr3: productivity.cdr3.clone(),
            cdr3_aa: productivity.cdr3_aa.clone(),
            supporting_features: self.support_features,
            supporting_umis: self
                .supporting_umis
                .len()
                .try_into()
                .unwrap_or(u32::MAX),
            rediscovery_reads: 0,
            junction_support_reads: 0,
            junction_spanning_reads: 0,
            junction_conflicting_reads: 0,
            junction_refined_bases: 0,
            constant_link_fragments: 0,
            constant_spanning_reads: 0,
            constant_segment: None,
            stable_id: RecombinationId::placeholder(chain),
        };
        recomb.stable_id = RecombinationId::from_recombination(&recomb, index).map_err(|_| "reject_identifier")?;
        Ok(recomb)
    }
}

impl Recombination {
    pub(crate) fn refresh_recombination_from_observed(&mut self, index: &VdjIndex,
    ) -> bool {
        let observed = self.observed_rearrangement.clone();
        let Some(v_seg) = index.segment(self.v) else {
            return false;
        };
        let Some(j_seg) = index.segment(self.j) else {
            return false;
        };
        let v_aln = LocalAlignment::local_alignment(&observed, &v_seg.sequence);
        let j_aln = LocalAlignment::local_alignment(&observed, &j_seg.sequence);
        if v_aln.score <= 0 || j_aln.score <= 0 || !v_aln.ordered_vj(j_aln) {
            return false;
        }
        let (d_seq, d_aln) = if let Some(d_id) = self.d {
            if v_aln.query_end > j_aln.query_start { return false; }
            let Some(d_seg) = index.segment(d_id) else {
                return false;
            };
            let aln = LocalAlignment::local_alignment(
                &observed[v_aln.query_end.min(observed.len())..j_aln.query_start.min(observed.len())],
                &d_seg.sequence,
            );
            if aln.score <= 0 {
                return false;
            }
            let mut shifted = aln;
            shifted.query_start += v_aln.query_end;
            shifted.query_end += v_aln.query_end;
            (Some(d_seg.sequence.as_slice()), Some(shifted))
        } else {
            (None, None)
        };
        let Some(measured) = JunctionStructure::measure_junction(
            &observed,
            &v_seg.sequence,
            v_aln,
            d_seq,
            d_aln,
            &j_seg.sequence,
            j_aln,
        ) else {
            return false;
        };
        let productivity = ProductivityAssessment::assess_productivity(
            &observed,
            v_aln,
            j_aln,
            v_seg.coding_start(),
            &j_seg.sequence,
        );
        self.junction = measured.junction;
        self.naive_recombination = measured.naive;
        self.productive = productivity.productive;
        self.in_frame = productivity.in_frame;
        self.stop_codon = productivity.stop_codon;
        self.productivity_status = productivity.status;
        self.airr_junction = productivity.junction;
        self.airr_junction_aa = productivity.junction_aa;
        self.cdr3 = productivity.cdr3;
        self.cdr3_aa = productivity.cdr3_aa;
        if let Ok(id) = RecombinationId::from_recombination(self, index) {
            self.stable_id = id;
        }
        true
    }
}

#[allow(dead_code)]
const ANCHOR_GAP_RUN: usize = 6;

impl ReceptorSequenceEvidence {
/// Recover the V/J geometry already established while assembling this receptor.
///
/// Germline anchors place reference coordinate 0 directly into summary/query
/// coordinates.  As long as that placement remains coherent with the observed
/// OneHot evidence, a second dynamic-programming alignment is redundant.  Six
/// consecutive informative incompatible positions are treated as evidence for
/// an indel/coordinate break and force the existing gapped-aligner fallback.
#[allow(dead_code)]
fn anchored_vj(
    observed: &[u8],
    index: &VdjIndex,
    chain: Chain,
    summary: &ReceptorSequenceEvidence,
) -> Option<(SegmentId, LocalAlignment, SegmentId, LocalAlignment, i32)> {
    let (v_id, v_aln) = ReceptorSequenceEvidence::best_anchored_segment(observed, index, chain, SegmentKind::V, summary)?;
    let (j_id, j_aln) = ReceptorSequenceEvidence::best_anchored_segment(observed, index, chain, SegmentKind::J, summary)?;
    Some((v_id, v_aln, j_id, j_aln, v_aln.score + j_aln.score))
}
}

impl ReceptorSequenceEvidence {
#[allow(dead_code)]
fn best_anchored_segment(
    observed: &[u8],
    index: &VdjIndex,
    chain: Chain,
    kind: SegmentKind,
    summary: &ReceptorSequenceEvidence,
) -> Option<(SegmentId, LocalAlignment)> {
    summary
        .germline_anchors
        .iter()
        .filter_map(|anchor| {
            let segment = index.segment(anchor.segment_id)?;
            if segment.chain != chain || segment.kind != kind {
                return None;
            }
            let alignment = ReceptorSequenceEvidence::direct_anchor_alignment(
                observed.len(),
                summary,
                &segment.sequence,
                anchor.summary_start,
            )?;
            Some((
                anchor.segment_id,
                alignment,
                summary.segment_support(anchor.segment_id),
            ))
        })
        .max_by_key(|(id, aln, support)| (*support, aln.score, std::cmp::Reverse(*id)))
        .map(|(id, aln, _)| (id, aln))
}
}

impl ReceptorSequenceEvidence {
#[allow(dead_code)]
fn direct_anchor_alignment(
    observed_len: usize,
    summary: &ReceptorSequenceEvidence,
    germline: &[u8],
    summary_start: isize,
) -> Option<LocalAlignment> {
    let query_start = summary_start.max(0) as usize;
    let reference_start = (-summary_start).max(0) as usize;
    if query_start >= observed_len || reference_start >= germline.len() {
        return None;
    }
    let overlap = (observed_len - query_start).min(germline.len() - reference_start);
    if overlap == 0 {
        return None;
    }

    // Compare the complete observed OneHot state, not the collapsed consensus.
    // This preserves mixed evidence and makes the test answer only one cheap
    // question: has the mapper-established coordinate relationship broken?
    let observed = summary.mapping_sequence();
    let germline_masks: Vec<u8> = germline
        .iter()
        .map(|&r| {
            [b'A', b'C', b'G', b'T']
                .iter()
                .enumerate()
                .fold(0u8, |mask, (base, &q)| {
                    if OneHotSequence::compatible_masks(OneHotSequence::iupac_mask(r), OneHotSequence::iupac_mask(q)) {
                        mask | (1u8 << base)
                    } else {
                        mask
                    }
                })
        })
        .collect();
    let germline = OneHotSequence::from_masks(&germline_masks);

    let mut informative = 0usize;
    let mut compatible = 0usize;
    let mut incompatible_run = 0usize;
    for i in 0..overlap {
        let Some((n, ok)) =
            observed.compatibility_counts(query_start + i, &germline, reference_start + i, 1)
        else {
            incompatible_run = 0;
            continue;
        };
        if n == 0 {
            incompatible_run = 0;
            continue;
        }
        informative += n;
        compatible += ok;
        if ok == 0 {
            incompatible_run += 1;
            if incompatible_run >= ANCHOR_GAP_RUN {
                return None;
            }
        } else {
            incompatible_run = 0;
        }
    }
    if informative == 0 {
        return None;
    }

    let incompatible = informative.saturating_sub(compatible);
    let score = (compatible as i32)
        .saturating_mul(2)
        .saturating_sub((incompatible as i32).saturating_mul(2));
    (score > 0).then_some(LocalAlignment {
        score,
        query_start,
        query_end: query_start + overlap,
        reference_start,
        reference_end: reference_start + overlap,
    })
}
}

impl ReceptorSequenceEvidence {
fn best_vj(
    observed: &[u8],
    index: &VdjIndex,
    chain: Chain,
    summary: &ReceptorSequenceEvidence, forward: bool, refine_imgt: bool,
) -> std::result::Result<(SegmentId, LocalAlignment, SegmentId, LocalAlignment, i32), SegmentKind> {
    let (v, va) = ReceptorSequenceEvidence::best_segment(observed, index, chain, SegmentKind::V, None, summary, forward, refine_imgt).ok_or(SegmentKind::V)?;
    let (j, ja) = ReceptorSequenceEvidence::best_segment(observed, index, chain, SegmentKind::J, None, summary, forward, refine_imgt).ok_or(SegmentKind::J)?;
    Ok((v, va, j, ja, va.score + ja.score))
}
}

impl ReceptorSequenceEvidence {
// Rescue searches J downstream of V, bounded by supported C when present.
fn best_vj_rescue(
    observed: &[u8], index: &VdjIndex, chain: Chain, summary: &ReceptorSequenceEvidence, forward: bool, refine_imgt: bool,
) -> std::result::Result<(SegmentId, LocalAlignment, SegmentId, LocalAlignment, i32), SegmentKind> {
    let (v, va) = ReceptorSequenceEvidence::best_segment(observed, index, chain, SegmentKind::V, None, summary, forward, refine_imgt).ok_or(SegmentKind::V)?;
    let mut end = observed.len();
    let has_j = summary.segment_ids().any(|id| index.segment(id).is_some_and(|s| s.chain == chain && s.kind == SegmentKind::J));
    if !has_j && summary.segment_ids().any(|id| index.segment(id).is_some_and(|s| s.chain == chain && s.kind == SegmentKind::C)) {
        if let Some((_, ca)) = ReceptorSequenceEvidence::best_segment(observed, index, chain, SegmentKind::C, Some((va.query_end, end)), summary, forward, false) {
            if ca.query_end - ca.query_start >= 12 && ca.score >= 18 { end = ca.query_start; }
        }
    }
    let (j, ja) = ReceptorSequenceEvidence::best_segment(observed, index, chain, SegmentKind::J, Some((va.query_end, end)), summary, forward, refine_imgt).ok_or(SegmentKind::J)?;
    let score = va.score + ja.score;
    Ok((v, va, j, ja, score))
}
}

impl ReceptorSequenceEvidence {
    fn best_segment(
        observed: &[u8], index: &VdjIndex, chain: Chain, kind: SegmentKind,
        window: Option<(usize, usize)>, summary: &ReceptorSequenceEvidence, forward: bool, refine_imgt: bool,
    ) -> Option<(SegmentId, LocalAlignment)> {
        let genomic = Self::best_genomic_segment(observed, index, chain, kind, window, summary, forward);
        if !refine_imgt || !matches!(kind, SegmentKind::V | SegmentKind::J) || index.imgt().is_none() {
            return genomic;
        }
        let (a, b) = window.unwrap_or((0, observed.len()));
        let q = observed.get(a..b)?;
        // Ungapped scoring is +2/-2. Short or weak genomic matches also
        // trigger rescue; a clipped alignment can hide divergent bases.
        if let Some((id, aln)) = genomic {
            let span = aln.query_end - aln.query_start;
            let reference = &index.segment(id)?.sequence;
            if span >= 24 && span * 5 >= q.len().min(reference.len()) * 4
                && 2 * span as i32 - aln.score <= 12 {
                return genomic;
            }
        }
        let mut best = genomic;
        let candidates = index.imgt_sequence_candidates(chain, kind, q);
        prof::Timer::add("imgt_candidate_count", candidates.len() as u64);
        for id in candidates {
            let Some(segment) = index.segment(id) else { continue; };
            prof::Timer::add("imgt_alignment_count", 1);
            let mut aln = LocalAlignment::reference_alignment(q, &segment.sequence, id, summary, a, forward);
            let span = aln.query_end - aln.query_start;
            if span < 24 || i64::from(aln.score) * 5 < span as i64 * 8 { continue; }
            aln.query_start += a;
            aln.query_end += a;
            if best.map_or(true, |(_, previous)| aln.score > previous.score) {
                best = Some((segment.id, aln));
            }
        }
        best
    }

    fn best_genomic_segment(
        observed: &[u8],
        index: &VdjIndex,
        chain: Chain,
        kind: SegmentKind,
        window: Option<(usize, usize)>,
        summary: &ReceptorSequenceEvidence, forward: bool,
    ) -> Option<(SegmentId, LocalAlignment)> {
        let _timer = prof::Timer::timer(match (kind, forward) {
            (SegmentKind::V, true) => "forward_v", (SegmentKind::V, false) => "reverse_v",
            (SegmentKind::J, true) => "forward_j", (SegmentKind::J, false) => "reverse_j",
            _ => "other_segment",
        });
        let (a, b) = window.unwrap_or((0, observed.len()));
        if a >= b || b > observed.len() {
            return None;
        }
        let q = &observed[a..b];
        // Diagnostic experiment: select V by sequence alone, not mapper nominations.
        static EXHAUSTIVE_V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        let exhaustive_v = kind == SegmentKind::V
            && *EXHAUSTIVE_V.get_or_init(|| std::env::var_os("SC_VDJ_EXHAUSTIVE_V").is_some());

        // Mapper-nominated segments are a strong, cheap prior.  Only fall back to
        // all reference segments if this summary lacks a direct nomination of the
        // requested kind.
        let nominated: Vec<_> = summary
            .segment_ids()
            .filter(|id| {
                index
                    .segment(*id)
                    .is_some_and(|s| s.chain == chain && s.kind == kind)
            })
            .collect();

        let score_one = |id: SegmentId| {
            let s = index.segment(id)?;
            if s.chromosome.is_empty() { return None; }
            let mut x = LocalAlignment::reference_alignment(q, &s.sequence, id, summary, a, forward);
            x.query_start += a;
            x.query_end += a;
            let support_bonus = if exhaustive_v {
                0
            } else {
                summary.segment_support(id).min((i32::MAX / 4) as u32) as i32 * 4
            };
            let score = x.score.saturating_add(support_bonus);
            Some((id, x, score))
        };

        // Opt-in comparison: retain mapper nominations and add sequence candidates.
        // Explicit exhaustive mode remains an independent control.
        if !exhaustive_v {
            let mut candidates = { let _timer = prof::Timer::timer("sequence_candidates"); index.sequence_candidates(chain, kind, q) };
            prof::Timer::add("sequence_candidate_count", candidates.len() as u64);
            if !candidates.is_empty() {
                candidates.extend(nominated.iter().copied());
                candidates.sort_unstable();
                candidates.dedup();
                prof::Timer::add("union_candidate_count", candidates.len() as u64);
                let best = candidates.into_iter().filter_map(score_one)
                    .max_by_key(|(id, _, score)| (*score, std::cmp::Reverse(*id)));
                if let Some((id, aln, _)) = best {
                    let span = aln.query_end.saturating_sub(aln.query_start);
                    collector_trace::CollectorTrace::event(|| format!("{kind:?} seed winner {} {aln:?}: span={span}, required span>=24 and score*5>=span*8; pass={}", index.segment(id).map(|s|s.name.as_str()).unwrap_or("?"), span >= 24 && i64::from(aln.score)*5 >= span as i64*8));
                    if span >= 24 && i64::from(aln.score) * 5 >= span as i64 * 8 {
                        prof::Timer::add("seed_path_accepted", 1);
                        return Some((id, aln));
                    }
                }
            }
        }
        let fallback = if !exhaustive_v && !nominated.is_empty() {
            prof::Timer::add("nominated_fallback", 1);
            nominated
                .into_iter()
                .filter_map(score_one)
                .max_by_key(|(id, _, score)| (*score, std::cmp::Reverse(*id)))
                .map(|(id, aln, _)| (id, aln))
            
        } else {
            prof::Timer::add("all_reference_fallback", 1);
            index
                .segments_for(chain, kind)
                .filter_map(|s| score_one(s.id))
                .max_by_key(|(id, _, score)| (*score, std::cmp::Reverse(*id)))
                .map(|(id, aln, _)| (id, aln))
            
        } ;
        collector_trace::CollectorTrace::event(|| format!("{kind:?} fallback winner={fallback:?}; required score>0"));
        fallback.filter(|(_, a)| a.score > 0)
    }

    fn best_d_bounded(
        observed: &[u8],
        index: &VdjIndex,
        chain: Chain,
        a: usize,
        b: usize,
        summary: &ReceptorSequenceEvidence,
    ) -> (Option<SegmentId>, Option<LocalAlignment>) {
        let _timer = prof::Timer::timer("bounded_d");
        if a >= b || b > observed.len() {
            return (None, None);
        }
        let nominated: Vec<_> = summary
            .segment_ids()
            .filter(|id| {
                index
                    .segment(*id)
                    .is_some_and(|s| s.chain == chain && s.kind == SegmentKind::D)
            })
            .collect();

        let eval = |id: SegmentId| {
            let s = index.segment(id)?;
            let mut x = LocalAlignment::local_alignment(&observed[a..b], &s.sequence);
            if x.score <= 0 {
                return None;
            }
            x.query_start += a;
            x.query_end += a;
            let bonus = summary.segment_support(id).min((i32::MAX / 4) as u32) as i32 * 4;
            let score = x.score.saturating_add(bonus);
            Some((id, x, score))
        };

        let best = if !nominated.is_empty() {
            nominated
                .into_iter()
                .filter_map(|id| eval(id))
                .max_by_key(|(id, _, score)| (*score, std::cmp::Reverse(*id)))
        } else {
            index
                .segments_for(chain, SegmentKind::D)
                .filter_map(|s| eval(s.id))
                .max_by_key(|(id, _, score)| (*score, std::cmp::Reverse(*id)))
        };

        match best {
            Some((id, a, score)) if score >= 4 && a.score > 0 => (Some(id), Some(a)),
            _ => (None, None),
        }
    }

    fn best_constant(
        observed: &[u8],
        index: &VdjIndex,
        chain: Chain,
        j_end: usize,
        summary: &ReceptorSequenceEvidence, forward: bool,
    ) -> Option<ConstantRegionEvidence> {
        let _timer = prof::Timer::timer("constant");
        let nominated: Vec<_> = summary
            .segment_ids()
            .filter(|id| {
                index
                    .segment(*id)
                    .is_some_and(|s| s.chain == chain && s.kind == SegmentKind::C)
            })
            .collect();

        let eval = |id: SegmentId| {
            let s = index.segment(id)?;
            let aln = LocalAlignment::reference_alignment(&observed[j_end.min(observed.len())..], &s.sequence, id, summary, j_end.min(observed.len()), forward);
            let support = summary.segment_support(id);
            let bonus = support.min((i32::MAX / 8) as u32) as i32 * 8;
            Some((id, aln.score.saturating_add(bonus), support))
        };

        let best = if !nominated.is_empty() {
            nominated
                .into_iter()
                .filter_map(|id| eval(id))
                .max_by_key(|(id, score, _)| (*score, std::cmp::Reverse(*id)))
        } else {
            index
                .segments_for(chain, SegmentKind::C)
                .filter_map(|s| eval(s.id))
                .max_by_key(|(id, score, _)| (*score, std::cmp::Reverse(*id)))
        }?;

        if best.1 <= 0 {
            return None;
        }
        let s = index.segment(best.0)?;
        Some(ConstantRegionEvidence {
            segment: best.0,
            supporting_features: best.2,
            sequence: s.sequence.clone(),
        })
    }
}

struct Measured {
    junction: JunctionStructure,
    naive: Vec<u8>,
}
impl LocalAlignment {
    fn ordered_vj(self, j: LocalAlignment) -> bool {
        self.query_start < j.query_start && self.query_end < j.query_end
    }
}

impl JunctionStructure {
    fn measure_junction(
        observed: &[u8],
        v: &[u8],
        va: LocalAlignment,
        d: Option<&[u8]>,
        da: Option<LocalAlignment>,
        j: &[u8],
        ja: LocalAlignment,
    ) -> Option<Measured> {
        if va.reference_end > v.len()
            || ja.reference_end > j.len()
            || va.query_end > observed.len()
            || ja.query_start > observed.len()
        {
            return None;
        }
        let v_del_3 = u16::try_from(v.len().checked_sub(va.reference_end)?).ok()?;
        let j_del_5 = u16::try_from(ja.reference_start).ok()?;
        let (p_v3, n1, p_d5, d_del_5, d_retained, d_del_3, p_d3, n2, p_j5, ambiguous) =
            if let (Some(dref), Some(da)) = (d, da) {
                if va.query_end > da.query_start
                    || da.query_end > ja.query_start
                    || da.reference_end > dref.len()
                {
                    return None;
                }
                let ls = JunctionStructure::split_junction(
                    &observed[va.query_end..da.query_start],
                    &v[..va.reference_end],
                    &dref[da.reference_start..da.reference_end],
                );
                let rs = JunctionStructure::split_junction(
                    &observed[da.query_end..ja.query_start],
                    &dref[da.reference_start..da.reference_end],
                    &j[ja.reference_start..],
                );
                (
                    ls.left_p,
                    ls.n,
                    ls.right_p,
                    Some(da.reference_start as u16),
                    dref[da.reference_start..da.reference_end].to_vec(),
                    Some((dref.len() - da.reference_end) as u16),
                    rs.left_p,
                    rs.n,
                    rs.right_p,
                    ls.ambiguous || rs.ambiguous,
                )
            } else {
                let overlap = va.query_end > ja.query_start;
                // No unassigned gap is established when the annotations overlap.
                // Keep the observed sequence intact and flag the structural estimate.
                let s = JunctionStructure::split_junction(
                    &observed[va.query_end..ja.query_start.max(va.query_end)],
                    &v[..va.reference_end],
                    &j[ja.reference_start..],
                );
                (
                    s.left_p,
                    s.n,
                    Vec::new(),
                    None,
                    Vec::new(),
                    None,
                    Vec::new(),
                    Vec::new(),
                    s.right_p,
                    s.ambiguous || overlap,
                )
            };
        let mut naive = Vec::new();
        naive.extend_from_slice(&v[..va.reference_end]);
        naive.extend_from_slice(&p_v3);
        naive.extend_from_slice(&n1);
        naive.extend_from_slice(&p_d5);
        naive.extend_from_slice(&d_retained);
        naive.extend_from_slice(&p_d3);
        naive.extend_from_slice(&n2);
        naive.extend_from_slice(&p_j5);
        naive.extend_from_slice(&j[ja.reference_start..]);
        Some(Measured {
            junction: JunctionStructure {
                v_del_3,
                p_v3,
                n1,
                p_d5,
                d_del_5,
                d_retained,
                d_del_3,
                p_d3,
                n2,
                p_j5,
                j_del_5,
                pn_alternative: ambiguous,
            },
            naive,
        })
    }
}
const MAX_P: usize = 12;
struct Split {
    left_p: Vec<u8>,
    n: Vec<u8>,
    right_p: Vec<u8>,
    ambiguous: bool,
}
impl JunctionStructure {
    fn split_junction(junction: &[u8], left: &[u8], right: &[u8]) -> Split {
        let lm = MAX_P.min(left.len()).min(junction.len());
        let rm = MAX_P.min(right.len()).min(junction.len());
        let mut c = Vec::new();
        for lp in 0..=lm {
            let el = int_to_dna::IntToDna::reverse_complement_iupac(&left[left.len() - lp..]);
            if junction.get(..lp) != Some(el.as_slice()) {
                continue;
            }
            for rp in 0..=rm.min(junction.len() - lp) {
                let er = int_to_dna::IntToDna::reverse_complement_iupac(&right[..rp]);
                if junction.get(junction.len() - rp..) != Some(er.as_slice()) {
                    continue;
                }
                c.push((lp, rp))
            }
        }
        c.sort_by(|a, b| {
            (b.0 + b.1)
                .cmp(&(a.0 + a.1))
                .then_with(|| b.0.cmp(&a.0))
                .then_with(|| b.1.cmp(&a.1))
        });
        let (lp, rp) = c.first().copied().unwrap_or((0, 0));
        Split {
            left_p: junction[..lp].to_vec(),
            n: junction[lp..junction.len() - rp].to_vec(),
            right_p: junction[junction.len() - rp..].to_vec(),
            ambiguous: c.len() > 1,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct ProductivityAssessment {
    productive: bool,
    in_frame: bool,
    stop_codon: bool,
    status: ProductivityStatus,
    junction: Vec<u8>,
    junction_aa: Vec<u8>,
    cdr3: Vec<u8>,
    cdr3_aa: Vec<u8>,
}

impl ProductivityAssessment {
    fn empty_productivity(status: ProductivityStatus) -> ProductivityAssessment {
        ProductivityAssessment {
            productive: false,
            in_frame: false,
            stop_codon: false,
            status,
            junction: Vec::new(),
            junction_aa: Vec::new(),
            cdr3: Vec::new(),
            cdr3_aa: Vec::new(),
        }
    }

    /// Determine receptor productivity from conserved receptor anchors.  Prefer the
    /// annotated V CDS frame when it exists.  Some otherwise usable V segments do
    /// not carry a CDS start in the source annotation; for those segments, infer
    /// the frame from the conserved V cysteine and J F/W-G-X-G anchors instead of
    /// discarding the reconstructed receptor.
    fn assess_productivity(
        observed: &[u8],
        v_aln: LocalAlignment,
        j_aln: LocalAlignment,
        v_coding_start: Option<usize>,
        j_reference: &[u8],
    ) -> ProductivityAssessment {
        let original = ProductivityAssessment::assess_productivity_observed(observed, v_aln, j_aln, v_coding_start, j_reference);
        ProductivityAssessment::rescue_reference_j(observed, v_aln, j_aln, v_coding_start, j_reference, &original)
            .unwrap_or(original)
    }

    /// Complete only the downstream J motif, never the unobserved junction.
    /// The F/W codon must be observed; no inferred bases enter AIRR junction/CDR3.
    fn rescue_reference_j(
        observed: &[u8], v_aln: LocalAlignment, j_aln: LocalAlignment,
        v_coding_start: Option<usize>, j_reference: &[u8], original: &ProductivityAssessment,
    ) -> Option<ProductivityAssessment> {
        if !matches!(original.status, ProductivityStatus::InsufficientJSequence | ProductivityStatus::MissingVCodingStart) {
            return None;
        }
        let anchor = ProductivityAssessment::j_reference_anchor(j_reference)?;
        let motif_end = anchor.checked_add(12)?;
        let q_span = j_aln.query_end.checked_sub(j_aln.query_start)?;
        let r_span = j_aln.reference_end.checked_sub(j_aln.reference_start)?;
        if q_span != r_span || q_span < 6 || j_aln.reference_start > anchor
            || j_aln.reference_end < anchor + 3 || j_aln.reference_end >= motif_end
            || j_aln.query_end > observed.len() {
            return None;
        }
        let q_anchor = j_aln.query_start.checked_add(anchor - j_aln.reference_start)?;
        let q_end = q_anchor.checked_add(12)?;
        let frame = q_anchor % 3;
        if let Some(cds) = v_coding_start {
            let v_frame = (v_aln.query_start as isize - v_aln.reference_start as isize + cds as isize).rem_euclid(3) as usize;
            if v_frame != frame { return None; }
        }
        // Use observed bases beyond the alignment first. Only append beyond the
        // actual fragment end, and only through the conserved J motif.
        let mut completed = observed[..observed.len().min(q_end)].to_vec();
        if completed.len() < q_end {
            let ref_start = j_aln.reference_end.checked_add(completed.len().checked_sub(j_aln.query_end)?)?;
            completed.extend_from_slice(j_reference.get(ref_start..motif_end)?);
        }
        let mut extended = j_aln;
        extended.query_end = q_end;
        extended.reference_end = motif_end;
        let mut result = ProductivityAssessment::assess_productivity_in_frame(&completed, v_aln, extended, frame, j_reference);
        if !result.productive || result.junction.is_empty() || q_anchor + 3 > observed.len() {
            return None;
        }
        // The existing motif scanner can find an earlier motif. Require the
        // projected anchor, so no reference-completed junction can leak to AIRR.
        let v_end = v_aln.query_end.min(observed.len());
        let v_c = (frame..v_end.saturating_sub(2)).step_by(3)
            .filter(|&q| q >= v_aln.query_start.max(v_aln.query_end.saturating_sub(90)))
            .filter(|&q| ProductivityAssessment::codon(observed[q], observed[q+1], observed[q+2]) == b'C').last()?;
        if result.junction.as_slice() != observed.get(v_c..q_anchor+3)? { return None; }
        result.status = ProductivityStatus::ProductiveReferenceJ;
        Some(result)
    }

    fn assess_productivity_observed(
        observed: &[u8],
        v_aln: LocalAlignment,
        j_aln: LocalAlignment,
        v_coding_start: Option<usize>,
        j_reference: &[u8],
    ) -> ProductivityAssessment {
        let annotated = v_coding_start.map(|cds_start| {
            let delta = v_aln.reference_start as isize - cds_start as isize;
            let frame = (v_aln.query_start as isize - delta).rem_euclid(3) as usize;
            ProductivityAssessment::assess_productivity_in_frame(observed, v_aln, j_aln, frame, j_reference)
        });
        let rescue = true;
        if let Some(p) = annotated.as_ref() {
            if !rescue || !matches!(p.status, ProductivityStatus::MissingVAnchor | ProductivityStatus::MissingJAnchor | ProductivityStatus::InsufficientJSequence | ProductivityStatus::InvalidAnchorOrder) {
                return p.clone();
            }
        }
        ProductivityAssessment::infer_anchor_frame(observed, v_aln, j_aln, j_reference, rescue)
            .or(annotated)
            .unwrap_or_else(|| ProductivityAssessment::empty_productivity(ProductivityStatus::MissingVCodingStart))
    }

    /// Infer a frame only from a unique ordered conserved anchor pair. A stop
    /// codon is evidence of non-productivity, not a reason to choose another frame.
    fn infer_anchor_frame(
        observed: &[u8], v_aln: LocalAlignment, j_aln: LocalAlignment,
        j_reference: &[u8], allow_partial: bool,
    ) -> Option<ProductivityAssessment> {
        let mut candidates = (0..3)
            .map(|frame| ProductivityAssessment::assess_productivity_in_frame(observed, v_aln, j_aln, frame, j_reference))
            .filter(|p| matches!(p.status, ProductivityStatus::Productive | ProductivityStatus::StopCodon));
        if let Some(first) = candidates.next() {
            return if candidates.next().is_none() { Some(first) } else { None };
        }
        if !allow_partial { return None; }
        // When the J motif is outside the observed fragment, its reference
        // coordinate can still suggest a frame. Do not invent a complete junction
        // or a productive call: the observed V cysteine must agree with that frame.
        let anchor = ProductivityAssessment::j_reference_anchor(j_reference)?;
        let frame = (j_aln.query_start as isize + anchor as isize
            - j_aln.reference_start as isize).rem_euclid(3) as usize;
        let p = ProductivityAssessment::assess_productivity_in_frame(observed, v_aln, j_aln, frame, j_reference);
        if p.status == ProductivityStatus::InsufficientJSequence { Some(p) } else { None }
    }

    fn assess_productivity_in_frame(
        observed: &[u8],
        v_aln: LocalAlignment,
        j_aln: LocalAlignment,
        frame: usize,
        j_reference: &[u8],
    ) -> ProductivityAssessment {
        const V_ANCHOR_WINDOW: usize = 90;
        const J_ANCHOR_WINDOW: usize = 120;

        let rearr_end = j_aln.query_end.min(observed.len());
        if rearr_end < 3 {
            return ProductivityAssessment::empty_productivity(ProductivityStatus::TooShort);
        }

        let v_start = v_aln
            .query_start
            .max(v_aln.query_end.saturating_sub(V_ANCHOR_WINDOW));
        let v_end = v_aln.query_end.min(rearr_end);
        let j_start = j_aln.query_start.min(rearr_end);
        let j_end = j_aln
            .query_end
            .min(if v_aln.query_end > j_aln.query_start { rearr_end } else { j_start.saturating_add(J_ANCHOR_WINDOW) })
            .min(rearr_end);

        let mut v_c = None;
        let mut q = frame;
        while q + 3 <= v_end {
            if q >= v_start && ProductivityAssessment::codon(observed[q], observed[q + 1], observed[q + 2]) == b'C' {
                v_c = Some(q);
            }
            q += 3;
        }
        let Some(v_c) = v_c else {
            return ProductivityAssessment::empty_productivity(ProductivityStatus::MissingVAnchor);
        };

        let mut j_anchor = None;
        let mut q = frame;
        while q + 12 <= j_end {
            if q >= j_start {
                let a0 = ProductivityAssessment::codon(observed[q], observed[q + 1], observed[q + 2]);
                let a1 = ProductivityAssessment::codon(observed[q + 3], observed[q + 4], observed[q + 5]);
                let a3 = ProductivityAssessment::codon(observed[q + 9], observed[q + 10], observed[q + 11]);
                if matches!(a0, b'F' | b'W') && a1 == b'G' && a3 == b'G' {
                    j_anchor = Some(q);
                    break;
                }
            }
            q += 3;
        }
        let Some(j_anchor) = j_anchor else {
            // Absence of the conserved J motif is only evidence of an invalid
            // receptor if the observed J alignment actually covers the motif in
            // the assigned germline J segment.  Shallow/truncated reads often end
            // before F/W-G-X-G; those are unclassifiable, not unproductive.
            if let Some(reference_anchor) = ProductivityAssessment::j_reference_anchor(j_reference) {
                let reference_anchor_end = reference_anchor.saturating_add(12);
                if j_aln.reference_start > reference_anchor
                    || j_aln.reference_end < reference_anchor_end
                {
                    return ProductivityAssessment::empty_productivity(ProductivityStatus::InsufficientJSequence);
                }
            }
            return ProductivityAssessment::empty_productivity(ProductivityStatus::MissingJAnchor);
        };
        if v_c >= j_anchor {
            return ProductivityAssessment::empty_productivity(ProductivityStatus::InvalidAnchorOrder);
        }

        let stop_codon = (v_c..rearr_end.saturating_sub(2))
            .step_by(3)
            .any(|q| ProductivityAssessment::codon(observed[q], observed[q + 1], observed[q + 2]) == b'*');

        let junction_end = (j_anchor + 3).min(observed.len());
        let junction = observed[v_c..junction_end].to_vec();
        let junction_aa = ProductivityAssessment::translate(&junction);
        let cdr3 = if junction.len() >= 6 {
            junction[3..junction.len() - 3].to_vec()
        } else {
            Vec::new()
        };
        let cdr3_aa = ProductivityAssessment::translate(&cdr3);

        ProductivityAssessment {
            productive: !stop_codon,
            in_frame: true,
            stop_codon,
            status: if stop_codon {
                ProductivityStatus::StopCodon
            } else {
                ProductivityStatus::Productive
            },
            junction,
            junction_aa,
            cdr3,
            cdr3_aa,
        }
    }

    fn j_reference_anchor(reference: &[u8]) -> Option<usize> {
        if reference.len() < 12 {
            return None;
        }
        (0..=reference.len() - 12).find(|&q| {
            let a0 = ProductivityAssessment::codon(reference[q], reference[q + 1], reference[q + 2]);
            let a1 = ProductivityAssessment::codon(reference[q + 3], reference[q + 4], reference[q + 5]);
            let a3 = ProductivityAssessment::codon(reference[q + 9], reference[q + 10], reference[q + 11]);
            matches!(a0, b'F' | b'W') && a1 == b'G' && a3 == b'G'
        })
    }

    fn translate(seq: &[u8]) -> Vec<u8> {
        seq.chunks_exact(3)
            .map(|x| ProductivityAssessment::codon(x[0], x[1], x[2]))
            .collect()
    }

    fn codon(a: u8, b: u8, c: u8) -> u8 {
        match (a, b, c) {
            (b'T', b'T', b'T' | b'C') => b'F',
            (b'T', b'T', _) => b'L',
            (b'T', b'C', _) => b'S',
            (b'T', b'A', b'T' | b'C') => b'Y',
            (b'T', b'A', _) => b'*',
            (b'T', b'G', b'A') => b'*',
            (b'T', b'G', b'G') => b'W',
            (b'T', b'G', _) => b'C',
            (b'C', b'T', _) => b'L',
            (b'C', b'C', _) => b'P',
            (b'C', b'A', b'T' | b'C') => b'H',
            (b'C', b'A', _) => b'Q',
            (b'C', b'G', _) => b'R',
            (b'A', b'T', b'T' | b'C' | b'A') => b'I',
            (b'A', b'T', b'G') => b'M',
            (b'A', b'C', _) => b'T',
            (b'A', b'A', b'T' | b'C') => b'N',
            (b'A', b'A', _) => b'K',
            (b'A', b'G', b'T' | b'C') => b'S',
            (b'A', b'G', _) => b'R',
            (b'G', b'T', _) => b'V',
            (b'G', b'C', _) => b'A',
            (b'G', b'A', b'T' | b'C') => b'D',
            (b'G', b'A', _) => b'E',
            (b'G', b'G', _) => b'G',
            _ => b'X',
        }
    }
}

impl Recombination {
    pub fn validate_recombination(&self, index: &VdjIndex) -> Result<()> {
        let v = index
            .segment(self.v)
            .ok_or_else(|| anyhow::anyhow!("missing V segment"))?;
        let j = index
            .segment(self.j)
            .ok_or_else(|| anyhow::anyhow!("missing J segment"))?;
        if v.chain != self.chain
            || v.kind != SegmentKind::V
            || j.chain != self.chain
            || j.kind != SegmentKind::J
        {
            bail!("recombination segment/chain mismatch")
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn aln(query_start: usize, query_end: usize) -> LocalAlignment {
        LocalAlignment {
            score: 1,
            query_start,
            query_end,
            reference_start: 0,
            reference_end: query_end - query_start,
        }
    }

    #[test]
    fn productive_heavy_loci_without_d_assignment_are_retained() {
        use crate::index::{Strand, VdjSegment};
        let v = b"AAAATGTGCC";
        let j = b"TGGGGTAAAGGTGCC";
        let observed = b"AAAATGTGCCAAATGGGGTAAAGGTGCC";
        for chain in [Chain::Igh, Chain::Trb, Chain::Trd] {
            let segment = |name: &str, kind: SegmentKind, start: u32, seq: &[u8]| VdjSegment {
                id: 0,
                name: name.into(),
                transcript_id: name.into(),
                gene_id: name.into(),
                chain,
                kind,
                chromosome: "chr1".into(),
                start,
                end: start + seq.len() as u32,
                strand: Strand::Plus,
                exon_blocks: vec![(start, start + seq.len() as u32)],
                coding_start: (kind == SegmentKind::V).then_some(1),
                sequence: seq.to_vec(),
            };
            let index = VdjIndex::from_segments(vec![
                segment("V", SegmentKind::V, 100, v),
                segment("J", SegmentKind::J, 300, j),
            ]).unwrap();
            let mut evidence = ReceptorSequenceEvidence::default();
            for (i, base) in b"ACGT".iter().enumerate() {
                evidence.base_counts[i] = observed.iter().map(|x| u32::from(x == base)).collect();
                evidence.base_max_qual[i] = vec![40; observed.len()];
            }
            assert_eq!(ReceptorSequenceEvidence::identify_summary_result(&ReceptorSequenceEvidence::default(), &index, chain).unwrap_err(), "reject_empty_consensus");
            let r = identify_summary(&evidence, &index, chain).expect("retain unresolved D");
            assert_eq!(r.chain, chain);
            assert!(r.d.is_none());
            assert!(r.productive);
            assert!(!r.cdr3.is_empty());
            assert!(r.stable_id.to_string().starts_with("HC:4"));
            let decoded = r.stable_id.decode_numeric_candidates().unwrap();
            assert_eq!(decoded.len(), 1);
            assert_eq!(decoded[0].chain, Some(chain));
            assert!(decoded[0].d_id.is_none());
            assert!(decoded[0].d_del_5.is_none());
            assert!(r.stable_id.decode(&index).unwrap().d.is_none());
            assert_eq!(r.stable_id.to_v3(&index).unwrap(), r.stable_id);
            assert!(r.stable_id.structural_id(&chain.to_string()).is_ok());
        }
    }

    #[test]
    fn productivity_uses_conserved_anchors_not_sequence_start() {
        // Coding frame starts at nucleotide 1: a one-base 5' UTR prefix must not
        // make an otherwise productive V-J sequence appear out of frame.
        let observed = b"AAAATGTGCCAAATGGGGTAAAGGTGCC";
        let p = ProductivityAssessment::assess_productivity(
            observed,
            aln(1, 10),
            aln(13, 28),
            Some(0),
            b"TGGGGTAAAGGTGCC",
        );
        assert!(p.productive);
        assert!(p.in_frame);
        assert!(!p.stop_codon);
        assert!(!p.junction_aa.is_empty());
    }

    #[test]
    fn productivity_reports_stop_in_selected_vj_frame() {
        let observed = b"AAAATGTGCCTAATGGGGTAAAGGTGCC";
        let p = ProductivityAssessment::assess_productivity(
            observed,
            aln(1, 10),
            aln(13, 28),
            Some(0),
            b"TGGGGTAAAGGTGCC",
        );
        assert!(!p.productive);
        assert!(p.in_frame);
        assert!(p.stop_codon);
    }

    #[test]
    fn productivity_rejects_v_and_j_anchors_in_different_frames() {
        // V conserved C is in frame 1, while an inserted nucleotide shifts the
        // J F/W-G-X-G motif into frame 2.
        let observed = b"AAAATGTAAACTGGGGTAAAGGT";
        let p = ProductivityAssessment::assess_productivity(observed, aln(1, 10), aln(11, 23), Some(0), b"TGGGGTAAAGGT");
        assert!(!p.productive);
        assert!(!p.in_frame);
        assert!(!p.stop_codon);
    }

    #[test]
    fn productivity_without_v_cds_infers_unique_anchor_frame() {
        let observed = b"AAAATGTGCCAAATGGGGTAAAGGTGCC";
        let p = ProductivityAssessment::assess_productivity(observed, aln(1, 10), aln(13, 28), None, b"TGGGGTAAAGGTGCC");
        assert!(p.productive);
        assert!(p.in_frame);
        assert!(!p.stop_codon);
        assert_eq!(p.status, ProductivityStatus::Productive);
        assert!(!p.junction_aa.is_empty());
    }

    #[test]
    fn frame_rescue_preserves_unknown_when_j_motif_is_truncated() {
        let observed = b"AAAATGTGCCAAATGGGGT";
        let p = ProductivityAssessment::infer_anchor_frame(observed, aln(1, 10), aln(13, 19), b"TGGGGTAAAGGTGCC", true).unwrap();
        assert_eq!(p.status, ProductivityStatus::InsufficientJSequence);
        assert!(!p.productive);
        assert!(p.junction.is_empty());
    }

    #[test]
    fn productivity_without_v_cds_stays_unknown_without_anchor_pair() {
        let observed = b"AAAAAAAAAAAAAAAAAAAAAAAAAAAA";
        let p = ProductivityAssessment::assess_productivity(observed, aln(1, 10), aln(13, 28), None, b"TGGGGTAAAGGTGCC");
        assert!(!p.productive);
        assert_eq!(p.status, ProductivityStatus::MissingVCodingStart);
        assert!(p.status.is_unknown());
    }

    #[test]
    fn productivity_does_not_call_missing_j_anchor_when_j_is_truncated() {
        // The germline J contains W-G-X-G, but the observed/aligned J ends
        // before the complete motif.  Lack of the anchor is therefore lack of
        // evidence, not evidence that the rearrangement is unproductive.
        let observed = b"AAAATGTGCCAAATGGGGT";
        let p = ProductivityAssessment::assess_productivity(
            observed,
            aln(1, 10),
            LocalAlignment {
                score: 1,
                query_start: 13,
                query_end: 19,
                reference_start: 0,
                reference_end: 6,
            },
            Some(0),
            b"TGGGGTAAAGGTGCC",
        );
        assert!(p.productive);
        assert_eq!(p.status, ProductivityStatus::ProductiveReferenceJ);
        assert!(!p.status.is_unknown());
    }

    #[test]
    fn reference_j_rescue_preserves_observed_junction() {
        let observed = b"AAAATGTGCCAAATGGGGT";
        let v = aln(1, 10);
        let j = LocalAlignment { score: 12, query_start: 13, query_end: 19, reference_start: 0, reference_end: 6 };
        let reference = b"TGGGGTAAAGGTGCC";
        let original = ProductivityAssessment::assess_productivity_observed(observed, v, j, Some(0), reference);
        let rescued = ProductivityAssessment::rescue_reference_j(observed, v, j, Some(0), reference, &original).unwrap();
        assert_eq!(rescued.status, ProductivityStatus::ProductiveReferenceJ);
        assert_eq!(rescued.junction, b"TGTGCCAAATGG");
        assert!(rescued.productive);
        let mutated = b"AAAATGTGCCAAATGGGGTTAAGGT";
        assert!(ProductivityAssessment::rescue_reference_j(mutated, v, j, Some(0), reference, &original).is_none());
    }

    #[test]
    fn productivity_keeps_missing_j_anchor_when_anchor_region_is_covered() {
        // If the alignment covers the germline anchor coordinates but the
        // observed sequence does not contain the motif in the receptor frame,
        // MissingJAnchor remains a real unproductive classification.
        let observed = b"AAAATGTGCCAAACCCCCCCCCCCCGCC";
        let p = ProductivityAssessment::assess_productivity(
            observed,
            aln(1, 10),
            LocalAlignment {
                score: 1,
                query_start: 13,
                query_end: 28,
                reference_start: 0,
                reference_end: 15,
            },
            Some(0),
            b"TGGGGTAAAGGTGCC",
        );
        assert!(!p.productive);
        assert_eq!(p.status, ProductivityStatus::MissingJAnchor);
        assert!(!p.status.is_unknown());
    }

    #[test]
    fn packed_boundary_matches_exact_placement() {
        let reference = b"ACGTGCTAGCTACGATCGTACGCTAGCATCGATGCTACGT";
        let query = [b"TTT".as_slice(), reference.as_slice(), b"AAA".as_slice()].concat();
        assert_eq!(LocalAlignment::packed_boundary(&query, reference), Some(LocalAlignment::ungapped_alignment(&query, reference)));
    }

    #[test]
    fn local_alignment_reports_geometry() {
        let h = LocalAlignment::local_alignment(b"TTTAACCGGTTGGG", b"AACCGGTT");
        assert_eq!(
            (
                h.score,
                h.query_start,
                h.query_end,
                h.reference_start,
                h.reference_end
            ),
            (16, 3, 11, 0, 8)
        );
    }
}
