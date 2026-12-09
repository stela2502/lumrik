use crate::cellrep::{CellEvidence, ReceptorSequenceEvidence};
use crate::index::{
    reference_base_matches, reverse_complement, Chain, SegmentId, SegmentKind, VdjIndex,
};
use anyhow::{bail, Result};
use onehot_dna::OneHotSequence;

mod constant_region_linkage;
mod identifier;
mod recombination_evidence_rescan;
pub use identifier::{
    DecodedNumericRecombinationId, DecodedRecombinationId, ReceptorRole, RecombinationId,
};
pub(crate) use recombination_evidence_rescan::{
    rescue_missing_constants_from_bam, rescue_missing_constants_from_bam_with_report,
    rescue_missing_constants_from_bam_with_report_and_progress,
};
pub use recombination_evidence_rescan::{
    RecombinationEvidenceRescanProgress, RecombinationEvidenceRescanReport,
    RecombinationRescanCall, RecombinationRescanCandidate,
};

use constant_region_linkage::rescue_missing_constant_regions;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct LocalAlignment {
    pub score: i32,
    pub query_start: usize,
    pub query_end: usize,
    pub reference_start: usize,
    pub reference_end: usize,
}

pub fn local_alignment(query: &[u8], reference: &[u8]) -> LocalAlignment {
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
            let ms = if reference_base_matches(r, q) { 2 } else { -2 };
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

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ReceptorLinkageSupport {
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
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ProductivityStatus {
    Productive,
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
    pub receptor_linkage: ReceptorLinkageSupport,
    pub stable_id: RecombinationId,
}

pub fn identify_cell_recombinations(
    cell: &CellEvidence,
    index: &VdjIndex,
    min_overlap: usize,
) -> Vec<Recombination> {
    let work: Vec<_> = cell
        .chains(index)
        .into_iter()
        .map(|chain| ChainWork {
            cell,
            index,
            chain,
            min_overlap,
        })
        .collect();
    work.into_iter().flat_map(process_chain_work).collect()
}

/// One independently executable cell/locus unit.  This is deliberately kept
/// free of shared mutable state so callers can later collect `ChainWork` items
/// and process them with Rayon without touching the assembly implementation.
#[derive(Clone, Copy)]
pub struct ChainWork<'a> {
    pub cell: &'a CellEvidence,
    pub index: &'a VdjIndex,
    pub chain: Chain,
    pub min_overlap: usize,
}

/// Perform all summary collapsing and recombination identification for exactly
/// one cell/locus work unit.
pub fn process_chain_work(work: ChainWork<'_>) -> Vec<Recombination> {
    process_chain_work_report(work, &mut std::collections::BTreeMap::new())
}

pub(crate) fn process_chain_work_report(
    work: ChainWork<'_>,
    counts: &mut std::collections::BTreeMap<&'static str, usize>,
) -> Vec<Recombination> {
    const MAX_FINAL_RECOMBINATIONS_PER_LOCUS: usize = 2;
    let mut count = |key, n| *counts.entry(key).or_default() += n;
    count("cells_attempted", 1);

    let phase_started = std::time::Instant::now();
    let summaries = work.cell.summaries_for_chain(work.chain);

    let mut ranked: Vec<_> = summaries.iter().collect();
    let has = |s: &ReceptorSequenceEvidence, kind| {
        s.segment_ids().any(|id| {
            work.index
                .segment(id)
                .is_some_and(|seg| seg.chain == work.chain && seg.kind == kind)
        })
    };
    ranked.sort_by_key(|s| {
        std::cmp::Reverse((
            has(s, SegmentKind::V) && has(s, SegmentKind::J),
            s.supporting_umis.len(),
            s.support_features,
            s.len(),
        ))
    });
    let mut calls = Vec::new();
    for &summary in &ranked {
        if summary.fallback_only {
            continue;
        }
        if calls.len() >= MAX_FINAL_RECOMBINATIONS_PER_LOCUS {
            break;
        }
        if !has(summary, SegmentKind::V) || !has(summary, SegmentKind::J) {
            count("skipped_missing_mapper_vj", 1);
            continue;
        }
        count("summaries_attempted", 1);
        match identify_summary_result(summary, work.index, work.chain) {
            Ok(mut call) => {
                count("summaries_reconstructed", 1);
                if !calls
                    .iter()
                    .any(|r: &Recombination| (r.v, r.d, r.j) == (call.v, call.d, call.j))
                {
                    complete_constant_collector(&mut call, summary, &ranked, work, &mut count);
                    calls.push(call);
                } else {
                    count("discarded_duplicate_vdj", 1);
                }
            }
            Err(reason) => count(reason, 1),
        }
    }

    count(
        "diagnostic_direct_ns",
        phase_started.elapsed().as_nanos().min(usize::MAX as u128) as usize,
    );
    let phase_started = std::time::Instant::now();
    if calls.is_empty() {
        let mut stats = run_stats::RunStats::new(None, 0.0, 0);
        let originals: Vec<_> = ranked.iter().copied().filter(|s| s.fallback_only).collect();
        let mut candidates = Vec::new();
        // First recover mapper-supported connections, without reference discovery.
        for &seed in &originals {
            if !has(seed, SegmentKind::V) && !has(seed, SegmentKind::J) {
                continue;
            }
            let mut model = seed.clone();
            let donors: Vec<_> = originals
                .iter()
                .copied()
                .filter(|d| !std::ptr::eq(*d, seed))
                .collect();
            model.rescue_extend_from_donors(&donors, work.index, work.min_overlap, &mut stats);
            let (matched, extended) =
                work.cell
                    .recruit_remaining_unmapped(&mut model, work.index, work.min_overlap);
            count("fallback_unmapped_matched", matched);
            count("fallback_unmapped_extended", extended);
            count("fallback_assembly_seeds", 1);
            if has(&model, SegmentKind::V) && has(&model, SegmentKind::J) {
                if let Ok(mut call) = identify_summary_result(&model, work.index, work.chain) {
                    count("fallback_assembly_calls", 1);
                    complete_constant_collector(&mut call, &model, &ranked, work, &mut count);
                    calls.push(call);
                    break;
                }
            }
            candidates.push(model);
        }
        count(
            "diagnostic_assembly_ns",
            phase_started.elapsed().as_nanos().min(usize::MAX as u128) as usize,
        );
        let reference_started = std::time::Instant::now();
        count(
            "fallback_nw_attempts",
            stats.get_issue_count("vdj.model_route.final_nw_attempts"),
        );
        count(
            "fallback_nw_merges",
            stats.get_issue_count("vdj.model_route.final_nw_merges"),
        );
        // Reference discovery is a last resort, and only for a missing V or J.
        if calls.is_empty() {
            candidates.extend(ranked.iter().copied().filter(|s| !s.fallback_only).cloned());
            candidates.sort_by_key(|s| {
                std::cmp::Reverse((s.supporting_umis.len(), s.support_features, s.len()))
            });
            for model in &candidates {
                if has(model, SegmentKind::V) == has(model, SegmentKind::J) {
                    continue;
                }
                count("fallback_reference_attempts", 1);
                if let Ok(mut call) =
                    identify_summary_result_mode(model, work.index, work.chain, true)
                {
                    count("fallback_reference_calls", 1);
                    complete_constant_collector(&mut call, model, &ranked, work, &mut count);
                    calls.push(call);
                    break;
                }
            }
        }
        count(
            "diagnostic_reference_ns",
            reference_started
                .elapsed()
                .as_nanos()
                .min(usize::MAX as u128) as usize,
        );
    }
    count(
        "diagnostic_rescue_ns",
        phase_started.elapsed().as_nanos().min(usize::MAX as u128) as usize,
    );
    let phase_started = std::time::Instant::now();
    // The transient summary count may exceed two because unlinked fragments are
    // intentionally kept apart.  A cell cannot retain two resolved calls for the
    // same V-(D)-J recombination merely because their reconstructed junctions differ.
    // Prefer independent molecule support first, then raw feature/read support.
    calls.sort_by(|a, b| {
        b.supporting_umis
            .cmp(&a.supporting_umis)
            .then_with(|| b.supporting_features.cmp(&a.supporting_features))
            .then_with(|| a.stable_id.to_string().cmp(&b.stable_id.to_string()))
    });
    let mut seen_vdj =
        std::collections::HashSet::<(SegmentId, Option<SegmentId>, SegmentId)>::new();
    let before = calls.len();
    calls.retain(|r| seen_vdj.insert((r.v, r.d, r.j)));
    count("discarded_duplicate_vdj", before - calls.len());
    let before = calls.len();
    calls.truncate(MAX_FINAL_RECOMBINATIONS_PER_LOCUS);
    count("discarded_locus_limit", before - calls.len());
    count(
        if calls.is_empty() {
            "cells_without_call"
        } else {
            "cells_with_call"
        },
        1,
    );

    rescue_missing_constant_regions(&mut calls, work.cell, work.index, work.chain);
    count(
        "diagnostic_finalize_ns",
        phase_started.elapsed().as_nanos().min(usize::MAX as u128) as usize,
    );
    calls
}

/// Complete an accepted VJ without changing its observed rearrangement.
fn complete_constant_collector(
    call: &mut Recombination,
    seed: &ReceptorSequenceEvidence,
    donors: &[&ReceptorSequenceEvidence],
    work: ChainWork<'_>,
    count: &mut impl FnMut(&'static str, usize),
) {
    if call.constant.is_some() {
        return;
    }
    count("constant_completion_missing", 1);
    let started = std::time::Instant::now();
    let mut stats = run_stats::RunStats::new(None, 0.0, 0);
    let mut best = None;
    let mut ambiguous = false;
    for &donor in donors {
        if std::ptr::eq(seed, donor) || donor.segment_support(call.j) == 0 {
            continue;
        }
        let constants: Vec<_> = donor
            .segment_ids()
            .filter(|&id| {
                work.index
                    .segment(id)
                    .is_some_and(|s| s.chain == work.chain && s.kind == SegmentKind::C)
            })
            .collect();
        if constants.is_empty() {
            continue;
        }
        count("constant_completion_donors", 1);
        let mut model = seed.clone();
        if !model.merge_constant_donor(donor, work.index, work.min_overlap, &mut stats, false)
            && !model.merge_constant_donor(donor, work.index, work.min_overlap, &mut stats, true)
        {
            continue;
        }
        let (matched, extended) =
            work.cell
                .recruit_remaining_unmapped(&mut model, work.index, work.min_overlap);
        count("constant_unmapped_matched", matched);
        count("constant_unmapped_extended", extended);
        let raw = model.consensus(work.index);
        let observed = if raw.starts_with(&call.observed_receptor_sequence) {
            raw
        } else {
            reverse_complement(&raw)
        };
        // Never alter the accepted VJ or its existing downstream sequence.
        if !observed.starts_with(&call.observed_receptor_sequence) {
            continue;
        }
        let tail = &observed[call.observed_rearrangement.len()..];
        for id in constants {
            let Some(segment) = work.index.segment(id) else {
                continue;
            };
            let aln = local_alignment(tail, &segment.sequence);
            if aln.score <= 0 || aln.query_end - aln.query_start < work.min_overlap {
                continue;
            }
            let evidence = ConstantRegionEvidence {
                segment: id,
                supporting_features: model.segment_support(id),
                sequence: segment.sequence.clone(),
            };
            match &best {
                None => {
                    best = Some((
                        evidence,
                        observed.clone(),
                        model.support_features,
                        model.supporting_umis.len(),
                    ))
                }
                Some((previous, _, _, _)) if previous.segment != id => ambiguous = true,
                Some((previous, _, _, _))
                    if evidence.supporting_features > previous.supporting_features =>
                {
                    best = Some((
                        evidence,
                        observed.clone(),
                        model.support_features,
                        model.supporting_umis.len(),
                    ))
                }
                _ => {}
            }
        }
    }
    if !ambiguous {
        if let Some((constant, observed, features, umis)) = best {
            call.constant = Some(constant);
            call.observed_receptor_sequence = observed;
            call.supporting_features = features;
            call.supporting_umis = umis.try_into().unwrap_or(u32::MAX);
            count("constant_completion_recovered", 1);
        }
    } else {
        count("constant_completion_ambiguous", 1);
    }
    count(
        "constant_completion_ns",
        started.elapsed().as_nanos().min(usize::MAX as u128) as usize,
    );
}

/// Diagnostic only: replay the same caller on one failed cell, without changing calls.
pub(crate) fn dump_failed_cell(id: u64, cell: &CellEvidence, index: &VdjIndex, chain: Chain) {
    let summaries = cell.summaries_for_chain(chain);
    let umis: std::collections::BTreeSet<_> = summaries
        .iter()
        .flat_map(|s| s.supporting_umis.iter())
        .collect();
    eprintln!("VDJ_DEBUG_BEGIN cell_id={id} chain={} VJ_records={} chain_records={} unique_umis={} summaries={}",
        chain.as_str(), cell.reconstruction_records(chain), cell.chain_records(chain), umis.len(), summaries.len());
    let mut imgt_sequences = index.imgt().and_then(|i| match i.open_sequences() {
        Ok(r) => Some(r),
        Err(e) => {
            eprintln!("IMGT open error: {e:#}");
            None
        }
    });
    let mut ordered: Vec<_> = summaries.iter().enumerate().collect();
    ordered.sort_by_key(|(i, s)| (std::cmp::Reverse(s.support_features), *i));
    for (i, summary) in ordered {
        let raw = summary.consensus(index);
        let rc = reverse_complement(&raw);
        let result = identify_summary_result(summary, index, chain);
        eprintln!(
            "SUMMARY {i} features={} umis={} length={} result={}",
            summary.support_features,
            summary.supporting_umis.len(),
            raw.len(),
            match &result {
                Ok(_) => "accepted",
                Err(reason) => *reason,
            }
        );
        eprintln!(">summary_{i}\n{}", String::from_utf8_lossy(&raw));
        for (sid, n) in &summary.segment_support {
            if let Some(seg) = index.segment(*sid) {
                eprintln!(
                    "SUPPORT {} {:?} {:?} {}:{}-{} {:?} features={n}",
                    seg.name, seg.kind, sid, seg.chromosome, seg.start, seg.end, seg.strand
                );
            }
        }
        eprintln!("ANCHORS {:?}", summary.germline_anchors);
        for (orientation, query) in [("forward", raw.as_slice()), ("reverse", rc.as_slice())] {
            match best_vj(query, index, chain, summary) {
                Ok((v, va, j, ja, score)) => {
                    eprintln!(
                        "ORIENTATION {orientation} score={score} V_end_minus_J_start={}",
                        va.query_end as i64 - ja.query_start as i64
                    );
                    for (label, sid, aln) in [("V", v, va), ("J", j, ja)] {
                        if let Some(seg) = index.segment(sid) {
                            let support = summary.segment_support(sid);
                            let bonus = support.min((i32::MAX / 4) as u32) as i32 * 4;
                            eprintln!("ALIGN {label} {} {:?} {:?} raw_score={} support={} bonus={} ranked_score={}",
                                seg.name, sid, aln, aln.score, support, bonus, aln.score.saturating_add(bonus));
                            eprintln!(
                                ">reference_{label}\n{}",
                                String::from_utf8_lossy(&seg.sequence)
                            );
                            eprintln!(
                                ">query_{label}\n{}",
                                String::from_utf8_lossy(&query[aln.query_start..aln.query_end])
                            );
                        }
                    }
                }
                Err(kind) => eprintln!("ORIENTATION {orientation} missing {kind:?}"),
            }
        }
        let f = best_vj(&raw, index, chain, summary);
        let r = best_vj(&rc, index, chain, summary);
        match (f, r) {
            (Ok(f), Ok(r)) => {
                let (orientation, chosen) = if f.4 >= r.4 {
                    ("forward", f)
                } else {
                    ("reverse", r)
                };
                eprintln!("DIRECT_CHOICE orientation={orientation} score={} V_end={} J_start={} geometry_valid={}",
                    chosen.4, chosen.1.query_end, chosen.3.query_start, chosen.1.query_end <= chosen.3.query_start);
            }
            (f, r) => eprintln!(
                "DIRECT_CHOICE rejected: forward_ok={} reverse_ok={}",
                f.is_ok(),
                r.is_ok()
            ),
        }
        if let Some(imgt) = index.imgt() {
            let hits = imgt.candidates(&raw);
            eprintln!(
                "IMGT candidates={} (top 10 per V/D/J/other region class within {})",
                hits.len(),
                chain.as_str()
            );
            for kind in ["V-REGION", "D-REGION", "J-REGION", "other"] {
                for hit in hits
                    .iter()
                    .filter(|h| {
                        imgt.region(h.reference_id).is_some_and(|r| {
                            r.locus() == chain.as_str()
                                && (r.region == kind
                                    || (kind == "other"
                                        && !["V-REGION", "D-REGION", "J-REGION"]
                                            .contains(&r.region.as_str())))
                        })
                    })
                    .take(10)
                {
                    if let Some(r) = imgt.region(hit.reference_id) {
                        eprintln!(
                            "IMGT {} {} {} seeds={} accession={}",
                            r.allele, r.region, r.functionality, hit.seed_hits, r.accession
                        );
                        if let Some(reader) = imgt_sequences.as_mut() {
                            match reader.fragment(r.id, 0, r.length) {
                                Ok(seq) => {
                                    eprintln!(
                                        "IMGT_ALIGN forward={:?} reverse={:?}",
                                        local_alignment(&raw, &seq),
                                        local_alignment(&rc, &seq)
                                    );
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

#[cfg(test)]
fn identify_summary(
    assembled: &ReceptorSequenceEvidence,
    index: &VdjIndex,
    chain: Chain,
) -> Option<Recombination> {
    identify_summary_result(assembled, index, chain).ok()
}

fn identify_summary_result(
    assembled: &ReceptorSequenceEvidence,
    index: &VdjIndex,
    chain: Chain,
) -> std::result::Result<Recombination, &'static str> {
    identify_summary_result_mode(assembled, index, chain, false)
}

fn identify_summary_result_mode(
    assembled: &ReceptorSequenceEvidence,
    index: &VdjIndex,
    chain: Chain,
    rescue: bool,
) -> std::result::Result<Recombination, &'static str> {
    let raw = assembled.consensus(index);
    if raw.is_empty() {
        return Err("reject_empty_consensus");
    }

    // Evaluate both transcript orientations as complete hypotheses.  The
    // summary itself is normally already transcript-oriented from mapper
    // geometry, but retaining this check makes the caller robust to ambiguous
    // or synthetic evidence.
    let rc = reverse_complement(&raw);
    let caller = if rescue { best_vj_rescue } else { best_vj };
    let f = caller(&raw, index, chain, assembled);
    let r = caller(&rc, index, chain, assembled);
    let (observed, v_id, v_aln, j_id, j_aln) = match (f, r) {
        (Ok(f), Ok(r)) => {
            if f.4 >= r.4 {
                (raw, f.0, f.1, f.2, f.3)
            } else {
                (rc, r.0, r.1, r.2, r.3)
            }
        }
        (Ok(f), Err(_)) if rescue => (raw, f.0, f.1, f.2, f.3),
        (Err(_), Ok(r)) if rescue => (rc, r.0, r.1, r.2, r.3),
        (Err(e), _) => {
            return Err(if e == SegmentKind::V {
                "reject_forward_v"
            } else {
                "reject_forward_j"
            })
        }
        (_, Err(e)) => {
            return Err(if e == SegmentKind::V {
                "reject_reverse_v"
            } else {
                "reject_reverse_j"
            })
        }
    };
    // Overlapping germline annotations are not conflicting observed sequences.
    // For an overlap, require independent mapper nominations and ordered,
    // non-contained V/J spans; do not force a breakpoint by realigning J.
    if v_aln.query_end > j_aln.query_start
        && (!ordered_vj(v_aln, j_aln)
            || assembled.segment_support(v_id) == 0
            || assembled.segment_support(j_id) == 0)
    {
        return Err("reject_unsupported_vj_connection");
    }

    let (d_id, d_aln) = if chain.has_d() {
        best_d_bounded(
            &observed,
            index,
            chain,
            v_aln.query_end,
            j_aln.query_start,
            assembled,
        )
    } else {
        (None, None)
    };
    // A productive observed junction does not require an identifiable D.
    // Keep the locus and leave D unresolved rather than rejecting the call.

    let v = &index
        .segment(v_id)
        .ok_or("reject_missing_reference")?
        .sequence;
    let j = &index
        .segment(j_id)
        .ok_or("reject_missing_reference")?
        .sequence;
    let d = d_id
        .and_then(|id| index.segment(id))
        .map(|s| s.sequence.as_slice());
    let measured = measure_junction(&observed, v, v_aln, d, d_aln, j, j_aln)
        .ok_or("reject_junction_geometry")?;
    let constant = best_constant(&observed, index, chain, j_aln.query_end, assembled);
    let rearr_end = j_aln.query_end.min(observed.len());
    let observed_rearrangement = observed[..rearr_end].to_vec();
    let observed_receptor_sequence = observed.clone();
    let productivity = assess_productivity(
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
        supporting_features: assembled.support_features,
        supporting_umis: assembled
            .supporting_umis
            .len()
            .try_into()
            .unwrap_or(u32::MAX),
        receptor_linkage: ReceptorLinkageSupport::default(),
        stable_id: RecombinationId::placeholder(chain),
    };
    recomb.stable_id =
        RecombinationId::from_recombination(&recomb, index).map_err(|_| "reject_identifier")?;
    Ok(recomb)
}

pub(crate) fn refresh_recombination_from_observed(
    recomb: &mut Recombination,
    index: &VdjIndex,
) -> bool {
    let observed = recomb.observed_rearrangement.clone();
    let Some(v_seg) = index.segment(recomb.v) else {
        return false;
    };
    let Some(j_seg) = index.segment(recomb.j) else {
        return false;
    };
    let v_aln = local_alignment(&observed, &v_seg.sequence);
    let j_aln = local_alignment(&observed, &j_seg.sequence);
    if v_aln.score <= 0 || j_aln.score <= 0 || !ordered_vj(v_aln, j_aln) {
        return false;
    }
    let (d_seq, d_aln) = if let Some(d_id) = recomb.d {
        if v_aln.query_end > j_aln.query_start {
            return false;
        }
        let Some(d_seg) = index.segment(d_id) else {
            return false;
        };
        let aln = local_alignment(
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
    let Some(measured) = measure_junction(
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
    let productivity = assess_productivity(
        &observed,
        v_aln,
        j_aln,
        v_seg.coding_start(),
        &j_seg.sequence,
    );
    recomb.junction = measured.junction;
    recomb.naive_recombination = measured.naive;
    recomb.productive = productivity.productive;
    recomb.in_frame = productivity.in_frame;
    recomb.stop_codon = productivity.stop_codon;
    recomb.productivity_status = productivity.status;
    recomb.airr_junction = productivity.junction;
    recomb.airr_junction_aa = productivity.junction_aa;
    recomb.cdr3 = productivity.cdr3;
    recomb.cdr3_aa = productivity.cdr3_aa;
    if let Ok(id) = RecombinationId::from_recombination(recomb, index) {
        recomb.stable_id = id;
    }
    true
}

#[allow(dead_code)]
const ANCHOR_GAP_RUN: usize = 6;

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
    let (v_id, v_aln) = best_anchored_segment(observed, index, chain, SegmentKind::V, summary)?;
    let (j_id, j_aln) = best_anchored_segment(observed, index, chain, SegmentKind::J, summary)?;
    Some((v_id, v_aln, j_id, j_aln, v_aln.score + j_aln.score))
}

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
            let alignment = direct_anchor_alignment(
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
                    if reference_base_matches(r, q) {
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

fn best_vj(
    observed: &[u8],
    index: &VdjIndex,
    chain: Chain,
    summary: &ReceptorSequenceEvidence,
) -> std::result::Result<(SegmentId, LocalAlignment, SegmentId, LocalAlignment, i32), SegmentKind> {
    let (v, va) = best_segment(observed, index, chain, SegmentKind::V, None, summary)
        .ok_or(SegmentKind::V)?;
    let (j, ja) = best_segment(observed, index, chain, SegmentKind::J, None, summary)
        .ok_or(SegmentKind::J)?;
    Ok((v, va, j, ja, va.score + ja.score))
}

// Rescue searches J downstream of V, bounded by supported C when present.
fn best_vj_rescue(
    observed: &[u8],
    index: &VdjIndex,
    chain: Chain,
    summary: &ReceptorSequenceEvidence,
) -> std::result::Result<(SegmentId, LocalAlignment, SegmentId, LocalAlignment, i32), SegmentKind> {
    let has = |kind| {
        summary.segment_ids().any(|id| {
            index
                .segment(id)
                .is_some_and(|s| s.chain == chain && s.kind == kind)
        })
    };
    let (v, va, j, ja) = if has(SegmentKind::V) && !has(SegmentKind::J) {
        let (v, va) = best_segment(observed, index, chain, SegmentKind::V, None, summary)
            .ok_or(SegmentKind::V)?;
        let (j, ja) = discover_segment(
            observed,
            index,
            chain,
            SegmentKind::J,
            va.query_end,
            observed.len(),
        )
        .ok_or(SegmentKind::J)?;
        (v, va, j, ja)
    } else if has(SegmentKind::J) && !has(SegmentKind::V) {
        let (j, ja) = best_segment(observed, index, chain, SegmentKind::J, None, summary)
            .ok_or(SegmentKind::J)?;
        let (v, va) = discover_segment(observed, index, chain, SegmentKind::V, 0, ja.query_start)
            .ok_or(SegmentKind::V)?;
        (v, va, j, ja)
    } else {
        return best_vj(observed, index, chain, summary);
    };
    let score = va.score + ja.score;
    Ok((v, va, j, ja, score))
}

// A newly inferred identity needs substantial independent sequence support.
fn discover_segment(
    observed: &[u8],
    index: &VdjIndex,
    chain: Chain,
    kind: SegmentKind,
    start: usize,
    end: usize,
) -> Option<(SegmentId, LocalAlignment)> {
    let query = observed.get(start..end)?;
    if query.len() < 24 {
        return None;
    }
    index
        .segments_for(chain, kind)
        .filter_map(|s| {
            let mut aln = local_alignment(query, &s.sequence);
            let span = aln.query_end - aln.query_start;
            if span < 24
                || aln.reference_end - aln.reference_start < 24
                || aln.score < span as i32 * 16 / 10
            {
                return None;
            }
            aln.query_start += start;
            aln.query_end += start;
            Some((s.id, aln))
        })
        .max_by_key(|(id, aln)| (aln.score, std::cmp::Reverse(*id)))
}

fn best_segment(
    observed: &[u8],
    index: &VdjIndex,
    chain: Chain,
    kind: SegmentKind,
    window: Option<(usize, usize)>,
    summary: &ReceptorSequenceEvidence,
) -> Option<(SegmentId, LocalAlignment)> {
    let (a, b) = window.unwrap_or((0, observed.len()));
    if a >= b || b > observed.len() {
        return None;
    }
    let q = &observed[a..b];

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
        let mut x = local_alignment(q, &s.sequence);
        x.query_start += a;
        x.query_end += a;
        let support_bonus = summary.segment_support(id).min((i32::MAX / 4) as u32) as i32 * 4;
        let score = x.score.saturating_add(support_bonus);
        Some((id, x, score))
    };

    if !nominated.is_empty() {
        nominated
            .into_iter()
            .filter_map(score_one)
            .max_by_key(|(id, _, score)| (*score, std::cmp::Reverse(*id)))
            .map(|(id, aln, _)| (id, aln))
            .filter(|(_, a)| a.score > 0)
    } else {
        None
    }
}

fn best_d_bounded(
    observed: &[u8],
    index: &VdjIndex,
    chain: Chain,
    a: usize,
    b: usize,
    summary: &ReceptorSequenceEvidence,
) -> (Option<SegmentId>, Option<LocalAlignment>) {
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
        let mut x = local_alignment(&observed[a..b], &s.sequence);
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
    summary: &ReceptorSequenceEvidence,
) -> Option<ConstantRegionEvidence> {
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
        let aln = local_alignment(&observed[j_end.min(observed.len())..], &s.sequence);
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

struct Measured {
    junction: JunctionStructure,
    naive: Vec<u8>,
}
fn ordered_vj(v: LocalAlignment, j: LocalAlignment) -> bool {
    v.query_start < j.query_start && v.query_end < j.query_end
}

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
            let ls = split_junction(
                &observed[va.query_end..da.query_start],
                &v[..va.reference_end],
                &dref[da.reference_start..da.reference_end],
            );
            let rs = split_junction(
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
            let s = split_junction(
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
const MAX_P: usize = 12;
struct Split {
    left_p: Vec<u8>,
    n: Vec<u8>,
    right_p: Vec<u8>,
    ambiguous: bool,
}
fn split_junction(junction: &[u8], left: &[u8], right: &[u8]) -> Split {
    let lm = MAX_P.min(left.len()).min(junction.len());
    let rm = MAX_P.min(right.len()).min(junction.len());
    let mut c = Vec::new();
    for lp in 0..=lm {
        let el = reverse_complement(&left[left.len() - lp..]);
        if junction.get(..lp) != Some(el.as_slice()) {
            continue;
        }
        for rp in 0..=rm.min(junction.len() - lp) {
            let er = reverse_complement(&right[..rp]);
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
    if let Some(cds_start) = v_coding_start {
        // Project the V reference coding origin through the local alignment.
        // Only the residue modulo three matters, so this remains valid when
        // the CDS start lies outside the aligned V fragment.
        let delta = v_aln.reference_start as isize - cds_start as isize;
        let frame = (v_aln.query_start as isize - delta).rem_euclid(3) as usize;
        return assess_productivity_in_frame(observed, v_aln, j_aln, frame, j_reference);
    }

    // Annotation fallback: the AIRR V and J anchors themselves define the
    // receptor reading frame.  Evaluate all three frames and accept a frame
    // only when both conserved anchors can be found in that same frame.  This
    // is sequence-derived inference, not an arbitrary choice of the frame
    // with the nicest translation.
    let mut candidates = (0..3)
        .map(|frame| assess_productivity_in_frame(observed, v_aln, j_aln, frame, j_reference))
        .filter(|p| {
            matches!(
                p.status,
                ProductivityStatus::Productive | ProductivityStatus::StopCodon
            )
        });

    let Some(first) = candidates.next() else {
        return empty_productivity(ProductivityStatus::MissingVCodingStart);
    };

    // A genuine conserved V/J anchor pair should identify one frame.  If an
    // unusual sequence produces anchor pairs in multiple frames, retain the
    // conservative unknown classification rather than manufacturing a call.
    if candidates.next().is_some() {
        return empty_productivity(ProductivityStatus::MissingVCodingStart);
    }

    first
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
        return empty_productivity(ProductivityStatus::TooShort);
    }

    let v_start = v_aln
        .query_start
        .max(v_aln.query_end.saturating_sub(V_ANCHOR_WINDOW));
    let v_end = v_aln.query_end.min(rearr_end);
    let j_start = j_aln.query_start.min(rearr_end);
    let j_end = j_aln
        .query_end
        .min(if v_aln.query_end > j_aln.query_start {
            rearr_end
        } else {
            j_start.saturating_add(J_ANCHOR_WINDOW)
        })
        .min(rearr_end);

    let mut v_c = None;
    let mut q = frame;
    while q + 3 <= v_end {
        if q >= v_start && codon(observed[q], observed[q + 1], observed[q + 2]) == b'C' {
            v_c = Some(q);
        }
        q += 3;
    }
    let Some(v_c) = v_c else {
        return empty_productivity(ProductivityStatus::MissingVAnchor);
    };

    let mut j_anchor = None;
    let mut q = frame;
    while q + 12 <= j_end {
        if q >= j_start {
            let a0 = codon(observed[q], observed[q + 1], observed[q + 2]);
            let a1 = codon(observed[q + 3], observed[q + 4], observed[q + 5]);
            let a3 = codon(observed[q + 9], observed[q + 10], observed[q + 11]);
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
        if let Some(reference_anchor) = j_reference_anchor(j_reference) {
            let reference_anchor_end = reference_anchor.saturating_add(12);
            if j_aln.reference_start > reference_anchor
                || j_aln.reference_end < reference_anchor_end
            {
                return empty_productivity(ProductivityStatus::InsufficientJSequence);
            }
        }
        return empty_productivity(ProductivityStatus::MissingJAnchor);
    };
    if v_c >= j_anchor {
        return empty_productivity(ProductivityStatus::InvalidAnchorOrder);
    }

    let stop_codon = (v_c..rearr_end.saturating_sub(2))
        .step_by(3)
        .any(|q| codon(observed[q], observed[q + 1], observed[q + 2]) == b'*');

    let junction_end = (j_anchor + 3).min(observed.len());
    let junction = observed[v_c..junction_end].to_vec();
    let junction_aa = translate(&junction);
    let cdr3 = if junction.len() >= 6 {
        junction[3..junction.len() - 3].to_vec()
    } else {
        Vec::new()
    };
    let cdr3_aa = translate(&cdr3);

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
        let a0 = codon(reference[q], reference[q + 1], reference[q + 2]);
        let a1 = codon(reference[q + 3], reference[q + 4], reference[q + 5]);
        let a3 = codon(reference[q + 9], reference[q + 10], reference[q + 11]);
        matches!(a0, b'F' | b'W') && a1 == b'G' && a3 == b'G'
    })
}

fn translate(seq: &[u8]) -> Vec<u8> {
    seq.chunks_exact(3)
        .map(|x| codon(x[0], x[1], x[2]))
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

pub fn validate_recombination(r: &Recombination, index: &VdjIndex) -> Result<()> {
    let v = index
        .segment(r.v)
        .ok_or_else(|| anyhow::anyhow!("missing V segment"))?;
    let j = index
        .segment(r.j)
        .ok_or_else(|| anyhow::anyhow!("missing J segment"))?;
    if v.chain != r.chain
        || v.kind != SegmentKind::V
        || j.chain != r.chain
        || j.kind != SegmentKind::J
    {
        bail!("recombination segment/chain mismatch")
    }
    Ok(())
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
            ])
            .unwrap();
            let mut evidence = ReceptorSequenceEvidence::default();
            for (i, base) in b"ACGT".iter().enumerate() {
                evidence.base_counts[i] = observed.iter().map(|x| u32::from(x == base)).collect();
                evidence.base_max_qual[i] = vec![40; observed.len()];
            }
            assert_eq!(
                identify_summary_result(&ReceptorSequenceEvidence::default(), &index, chain)
                    .unwrap_err(),
                "reject_empty_consensus"
            );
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
            assert!(crate::airr::structural_id(&r.stable_id, &chain.to_string()).is_ok());
        }
    }

    #[test]
    fn productivity_uses_conserved_anchors_not_sequence_start() {
        // Coding frame starts at nucleotide 1: a one-base 5' UTR prefix must not
        // make an otherwise productive V-J sequence appear out of frame.
        let observed = b"AAAATGTGCCAAATGGGGTAAAGGTGCC";
        let p = assess_productivity(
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
        let p = assess_productivity(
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
        let p = assess_productivity(observed, aln(1, 10), aln(11, 23), Some(0), b"TGGGGTAAAGGT");
        assert!(!p.productive);
        assert!(!p.in_frame);
        assert!(!p.stop_codon);
    }

    #[test]
    fn productivity_without_v_cds_infers_unique_anchor_frame() {
        let observed = b"AAAATGTGCCAAATGGGGTAAAGGTGCC";
        let p = assess_productivity(observed, aln(1, 10), aln(13, 28), None, b"TGGGGTAAAGGTGCC");
        assert!(p.productive);
        assert!(p.in_frame);
        assert!(!p.stop_codon);
        assert_eq!(p.status, ProductivityStatus::Productive);
        assert!(!p.junction_aa.is_empty());
    }

    #[test]
    fn productivity_without_v_cds_stays_unknown_without_anchor_pair() {
        let observed = b"AAAAAAAAAAAAAAAAAAAAAAAAAAAA";
        let p = assess_productivity(observed, aln(1, 10), aln(13, 28), None, b"TGGGGTAAAGGTGCC");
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
        let p = assess_productivity(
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
        assert!(!p.productive);
        assert_eq!(p.status, ProductivityStatus::InsufficientJSequence);
        assert!(p.status.is_unknown());
    }

    #[test]
    fn productivity_keeps_missing_j_anchor_when_anchor_region_is_covered() {
        // If the alignment covers the germline anchor coordinates but the
        // observed sequence does not contain the motif in the receptor frame,
        // MissingJAnchor remains a real unproductive classification.
        let observed = b"AAAATGTGCCAAACCCCCCCCCCCCGCC";
        let p = assess_productivity(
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
    fn local_alignment_reports_geometry() {
        let h = local_alignment(b"TTTAACCGGTTGGG", b"AACCGGTT");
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
