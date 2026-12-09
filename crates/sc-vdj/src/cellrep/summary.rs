use super::{BamFeatureEvidence, SequencePart};
use crate::index::{Chain, SegmentId, VdjIndex};
use int_to_dna::IntToDna;
use onehot_dna::OneHotSequence;
use run_stats::RunStats;
use std::collections::BTreeSet;

/// Compact germline-aware sequence summary for one connected receptor fragment.
///
/// Raw BAM sequence parts are consumed into these summaries immediately.  We
/// retain A/C/G/T counts and maximum qualities per position, plus compact
/// germline segment support/placement metadata.  No read-level sequence history
/// is kept after a successful merge.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ReceptorSequenceEvidence {
    pub base_counts: [Vec<u32>; 4],
    pub base_max_qual: [Vec<u8>; 4],
    /// (segment id, number of contributing BAM features nominating it).
    pub segment_support: Vec<(SegmentId, u32)>,
    /// Placement of germline segment coordinate 0 in summary coordinates.
    /// Missing placements are simply omitted; the segment can still be used as
    /// a merge/indexing identity and for downstream support scoring.
    pub germline_anchors: Vec<GermlineAnchor>,
    pub support_features: u32,
    /// Unique corrected molecule barcodes contributing to this assembled receptor.
    pub supporting_umis: BTreeSet<Vec<u8>>,
    /// Packed current best sequence. Kept in lock-step with the A/C/G/T
    /// evidence so hot-path matching and the later rediscovery pass do not
    /// have to rebuild a sequence representation from the count vectors.
    /// `None` means the current consensus contains an unobserved/ambiguous N.
    packed_consensus: Option<IntToDna>,
    overlap_seeds: Vec<(usize, u16)>,
    pub(crate) fallback_only: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GermlineAnchor {
    pub segment_id: SegmentId,
    pub summary_start: isize,
}

/// A shared segment has one coordinate-zero placement. Conflicting offsets
/// are not alternative hypotheses inside an already assembled collector.
fn anchors_agree(a: &[GermlineAnchor], b: &[GermlineAnchor], offset: isize) -> bool {
    a.iter().all(|x| {
        b.iter()
            .all(|y| x.segment_id != y.segment_id || x.summary_start == y.summary_start + offset)
    })
}

fn unique_offset(offsets: impl Iterator<Item = isize>) -> Option<isize> {
    let mut result = None;
    for offset in offsets {
        if result.is_some_and(|old| old != offset) {
            return None;
        }
        result = Some(offset);
    }
    result
}

fn verified_overlap(a: &IntToDna, b: &IntToDna, offset: isize, min_overlap: usize) -> bool {
    let required = min_overlap.max(24);
    let n =
        a.size
            .saturating_sub(offset.max(0) as usize)
            .min(
                b.size
                    .saturating_sub(if offset < 0 { offset.unsigned_abs() } else { 0 }),
            );
    n >= required
        && a.overlap_mismatches(b, offset, n / 10).is_some()
        && a.informative_overlap(b, offset, required)
}

const MODEL_MIN_EXTENSION: isize = 4;

#[derive(Debug, Clone, PartialEq)]
struct PendingPackedRead {
    packed: IntToDna,
    qualities: Vec<u8>,
    segment_ids: Vec<SegmentId>,
    germline_anchors: Vec<GermlineAnchor>,
    umi: Option<Vec<u8>>,
}

impl PendingPackedRead {
    pub(crate) fn from_part(
        part: &SequencePart,
        segment_ids: &[SegmentId],
        reverse: bool,
        index: &VdjIndex,
        min_overlap: usize,
        umi: Option<&[u8]>,
    ) -> Option<Self> {
        let bases = if reverse {
            crate::index::reverse_complement(&part.bases)
        } else {
            part.bases.clone()
        };
        if bases.iter().any(|&b| base_index(b).is_none()) {
            return None;
        }
        let packed = IntToDna::try_new(&bases).ok()?;
        let mut qualities = part.qualities.clone();
        if reverse {
            qualities.reverse();
        }
        let mut germline_anchors = Vec::with_capacity(segment_ids.len());
        for &id in segment_ids {
            if let Some(segment) = index.segment(id) {
                let anchor_overlap = min_overlap.min(8).max(4);
                if let Some(read_start) =
                    fast_anchor_offset(&segment.sequence, &bases, anchor_overlap)
                {
                    germline_anchors.push(GermlineAnchor {
                        segment_id: id,
                        summary_start: -read_start,
                    });
                }
            }
        }
        Some(Self {
            packed,
            qualities,
            segment_ids: segment_ids.to_vec(),
            germline_anchors,
            umi: umi.map(Vec::from),
        })
    }

    #[inline]
    fn mapping_sequence(&self) -> OneHotSequence {
        OneHotSequence::from_2bit_bytes(&self.packed.u8_encoded, self.packed.size)
    }

    fn into_summary(self, index: &VdjIndex) -> ReceptorSequenceEvidence {
        let n = self.packed.size;
        let mut out = ReceptorSequenceEvidence {
            base_counts: std::array::from_fn(|_| vec![0; n]),
            base_max_qual: std::array::from_fn(|_| vec![0; n]),
            segment_support: Vec::with_capacity(self.segment_ids.len()),
            germline_anchors: self.germline_anchors,
            support_features: 1,
            supporting_umis: self.umi.into_iter().collect(),
            packed_consensus: Some(self.packed.clone()),
            overlap_seeds: self.packed.overlap_seeds(),
            fallback_only: false,
        };
        for pos in 0..n {
            let byte = self.packed.u8_encoded[pos >> 2];
            let base = ((byte >> ((pos & 3) * 2)) & 0b11) as usize;
            out.base_counts[base][pos] = 1;
            out.base_max_qual[base][pos] = self.qualities.get(pos).copied().unwrap_or(0);
        }
        for id in self.segment_ids {
            add_segment_support(&mut out.segment_support, id, 1);
        }
        out.refresh_packed_consensus(index);
        out
    }
}

impl ReceptorSequenceEvidence {
    pub fn len(&self) -> usize {
        self.base_counts.iter().map(Vec::len).max().unwrap_or(0)
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn packed_consensus(&self) -> Option<&IntToDna> {
        self.packed_consensus.as_ref()
    }

    pub fn segment_ids(&self) -> impl Iterator<Item = SegmentId> + '_ {
        self.segment_support.iter().map(|(id, _)| *id)
    }

    pub fn segment_support(&self, id: SegmentId) -> u32 {
        self.segment_support
            .iter()
            .find_map(|(x, n)| (*x == id).then_some(*n))
            .unwrap_or(0)
    }

    /// True when this BAM record identifies the same V/J combination as this
    /// receptor component.  Saturation is tested separately so all matching
    /// components can be considered together.
    pub fn matches_vj_segments(&self, index: &VdjIndex, segment_ids: &[SegmentId]) -> bool {
        let record_has_matching_v = segment_ids.iter().any(|id| {
            index.segment(*id).is_some_and(|segment| {
                segment.kind == crate::index::SegmentKind::V && self.segment_support(*id) > 0
            })
        });
        let record_has_matching_j = segment_ids.iter().any(|id| {
            index.segment(*id).is_some_and(|segment| {
                segment.kind == crate::index::SegmentKind::J && self.segment_support(*id) > 0
            })
        });
        record_has_matching_v && record_has_matching_j
    }

    /// Packed mapping view of all observed nucleotide states.
    ///
    /// Unlike `consensus()`, this deliberately does not collapse competing
    /// observations. A position with A and G evidence becomes the IUPAC mask R
    /// (A|G), while a position with no observed base becomes a zero mask and is
    /// ignored by overlap scoring. The count/quality evidence remains the
    /// authoritative assembly state; this is only its cheap mapping view.
    pub fn mapping_sequence(&self) -> OneHotSequence {
        let n = self.len();
        let mut masks = Vec::with_capacity(n);
        for pos in 0..n {
            let mut mask = 0u8;
            for base in 0..4 {
                if self.base_counts[base].get(pos).copied().unwrap_or(0) != 0 {
                    mask |= 1u8 << base;
                }
            }
            masks.push(mask);
        }
        OneHotSequence::from_masks(&masks)
    }

    /// Resolve a consensus only on demand.  Counts win first, maximum base
    /// quality breaks count ties, and an observed tied base matching a germline
    /// anchor breaks a remaining tie.  Germline can never introduce a base that
    /// was not observed.
    pub fn consensus(&self, index: &VdjIndex) -> Vec<u8> {
        let n = self.len();
        let mut out = Vec::with_capacity(n);
        for pos in 0..n {
            let mut max_count = 0u32;
            for b in 0..4 {
                max_count = max_count.max(self.base_counts[b].get(pos).copied().unwrap_or(0));
            }
            if max_count == 0 {
                out.push(b'N');
                continue;
            }

            let mut max_q = 0u8;
            for b in 0..4 {
                let c = self.base_counts[b].get(pos).copied().unwrap_or(0);
                if c == max_count {
                    max_q = max_q.max(self.base_max_qual[b].get(pos).copied().unwrap_or(0));
                }
            }

            let mut tied = [false; 4];
            let mut tied_count = 0usize;
            for b in 0..4 {
                let c = self.base_counts[b].get(pos).copied().unwrap_or(0);
                let q = self.base_max_qual[b].get(pos).copied().unwrap_or(0);
                if c == max_count && q == max_q {
                    tied[b] = true;
                    tied_count += 1;
                }
            }

            let mut chosen = None;
            if tied_count > 1 {
                // Require agreeing germline votes.  A disagreeing/irrelevant
                // germline does not get to manufacture a nucleotide.
                let mut germline_vote = None::<usize>;
                let mut conflicting_vote = false;
                for anchor in &self.germline_anchors {
                    let Some(segment) = index.segment(anchor.segment_id) else {
                        continue;
                    };
                    let gp = pos as isize - anchor.summary_start;
                    if gp < 0 || gp as usize >= segment.sequence.len() {
                        continue;
                    }
                    let Some(b) = base_index(segment.sequence[gp as usize]) else {
                        continue;
                    };
                    if !tied[b] {
                        continue;
                    }
                    match germline_vote {
                        None => germline_vote = Some(b),
                        Some(prev) if prev == b => {}
                        Some(_) => conflicting_vote = true,
                    }
                }
                if !conflicting_vote {
                    chosen = germline_vote;
                }
            }

            let b = chosen.unwrap_or_else(|| {
                // Deterministic fallback: A,C,G,T order among still-tied
                // observed alternatives.
                (0..4).find(|b| tied[*b]).unwrap_or(0)
            });
            out.push(base_from_index(b));
        }
        out
    }

    pub(crate) fn from_part(
        part: &SequencePart,
        segment_ids: &[SegmentId],
        reverse: bool,
        index: &VdjIndex,
        min_overlap: usize,
        umi: Option<&[u8]>,
    ) -> Self {
        let bases = if reverse {
            crate::index::reverse_complement(&part.bases)
        } else {
            part.bases.clone()
        };
        let mut qualities = part.qualities.clone();
        if reverse {
            qualities.reverse();
        }

        let mut out = Self {
            base_counts: std::array::from_fn(|_| vec![0; bases.len()]),
            base_max_qual: std::array::from_fn(|_| vec![0; bases.len()]),
            segment_support: Vec::with_capacity(segment_ids.len()),
            germline_anchors: Vec::with_capacity(segment_ids.len()),
            support_features: 1,
            supporting_umis: BTreeSet::new(),
            packed_consensus: None,
            overlap_seeds: Vec::new(),
            fallback_only: false,
        };
        for (i, &base) in bases.iter().enumerate() {
            let Some(k) = base_index(base) else { continue };
            out.base_counts[k][i] = 1;
            out.base_max_qual[k][i] = qualities.get(i).copied().unwrap_or(0);
        }
        for &id in segment_ids {
            add_segment_support(&mut out.segment_support, id, 1);
            if let Some(segment) = index.segment(id) {
                // This is computed once when the read enters the summary model.
                // A short D may not have enough sequence for a reliable anchor;
                // in that case its identity is retained without a placement.
                let anchor_overlap = min_overlap.min(8).max(4);
                if let Some(read_start) =
                    fast_anchor_offset(&segment.sequence, &bases, anchor_overlap)
                {
                    out.germline_anchors.push(GermlineAnchor {
                        segment_id: id,
                        summary_start: -read_start,
                    });
                }
            }
        }
        if let Some(umi) = umi {
            out.supporting_umis.insert(umi.to_vec());
        }
        out.refresh_packed_consensus(index);
        out
    }

    #[inline]
    fn refresh_packed_consensus(&mut self, index: &VdjIndex) {
        let consensus = self.consensus(index);
        self.packed_consensus = if consensus.contains(&b'N') {
            None
        } else {
            IntToDna::try_new(&consensus).ok()
        };
        self.overlap_seeds = self
            .packed_consensus
            .as_ref()
            .map(IntToDna::overlap_seeds)
            .unwrap_or_default();
    }

    fn shares_segment(&self, other: &Self) -> bool {
        self.segment_ids().any(|id| other.segment_support(id) > 0)
    }

    fn has_hard_segment_conflict(&self, other: &Self, index: &VdjIndex) -> bool {
        for kind in [
            crate::index::SegmentKind::V,
            crate::index::SegmentKind::D,
            crate::index::SegmentKind::J,
            crate::index::SegmentKind::C,
        ] {
            let a: Vec<_> = self
                .segment_ids()
                .filter(|id| index.segment(*id).is_some_and(|s| s.kind == kind))
                .collect();
            let b: Vec<_> = other
                .segment_ids()
                .filter(|id| index.segment(*id).is_some_and(|s| s.kind == kind))
                .collect();
            if !a.is_empty() && !b.is_empty() && !a.iter().any(|x| b.contains(x)) {
                return true;
            }
        }
        false
    }

    pub(crate) fn merge_constant_donor(
        &mut self,
        donor: &Self,
        index: &VdjIndex,
        min_overlap: usize,
        stats: &mut RunStats,
        allow_nw: bool,
    ) -> bool {
        self.try_consume(donor, index, min_overlap, stats, allow_nw)
    }

    fn try_consume(
        &mut self,
        other: &Self,
        index: &VdjIndex,
        min_overlap: usize,
        stats: &mut RunStats,
        allow_nw: bool,
    ) -> bool {
        stats.report("vdj.model_route.try_consume_calls");
        if self.has_hard_segment_conflict(other, index) {
            stats.report("vdj.model_route.hard_segment_conflicts");
            stats.report("vdj.model_route.try_consume_rejections");
            return false;
        }

        if let Some(offset) = self.verified_model_offset(other, min_overlap) {
            stats.report("vdj.model_route.packed_search_merges");
            self.merge_at(other, offset);
            self.refresh_packed_consensus(index);
            return true;
        }

        if allow_nw && self.shares_segment(other) {
            stats.report("vdj.model_route.final_nw_attempts");
            if let Some(aln) = needleman_wunsch_overlap(
                &self.consensus(index),
                &other.consensus(index),
                min_overlap,
            ) {
                if !self.aligned_anchors_agree(other, &aln.columns, index, min_overlap) {
                    stats.report("vdj.model_route.try_consume_rejections");
                    return false;
                }
                self.merge_aligned(other, &aln.columns);
                self.refresh_packed_consensus(index);
                stats.report("vdj.model_route.final_nw_merges");
                return true;
            }
        }
        stats.report("vdj.model_route.try_consume_rejections");
        false
    }

    fn verified_model_offset(&self, other: &Self, min_overlap: usize) -> Option<isize> {
        let a = self.packed_consensus()?;
        let b = other.packed_consensus()?;
        let mut shared = self.germline_anchors.iter().flat_map(|x| {
            other
                .germline_anchors
                .iter()
                .filter(move |y| x.segment_id == y.segment_id)
                .map(move |y| x.summary_start - y.summary_start)
        });
        if let Some(off) = shared.next() {
            return (shared.all(|x| x == off) && verified_overlap(a, b, off, min_overlap))
                .then_some(off);
        }
        if !self.shares_segment(other) {
            return None;
        }
        unique_offset(
            a.overlap_offsets_with_seeds(
                b,
                min_overlap.max(24),
                &self.overlap_seeds,
                &other.overlap_seeds,
            )
            .into_iter()
            .filter(|&off| verified_overlap(a, b, off, min_overlap)),
        )
    }

    fn aligned_anchors_agree(
        &self,
        other: &Self,
        columns: &[(Option<usize>, Option<usize>)],
        index: &VdjIndex,
        min_overlap: usize,
    ) -> bool {
        let mut a_map = vec![0; self.len()];
        let mut b_map = vec![0; other.len()];
        let a = self.consensus(index);
        let b = other.consensus(index);
        let mut paired_a = Vec::new();
        let mut paired_b = Vec::new();
        for (dst, &(ai, bi)) in columns.iter().enumerate() {
            if let Some(i) = ai {
                a_map[i] = dst as isize;
            }
            if let Some(i) = bi {
                b_map[i] = dst as isize;
            }
            if let (Some(i), Some(j)) = (ai, bi) {
                paired_a.push(a[i]);
                paired_b.push(b[j]);
            }
        }
        let project = |anchors: &[GermlineAnchor], map: &[isize]| -> Option<Vec<GermlineAnchor>> {
            anchors
                .iter()
                .map(|anchor| {
                    let start = if anchor.summary_start < 0 {
                        anchor.summary_start + *map.first()?
                    } else {
                        *map.get(anchor.summary_start as usize)?
                    };
                    Some(GermlineAnchor {
                        segment_id: anchor.segment_id,
                        summary_start: start,
                    })
                })
                .collect()
        };
        let (Some(aa), Some(bb)) = (
            project(&self.germline_anchors, &a_map),
            project(&other.germline_anchors, &b_map),
        ) else {
            return false;
        };
        if !anchors_agree(&aa, &aa, 0) || !anchors_agree(&bb, &bb, 0) || !anchors_agree(&aa, &bb, 0)
        {
            return false;
        }
        if paired_a
            .iter()
            .chain(&paired_b)
            .any(|&x| base_index(x).is_none())
        {
            return false;
        }
        let (Ok(pa), Ok(pb)) = (IntToDna::try_new(&paired_a), IntToDna::try_new(&paired_b)) else {
            return false;
        };
        verified_overlap(&pa, &pb, 0, min_overlap)
    }

    fn merge_aligned(&mut self, other: &Self, columns: &[(Option<usize>, Option<usize>)]) {
        // Build a new coordinate system from the gapped alignment.  Columns
        // containing only `self` or only `other` become real collector
        // positions; terminal unaligned sequence is included by the overlap
        // aligner as one-sided columns.
        let n = columns.len();
        let mut counts: [Vec<u32>; 4] = std::array::from_fn(|_| vec![0; n]);
        let mut quals: [Vec<u8>; 4] = std::array::from_fn(|_| vec![0; n]);
        let mut self_to_new = vec![None; self.len()];
        let mut other_to_new = vec![None; other.len()];

        for (dst, &(ai, bi)) in columns.iter().enumerate() {
            if let Some(i) = ai {
                self_to_new[i] = Some(dst);
                for base in 0..4 {
                    counts[base][dst] = counts[base][dst]
                        .saturating_add(self.base_counts[base].get(i).copied().unwrap_or(0));
                    quals[base][dst] =
                        quals[base][dst].max(self.base_max_qual[base].get(i).copied().unwrap_or(0));
                }
            }
            if let Some(i) = bi {
                other_to_new[i] = Some(dst);
                for base in 0..4 {
                    counts[base][dst] = counts[base][dst]
                        .saturating_add(other.base_counts[base].get(i).copied().unwrap_or(0));
                    quals[base][dst] = quals[base][dst]
                        .max(other.base_max_qual[base].get(i).copied().unwrap_or(0));
                }
            }
        }

        self.base_counts = counts;
        self.base_max_qual = quals;

        for anchor in &mut self.germline_anchors {
            if anchor.summary_start >= 0 {
                let old = anchor.summary_start as usize;
                if let Some(Some(new)) = self_to_new.get(old) {
                    anchor.summary_start = *new as isize;
                }
            } else {
                // Preserve the coordinate relation for anchors starting before
                // the observed summary.  The alignment cannot insert columns
                // before self position zero without representing them as
                // one-sided terminal columns, so shift by self(0)'s new start.
                let shift = self_to_new.first().and_then(|x| *x).unwrap_or(0) as isize;
                anchor.summary_start += shift;
            }
        }
        for anchor in &other.germline_anchors {
            let mapped = if anchor.summary_start >= 0 {
                other_to_new
                    .get(anchor.summary_start as usize)
                    .and_then(|x| *x)
                    .map(|x| x as isize)
            } else {
                let shift = other_to_new.first().and_then(|x| *x).unwrap_or(0) as isize;
                Some(anchor.summary_start + shift)
            };
            if let Some(summary_start) = mapped {
                let shifted = GermlineAnchor {
                    segment_id: anchor.segment_id,
                    summary_start,
                };
                if !self.germline_anchors.contains(&shifted) {
                    self.germline_anchors.push(shifted);
                }
            }
        }
        for &(id, n) in &other.segment_support {
            add_segment_support(&mut self.segment_support, id, n);
        }
        self.support_features = self.support_features.saturating_add(other.support_features);
        merge_umis(&mut self.supporting_umis, &other.supporting_umis);
    }

    fn trace_split_dump(&self, label: &str, index: &VdjIndex) {
        let seq = self.consensus(index);
        let segments = self
            .segment_support
            .iter()
            .map(|(id, n)| {
                index
                    .segment(*id)
                    .map(|s| format!("{}:{n}", s.name))
                    .unwrap_or_else(|| format!("#{id:?}:{n}"))
            })
            .collect::<Vec<_>>()
            .join(",");
        eprintln!(
            "[sc-vdj split-trace] {label}: support={} umis={} len={} segments=[{}] consensus={}",
            self.support_features,
            self.supporting_umis.len(),
            self.len(),
            segments,
            String::from_utf8_lossy(&seq),
        );
        // The collector is already represented by the ambiguity-aware consensus
        // above.  Keep split tracing human-readable: the raw A/C/G/T position
        // vectors are useful internally, but obscure the actual sequence being
        // accepted or rejected.
        let anchors = self
            .germline_anchors
            .iter()
            .map(|a| {
                index
                    .segment(a.segment_id)
                    .map(|s| format!("{}@{}", s.name, a.summary_start))
                    .unwrap_or_else(|| format!("#{:?}@{}", a.segment_id, a.summary_start))
            })
            .collect::<Vec<_>>()
            .join(",");
        eprintln!("[sc-vdj split-trace]   anchors: [{anchors}]");
    }

    fn merge_packed_at(&mut self, other: &PendingPackedRead, offset: isize, index: &VdjIndex) {
        let prepend = (-offset).max(0) as usize;
        if prepend > 0 {
            for v in &mut self.base_counts {
                let mut x = vec![0; prepend];
                x.extend_from_slice(v);
                *v = x;
            }
            for v in &mut self.base_max_qual {
                let mut x = vec![0; prepend];
                x.extend_from_slice(v);
                *v = x;
            }
            for anchor in &mut self.germline_anchors {
                anchor.summary_start += prepend as isize;
            }
        }
        let start = if offset < 0 { 0 } else { offset as usize };
        let need = start + other.packed.size;
        for v in &mut self.base_counts {
            if v.len() < need {
                v.resize(need, 0);
            }
        }
        for v in &mut self.base_max_qual {
            if v.len() < need {
                v.resize(need, 0);
            }
        }
        for pos in 0..other.packed.size {
            let byte = other.packed.u8_encoded[pos >> 2];
            let base = ((byte >> ((pos & 3) * 2)) & 0b11) as usize;
            let dst = start + pos;
            self.base_counts[base][dst] = self.base_counts[base][dst].saturating_add(1);
            self.base_max_qual[base][dst] =
                self.base_max_qual[base][dst].max(other.qualities.get(pos).copied().unwrap_or(0));
        }
        for &id in &other.segment_ids {
            add_segment_support(&mut self.segment_support, id, 1);
        }
        for anchor in &other.germline_anchors {
            let shifted = GermlineAnchor {
                segment_id: anchor.segment_id,
                summary_start: anchor.summary_start + start as isize,
            };
            if !self.germline_anchors.contains(&shifted) {
                self.germline_anchors.push(shifted);
            }
        }
        self.support_features = self.support_features.saturating_add(1);
        if let Some(umi) = &other.umi {
            insert_umi(&mut self.supporting_umis, umi);
        }
        self.refresh_packed_consensus(index);
    }

    /// Return a verified ungapped placement, without germline discovery.
    pub(super) fn complete_supported(&self, index: &VdjIndex) -> bool {
        use crate::index::SegmentKind;
        [SegmentKind::V, SegmentKind::J, SegmentKind::C]
            .iter()
            .all(|&kind| {
                self.segment_ids().any(|id| {
                    self.segment_support(id) >= 1
                        && index.segment(id).is_some_and(|s| s.kind == kind)
                })
            })
    }

    pub(super) fn unmapped_offset(
        &self,
        read: &IntToDna,
        seeds: &[(usize, u16)],
        min_overlap: usize,
    ) -> Option<isize> {
        let model = self.packed_consensus()?;
        let required = min_overlap.max(24);
        unique_offset(
            model
                .overlap_offsets_with_seeds(read, required, &self.overlap_seeds, seeds)
                .into_iter()
                .filter(|&off| verified_overlap(model, read, off, required)),
        )
    }

    /// Contained reads contribute only previously unseen molecule IDs.
    /// Extensions contribute sequence evidence, but no invented segment mappings.
    pub(super) fn admit_unmapped(
        &mut self,
        packed: IntToDna,
        qualities: Vec<u8>,
        umi: Option<Vec<u8>>,
        offset: isize,
        index: &VdjIndex,
    ) -> bool {
        if offset >= 0 && (offset as usize).saturating_add(packed.size) <= self.len() {
            if let Some(umi) = umi {
                self.supporting_umis.insert(umi);
            }
            return false;
        }
        self.merge_packed_at(
            &PendingPackedRead {
                packed,
                qualities,
                umi,
                segment_ids: vec![],
                germline_anchors: vec![],
            },
            offset,
            index,
        );
        true
    }

    /// Rescue only an extending placement, using the existing packed compatibility rule.
    pub(crate) fn rescue_extend(
        &mut self,
        other: &Self,
        index: &VdjIndex,
        min_overlap: usize,
    ) -> Option<(isize, usize)> {
        if self.has_hard_segment_conflict(other, index) {
            return None;
        }
        let offset = self.verified_model_offset(other, min_overlap)?;
        let a = self.packed_consensus()?;
        let b = other.packed_consensus()?;
        if offset >= 0 && offset + b.size as isize <= a.size as isize {
            return None;
        }
        let (n, mismatches) = a.overlap_mismatches(b, offset, a.size.min(b.size) / 10)?;
        let matches = n - mismatches;
        self.merge_at(other, offset);
        self.refresh_packed_consensus(index);
        Some((offset, matches))
    }

    fn merge_at(&mut self, other: &Self, offset: isize) {
        let prepend = (-offset).max(0) as usize;
        if prepend > 0 {
            for v in &mut self.base_counts {
                let mut x = vec![0; prepend];
                x.extend_from_slice(v);
                *v = x;
            }
            for v in &mut self.base_max_qual {
                let mut x = vec![0; prepend];
                x.extend_from_slice(v);
                *v = x;
            }
            for a in &mut self.germline_anchors {
                a.summary_start += prepend as isize;
            }
        }
        let start = if offset < 0 { 0 } else { offset as usize };
        let need = start + other.len();
        for v in &mut self.base_counts {
            if v.len() < need {
                v.resize(need, 0);
            }
        }
        for v in &mut self.base_max_qual {
            if v.len() < need {
                v.resize(need, 0);
            }
        }

        for b in 0..4 {
            for i in 0..other.base_counts[b].len() {
                let dst = start + i;
                self.base_counts[b][dst] =
                    self.base_counts[b][dst].saturating_add(other.base_counts[b][i]);
                self.base_max_qual[b][dst] =
                    self.base_max_qual[b][dst].max(other.base_max_qual[b][i]);
            }
        }
        for &(id, n) in &other.segment_support {
            add_segment_support(&mut self.segment_support, id, n);
        }
        for anchor in &other.germline_anchors {
            let shifted = GermlineAnchor {
                segment_id: anchor.segment_id,
                summary_start: anchor.summary_start + start as isize,
            };
            if !self.germline_anchors.contains(&shifted) {
                self.germline_anchors.push(shifted);
            }
        }
        self.support_features = self.support_features.saturating_add(other.support_features);
        merge_umis(&mut self.supporting_umis, &other.supporting_umis);
    }
}

/// One independent unit of expensive receptor work.  The caller intentionally
/// keeps this as a normal function boundary so a future runner can collect
/// work items in a Vec and feed them to Rayon without changing the assembly
/// implementation.
#[derive(Clone, Copy)]
pub(crate) struct ChainSummaryWork<'a> {
    pub features: &'a [&'a BamFeatureEvidence],
    pub index: &'a VdjIndex,
    pub chain: Chain,
    pub min_overlap: usize,
}

/// Consume all sequence-bearing BAM evidence for one cell/locus into a small
/// set of germline-aware summaries.  Reads disappear as soon as they fit an
/// existing summary.  Compatible but unlinked summaries remain separate until
/// actual sequence/germline evidence bridges them.
impl ChainSummaryWork<'_> {
    pub(crate) fn summarize(self, stats: &mut RunStats) -> Vec<ReceptorSequenceEvidence> {
        let mut summaries = Vec::<ReceptorSequenceEvidence>::new();
        consume_chain_features(
            &mut summaries,
            self.features,
            self.index,
            self.chain,
            self.min_overlap,
            stats,
        );

        // Finish the cell locally: if two completed models can be joined by
        // the cheap completed-model compatibility rule, do it here while this
        // cell is still owned by one Rayon bucket. Persistent state should see
        // only models that exhausted all within-batch merges.
        let batch_summaries = std::mem::take(&mut summaries);
        merge_completed_models(
            &mut summaries,
            batch_summaries,
            self.index,
            self.min_overlap,
            stats,
            false,
        );
        summaries
    }
}

/// Fold another bounded feature batch into an already-persistent chain summary.
/// The caller retains only `summaries`; all raw feature objects may be dropped
/// immediately after this returns.
/// Merge the compact delta produced by one bounded BAM batch into the
/// persistent summaries for one cell/chain.
///
/// The expensive raw-read assembly has already happened against an empty,
/// batch-local summary set.  Persistent state is therefore probed only once
/// per compact incoming summary rather than once per BAM sequence part.
fn trace_new_summary_split(
    context: &str,
    incoming: &ReceptorSequenceEvidence,
    existing: &[ReceptorSequenceEvidence],
    index: &VdjIndex,
) {
    if std::env::var_os("SC_VDJ_TRACE_SUMMARY_SPLITS").is_none() {
        return;
    }
    eprintln!("\n[sc-vdj split-trace] NEW SUMMARY: {context}; incoming was rejected by {} existing model(s)", existing.len());
    incoming.trace_split_dump("INCOMING", index);
    for (i, model) in existing.iter().enumerate() {
        model.trace_split_dump(&format!("REJECTING MODEL #{i}"), index);
    }
    eprintln!("[sc-vdj split-trace] END NEW SUMMARY\n");
}

/// Merge fully interpreted batch-local models into persistent models.
///
/// This is deliberately *not* the read/model discovery path.  Every incoming
/// summary has already consumed all of its raw/refinement evidence inside the
/// Rayon modeling loop.  Persistent merge therefore only locates an expected
/// overlap using germline placement plus packed sequence comparisons and adds
/// the evidence arrays.  It never runs dynamic-programming alignment and never
/// queues refinement work for a later batch.
pub(crate) fn merge_completed_models(
    summaries: &mut Vec<ReceptorSequenceEvidence>,
    batch_summaries: Vec<ReceptorSequenceEvidence>,
    index: &VdjIndex,
    min_overlap: usize,
    stats: &mut RunStats,
    count_persistent_merge: bool,
) {
    for incoming in batch_summaries {
        let mut target = None;
        let mut target_offset = 0isize;
        for (i, existing) in summaries.iter().enumerate() {
            if existing.has_hard_segment_conflict(&incoming, index) {
                continue;
            }
            if let Some(offset) = existing.verified_model_offset(&incoming, min_overlap) {
                target = Some(i);
                target_offset = offset;
                break;
            }
        }

        if let Some(i) = target {
            if count_persistent_merge {
                stats.report("vdj.model_merge.merged");
            }
            summaries[i].merge_at(&incoming, target_offset);
            summaries[i].refresh_packed_consensus(index);
        } else {
            if count_persistent_merge {
                stats.report("vdj.model_merge.inserted");
            }
            summaries.push(incoming);
        }
    }

    summaries.sort_by_key(|s| std::cmp::Reverse(s.support_features));
}

/// Rank mapped collectors and rescue at most two independent hypotheses.
/// The remaining collectors are donors, never independent merge targets.

fn trace_seed(id: usize, s: &ReceptorSequenceEvidence, index: &VdjIndex) {
    let locus = s
        .segment_ids()
        .find_map(|id| index.segment(id))
        .map(|s| s.chain.as_str())
        .unwrap_or("unknown");
    let segments = s
        .segment_support
        .iter()
        .map(|(id, n)| {
            index
                .segment(*id)
                .map(|s| format!("{:?}:{}:{n}", s.kind, s.name))
                .unwrap_or_else(|| format!("{id:?}:{n}"))
        })
        .collect::<Vec<_>>()
        .join(",");
    eprintln!(
        "VDJ_SEEDS\t{id}\t{locus}\t{segments}\t{}\t{}\t{}\t{}\t{:?}",
        s.supporting_umis.len(),
        s.support_features,
        s.len(),
        String::from_utf8_lossy(&s.consensus(index)),
        s.germline_anchors
    );
}

fn trace_merge(
    target: usize,
    donor: usize,
    result: &str,
    reason: &str,
    offset: Option<isize>,
    overlap: Option<usize>,
    model: Option<&ReceptorSequenceEvidence>,
    index: &VdjIndex,
) {
    let off = offset.map(|v| v.to_string()).unwrap_or_default();
    let bp = overlap.map(|v| v.to_string()).unwrap_or_default();
    let (len, umis, seq) = model
        .map(|s| {
            (
                s.len().to_string(),
                s.supporting_umis.len().to_string(),
                String::from_utf8_lossy(&s.consensus(index)).into_owned(),
            )
        })
        .unwrap_or_default();
    eprintln!(
        "VDJ_MERGE\t{target}\t{donor}\t{result}\t{reason}\t{off}\t{bp}\t{len}\t{umis}\t{seq}"
    );
}
pub(crate) fn consolidate_final_models(
    summaries: &mut Vec<ReceptorSequenceEvidence>,
    index: &VdjIndex,
    min_overlap: usize,
    stats: &mut RunStats,
) {
    if summaries.is_empty() {
        return;
    }
    let trace = std::env::var_os("SC_VDJ_TRACE_CONSOLIDATION").is_some();
    let mut ids = Vec::new();
    if trace {
        eprintln!("VDJ_SEEDS\tid\tlocus\tsegments(kind:name:features)\tumis\tfeatures\tlength\tsequence\tanchors");
        eprintln!(
            "VDJ_MERGE\ttarget\tdonor\tresult\treason\toffset\toverlap_bp\tlength\tumis\tsequence"
        );
        eprintln!("VDJ_SELECTION\tid\tdecision\treason");
    }
    use crate::index::SegmentKind;
    let best = |s: &ReceptorSequenceEvidence, kind| {
        s.segment_ids()
            .filter(|&id| index.segment(id).is_some_and(|seg| seg.kind == kind))
            .max_by_key(|&id| (s.segment_support(id), std::cmp::Reverse(id)))
    };
    let gene = |id| {
        index
            .segment(id)
            .map(|seg| seg.name.split('*').next().unwrap_or(&seg.name))
    };
    let signature = |s: &ReceptorSequenceEvidence| {
        (
            best(s, SegmentKind::V).and_then(gene),
            best(s, SegmentKind::J).and_then(gene),
        )
    };
    let rank = |s: &ReceptorSequenceEvidence| {
        let (v, j) = signature(s);
        let c = best(s, SegmentKind::C);
        (
            v.is_some() && j.is_some() && c.is_some(),
            v.is_some() && j.is_some(),
            v.is_some(),
            j.is_some(),
            s.supporting_umis.len(),
            s.support_features,
            s.len(),
        )
    };
    let mut donors = std::mem::take(summaries);
    donors.sort_by_key(|s| std::cmp::Reverse(rank(s)));
    if trace {
        ids.extend(0..donors.len());
        for (id, model) in donors.iter().enumerate() {
            trace_seed(id, model, index);
        }
    }
    stats.report_n("vdj.selection.collectors", donors.len());
    let original = donors.clone();
    let mut fallback = None;
    while summaries.len() < 2 {
        let eligible = |s: &ReceptorSequenceEvidence| {
            let (v, j) = signature(s);
            v.is_some()
                && summaries.iter().all(|chosen| {
                    let (cv, cj) = signature(chosen);
                    v != cv || (j.is_some() && cj.is_some() && j != cj)
                })
        };
        let Some(pos) = donors.iter().position(eligible) else {
            break;
        };
        let mut model = donors.remove(pos);
        let target_id = if trace { ids.remove(pos) } else { 0 };
        if trace {
            eprintln!("VDJ_SELECTION\t{target_id}\tselected\tranked_seed");
        }
        if model.complete_supported(index) {
            if trace {
                eprintln!("VDJ_SELECTION\t{target_id}\tstop_extension\talready_complete");
            }
            stats.report("vdj.selection.complete_untouched");
        } else {
            // One bounded pass; only extending, verified placements may change a seed.
            for (di, donor) in donors.iter().enumerate() {
                let donor_id = if trace { ids[di] } else { 0 };
                if model.has_hard_segment_conflict(donor, index) {
                    if trace {
                        trace_merge(
                            target_id,
                            donor_id,
                            "rejected",
                            "segment_conflict",
                            None,
                            None,
                            None,
                            index,
                        );
                    }
                    continue;
                }
                let (Some(a), Some(b)) = (model.packed_consensus(), donor.packed_consensus())
                else {
                    if trace {
                        trace_merge(
                            target_id,
                            donor_id,
                            "rejected",
                            "missing_packed_consensus",
                            None,
                            None,
                            None,
                            index,
                        );
                    }
                    continue;
                };
                let shared = model.germline_anchors.iter().flat_map(|x| {
                    donor
                        .germline_anchors
                        .iter()
                        .filter(move |y| x.segment_id == y.segment_id)
                        .map(move |y| x.summary_start - y.summary_start)
                });
                let offsets: Vec<_> = shared.collect();
                let offset = if offsets.is_empty() {
                    unique_offset(
                        a.overlap_offsets_with_seeds(
                            b,
                            min_overlap.max(24),
                            &model.overlap_seeds,
                            &donor.overlap_seeds,
                        )
                        .into_iter()
                        .filter(|&off| verified_overlap(a, b, off, min_overlap)),
                    )
                } else {
                    unique_offset(offsets.into_iter())
                        .filter(|&off| verified_overlap(a, b, off, min_overlap))
                };
                let Some(off) = offset else {
                    if trace {
                        trace_merge(
                            target_id,
                            donor_id,
                            "rejected",
                            "no_unique_verified_offset",
                            None,
                            None,
                            None,
                            index,
                        );
                    }
                    continue;
                };
                let overlap = if trace {
                    Some(
                        a.size.saturating_sub(off.max(0) as usize).min(
                            b.size
                                .saturating_sub(if off < 0 { off.unsigned_abs() } else { 0 }),
                        ),
                    )
                } else {
                    None
                };
                if off >= 0 && off as usize + b.size <= a.size {
                    if trace {
                        trace_merge(
                            target_id,
                            donor_id,
                            "rejected",
                            "contained",
                            Some(off),
                            overlap,
                            None,
                            index,
                        );
                    }
                    continue;
                }
                model.merge_at(donor, off);
                model.refresh_packed_consensus(index);
                stats.report("vdj.selection.donor_extensions");
                if trace {
                    trace_merge(
                        target_id,
                        donor_id,
                        "merged",
                        "verified_overlap",
                        Some(off),
                        overlap,
                        Some(&model),
                        index,
                    );
                }
                if model.complete_supported(index) {
                    if trace {
                        eprintln!(
                            "VDJ_SELECTION\t{target_id}\tstop_extension\tcomplete_after_merge"
                        );
                    }
                    break;
                }
            }
        }
        let (v, j) = signature(&model);
        if v.is_some() && j.is_some() {
            summaries.push(model);
        } else if fallback.is_none() {
            fallback = Some(model);
        }
        // A supported receptor takes precedence over further weak seed searches.
        if !summaries.is_empty()
            && !donors.iter().any(|s| {
                let (v, j) = signature(s);
                v.is_some() && j.is_some()
            })
        {
            break;
        }
    }
    if summaries.is_empty() {
        if let Some(model) = fallback {
            summaries.push(model);
        }
    }
    stats.report_n("vdj.selection.selected", summaries.len());
    stats.report_n("vdj.selection.unselected_collectors", donors.len());
    if trace {
        for id in ids {
            eprintln!("VDJ_SELECTION\t{id}\tdiscarded\tnot_selected_as_seed");
        }
    }
    // Keep the original evidence for conditional rescue, not direct annotation.
    for mut donor in original {
        donor.fallback_only = true;
        summaries.push(donor);
    }
}

impl ReceptorSequenceEvidence {
    /// Extend a ranked rescue seed, never a complete model, with compatible donors.
    pub(crate) fn rescue_extend_from_donors(
        &mut self,
        donors: &[&Self],
        index: &VdjIndex,
        min_overlap: usize,
        stats: &mut RunStats,
    ) {
        if self.complete_supported(index) {
            return;
        }
        let mut used = vec![false; donors.len()];
        for allow_nw in [false, true] {
            loop {
                let mut changed = false;
                for (i, donor) in donors.iter().enumerate() {
                    if used[i] || self.complete_supported(index) {
                        continue;
                    }
                    if self.has_hard_segment_conflict(donor, index) {
                        continue;
                    }
                    if self.try_consume(donor, index, min_overlap, stats, allow_nw) {
                        used[i] = true;
                        changed = true;
                    }
                }
                if !changed || self.complete_supported(index) {
                    break;
                }
            }
        }
    }
}

fn insert_umi(umis: &mut BTreeSet<Vec<u8>>, umi: &[u8]) {
    if !umis.contains(umi) {
        umis.insert(umi.to_vec());
    }
}

fn merge_umis(dst: &mut BTreeSet<Vec<u8>>, src: &BTreeSet<Vec<u8>>) {
    for umi in src {
        insert_umi(dst, umi);
    }
}

fn consume_chain_features(
    summaries: &mut Vec<ReceptorSequenceEvidence>,
    features: &[&BamFeatureEvidence],
    index: &VdjIndex,
    chain: Chain,
    min_overlap: usize,
    stats: &mut RunStats,
) {
    let mut ordered_features = features.to_vec();
    ordered_features.sort_unstable_by_key(|feature| {
        feature
            .mappings
            .iter()
            .filter(|m| m.alignment.tid >= 0)
            .map(|m| (m.alignment.tid, m.alignment.start))
            .min()
            .unwrap_or((i32::MAX, u32::MAX))
    });

    for feature in ordered_features {
        let mut segment_ids: Vec<_> = feature
            .mappings
            .iter()
            .filter_map(|m| {
                index
                    .segment(m.segment_id)
                    .filter(|s| s.chain == chain)
                    .map(|_| m.segment_id)
            })
            .collect();
        segment_ids.sort_unstable();
        segment_ids.dedup();
        if segment_ids.is_empty() {
            continue;
        }

        let reverse = feature
            .mappings
            .iter()
            .filter_map(|m| {
                let s = index.segment(m.segment_id)?;
                (s.chain == chain).then_some(
                    m.alignment.is_reverse ^ matches!(s.strand, crate::index::Strand::Minus),
                )
            })
            .reduce(|a, b| if a == b { a } else { false })
            .unwrap_or(false);

        for part in [&feature.sequence.r1, &feature.sequence.r2]
            .into_iter()
            .flatten()
        {
            let trimmed = part.trim_unreliable_ends();
            let part = trimmed.as_ref().unwrap_or(part);
            if part.bases.is_empty() {
                crate::cell_report::event(feature.id, "assembly", "NO_empty_sequence", || {
                    chain.as_str().into()
                });
                continue;
            }
            if let Some(read) = PendingPackedRead::from_part(
                part,
                &segment_ids,
                reverse,
                index,
                min_overlap,
                feature.umi.as_deref(),
            ) {
                // Probe existing collectors directly. No read is queued or
                // converted to a model unless every compatible placement fails.
                let seeds = read.packed.overlap_seeds();
                let mut target = None;
                for (i, model) in summaries.iter().enumerate() {
                    if let Some(offset) = read_offset(model, &read, &seeds, index, min_overlap) {
                        target = Some((i, offset));
                        break;
                    }
                }
                if let Some((i, offset)) = target {
                    let model = &mut summaries[i];
                    let known_umi = read
                        .umi
                        .as_deref()
                        .is_some_and(|u| model.supporting_umis.contains(u));
                    let extends = offset <= -MODEL_MIN_EXTENSION
                        || offset + read.packed.size as isize
                            >= model.len() as isize + MODEL_MIN_EXTENSION;
                    if known_umi && !extends {
                        stats.report("vdj.model_route.same_umi_nonextending_skips");
                        crate::cell_report::event(
                            feature.id,
                            "assembly",
                            "NO_same_umi_nonextending",
                            || chain.as_str().into(),
                        );
                        continue;
                    }
                    model.merge_packed_at(&read, offset, index);
                    stats.report("vdj.model_route.direct_read_admissions");
                    crate::cell_report::event(
                        feature.id,
                        "assembly",
                        "YES_direct_admission",
                        || chain.as_str().into(),
                    );
                } else {
                    crate::cell_report::event(feature.id, "assembly", "YES_new_collector", || {
                        chain.as_str().into()
                    });
                    let incoming = read.into_summary(index);
                    trace_new_summary_split("direct admission", &incoming, summaries, index);
                    summaries.push(incoming);
                    stats.report("vdj.model_route.new_summaries");
                }
            } else {
                // Preserve ambiguous observations without lossy 2-bit encoding.
                let incoming = ReceptorSequenceEvidence::from_part(
                    part,
                    &segment_ids,
                    reverse,
                    index,
                    min_overlap,
                    feature.umi.as_deref(),
                );
                merge_completed_models(summaries, vec![incoming], index, min_overlap, stats, false);
                stats.report("vdj.model_route.unpackable_fallbacks");
            }
        }
    }
}

/// Ungapped placement of a read, without allocating a temporary evidence model.
fn read_offset(
    model: &ReceptorSequenceEvidence,
    read: &PendingPackedRead,
    seeds: &[(usize, u16)],
    index: &VdjIndex,
    min_overlap: usize,
) -> Option<isize> {
    use crate::index::SegmentKind;
    for kind in [
        SegmentKind::V,
        SegmentKind::D,
        SegmentKind::J,
        SegmentKind::C,
    ] {
        let is_kind = |id| index.segment(id).is_some_and(|s| s.kind == kind);
        if model.segment_ids().any(is_kind)
            && read.segment_ids.iter().copied().any(is_kind)
            && !read
                .segment_ids
                .iter()
                .copied()
                .any(|id| is_kind(id) && model.segment_support(id) > 0)
        {
            return None;
        }
    }
    let p = model.packed_consensus()?;
    let mut shared = model.germline_anchors.iter().flat_map(|a| {
        read.germline_anchors
            .iter()
            .filter(move |b| a.segment_id == b.segment_id)
            .map(move |b| a.summary_start - b.summary_start)
    });
    if let Some(off) = shared.next() {
        return (shared.all(|x| x == off) && verified_overlap(p, &read.packed, off, min_overlap))
            .then_some(off);
    }
    if !read
        .segment_ids
        .iter()
        .any(|id| model.segment_support(*id) > 0)
    {
        return None;
    }
    unique_offset(
        p.overlap_offsets_with_seeds(
            &read.packed,
            min_overlap.max(24),
            &model.overlap_seeds,
            seeds,
        )
        .into_iter()
        .filter(|&off| verified_overlap(p, &read.packed, off, min_overlap)),
    )
}

fn collapse_from(
    summaries: &mut Vec<ReceptorSequenceEvidence>,
    mut target: usize,
    index: &VdjIndex,
    min_overlap: usize,
    stats: &mut RunStats,
    allow_nw: bool,
    mut trace_ids: Option<&mut Vec<usize>>,
) {
    loop {
        if summaries[target].complete_supported(index) {
            if let Some(ids) = trace_ids.as_ref() {
                eprintln!(
                    "VDJ_SELECTION\t{}\tstop_extension\talready_complete",
                    ids[target]
                );
            }
            break;
        }
        let mut merged = false;
        for other in 0..summaries.len() {
            if other == target {
                continue;
            }
            if summaries[other].complete_supported(index) {
                if let Some(ids) = trace_ids.as_ref() {
                    trace_merge(
                        ids[target],
                        ids[other],
                        "skipped",
                        "donor_complete",
                        None,
                        None,
                        None,
                        index,
                    );
                }
                continue;
            }
            if summaries[target].has_hard_segment_conflict(&summaries[other], index) {
                if let Some(ids) = trace_ids.as_ref() {
                    trace_merge(
                        ids[target],
                        ids[other],
                        "rejected",
                        "segment_conflict",
                        None,
                        None,
                        None,
                        index,
                    );
                }
                continue;
            }

            let (model, candidate) = if target < other {
                let (left, right) = summaries.split_at_mut(other);
                (&mut left[target], &right[0])
            } else {
                let (left, right) = summaries.split_at_mut(target);
                (&mut right[0], &left[other])
            };
            if !model.try_consume(candidate, index, min_overlap, stats, allow_nw) {
                if let Some(ids) = trace_ids.as_ref() {
                    trace_merge(
                        ids[target],
                        ids[other],
                        "rejected",
                        if allow_nw {
                            "packed_or_nw_failed"
                        } else {
                            "packed_failed"
                        },
                        None,
                        None,
                        None,
                        index,
                    );
                }
                continue;
            }

            if let Some(ids) = trace_ids.as_mut() {
                trace_merge(
                    ids[target],
                    ids[other],
                    "merged",
                    if allow_nw { "packed_or_nw" } else { "packed" },
                    None,
                    None,
                    Some(model),
                    index,
                );
                eprintln!(
                    "VDJ_SELECTION\t{}\tconsumed\tmerged_into_{}",
                    ids[other], ids[target]
                );
                ids.swap_remove(other);
            }
            summaries.swap_remove(other);
            if other < summaries.len() && target == summaries.len() {
                // target was the last element and got moved into `other` by
                // swap_remove.
                target = other;
            }
            merged = true;
            break;
        }
        if !merged {
            break;
        }
    }
}

fn add_segment_support(dst: &mut Vec<(SegmentId, u32)>, id: SegmentId, n: u32) {
    if let Some((_, count)) = dst.iter_mut().find(|(x, _)| *x == id) {
        *count = count.saturating_add(n);
    } else {
        dst.push((id, n));
    }
}

fn base_index(b: u8) -> Option<usize> {
    match b.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

fn base_from_index(i: usize) -> u8 {
    [b'A', b'C', b'G', b'T'][i.min(3)]
}

#[allow(dead_code)]
#[derive(Debug)]
struct OverlapAlignment {
    columns: Vec<(Option<usize>, Option<usize>)>,
}

/// Indel-aware overlap alignment used only as a rescue after the packed,
/// ungapped fast path failed.  This is Needleman-Wunsch with free terminal
/// gaps: choose the best endpoint on the last row/column, then traceback to an
/// edge.  We require >=90% identity among aligned A/C/G/T pairs and at least
/// `max(min_overlap, 24)` informative aligned bases.
#[allow(dead_code)] // Not used by receptor assembly.
fn needleman_wunsch_overlap(a: &[u8], b: &[u8], min_overlap: usize) -> Option<OverlapAlignment> {
    if a.is_empty() || b.is_empty() {
        return None;
    }
    let n = a.len();
    let m = b.len();
    let width = m + 1;
    let mut score = vec![0i32; (n + 1) * width];
    let mut trace = vec![0u8; (n + 1) * width]; // 1 diag, 2 up, 3 left

    // Free leading terminal gaps: first row/column stay zero.
    for i in 1..=n {
        for j in 1..=m {
            let x = a[i - 1].to_ascii_uppercase();
            let y = b[j - 1].to_ascii_uppercase();
            let pair = if x == y && matches!(x, b'A' | b'C' | b'G' | b'T') {
                3
            } else {
                -3
            };
            let diag = score[(i - 1) * width + (j - 1)] + pair;
            let up = score[(i - 1) * width + j] - 4;
            let left = score[i * width + (j - 1)] - 4;
            let (best, dir) = if diag >= up && diag >= left {
                (diag, 1)
            } else if up >= left {
                (up, 2)
            } else {
                (left, 3)
            };
            score[i * width + j] = best;
            trace[i * width + j] = dir;
        }
    }

    // Free trailing terminal gaps: end on whichever last-row/last-column cell
    // has the best score.
    let mut end = (n, m);
    let mut best = i32::MIN;
    for j in 1..=m {
        let s = score[n * width + j];
        if s > best {
            best = s;
            end = (n, j);
        }
    }
    for i in 1..=n {
        let s = score[i * width + m];
        if s > best {
            best = s;
            end = (i, m);
        }
    }

    let (mut i, mut j) = end;
    let mut core = Vec::<(Option<usize>, Option<usize>)>::new();
    let mut informative = 0usize;
    let mut matches = 0usize;
    let mut indel_bases = 0usize;
    while i > 0 && j > 0 {
        match trace[i * width + j] {
            1 => {
                let ai = i - 1;
                let bj = j - 1;
                let x = a[ai].to_ascii_uppercase();
                let y = b[bj].to_ascii_uppercase();
                if matches!(x, b'A' | b'C' | b'G' | b'T') && matches!(y, b'A' | b'C' | b'G' | b'T')
                {
                    informative += 1;
                    if x == y {
                        matches += 1;
                    }
                }
                core.push((Some(ai), Some(bj)));
                i -= 1;
                j -= 1;
            }
            2 => {
                core.push((Some(i - 1), None));
                indel_bases += 1;
                i -= 1;
            }
            3 => {
                core.push((None, Some(j - 1)));
                indel_bases += 1;
                j -= 1;
            }
            _ => break,
        }
    }
    let start_i = i;
    let start_j = j;
    core.reverse();

    let required = min_overlap.max(24);
    let compared = informative + indel_bases;
    if compared < required || matches * 100 < compared * 90 {
        return None;
    }

    let mut columns = Vec::with_capacity(n + m);
    // At most one side has an unaligned leading terminal prefix at traceback
    // termination.  Preserve it as one-sided evidence.
    for ai in 0..start_i {
        columns.push((Some(ai), None));
    }
    for bj in 0..start_j {
        columns.push((None, Some(bj)));
    }
    columns.extend(core);
    for ai in end.0..n {
        columns.push((Some(ai), None));
    }
    for bj in end.1..m {
        columns.push((None, Some(bj)));
    }

    Some(OverlapAlignment { columns })
}

fn trace_overlap_placement(
    method: &str,
    a: &ReceptorSequenceEvidence,
    b: &ReceptorSequenceEvidence,
    index: &VdjIndex,
    offset: isize,
) {
    if std::env::var_os("SC_VDJ_TRACE_OVERLAPS").is_none() {
        return;
    }

    let a_seq = a.consensus(index);
    let b_seq = b.consensus(index);
    let left = 0isize.min(offset);
    let a_pad = (0isize - left) as usize;
    let b_pad = (offset - left) as usize;
    let width = (a_pad + a_seq.len()).max(b_pad + b_seq.len());

    let mut a_line = vec![b' '; width];
    let mut b_line = vec![b' '; width];
    a_line[a_pad..a_pad + a_seq.len()].copy_from_slice(&a_seq);
    b_line[b_pad..b_pad + b_seq.len()].copy_from_slice(&b_seq);

    let mut marks = vec![b' '; width];
    for pos in 0..width {
        let aa = a_line[pos];
        let bb = b_line[pos];
        if aa == b' ' || bb == b' ' {
            continue;
        }
        marks[pos] = if aa == bb && aa != b'N' { b'|' } else { b'.' };
    }

    eprintln!("\\n[sc-vdj overlap-trace] method={method} offset={offset}");
    eprintln!(
        "[sc-vdj overlap-trace] A: {}",
        String::from_utf8_lossy(&a_seq)
    );
    eprintln!(
        "[sc-vdj overlap-trace] B: {}",
        String::from_utf8_lossy(&b_seq)
    );
    eprintln!("[sc-vdj overlap-trace] placed:");
    eprintln!(
        "[sc-vdj overlap-trace] A  {}",
        String::from_utf8_lossy(&a_line)
    );
    eprintln!(
        "[sc-vdj overlap-trace]    {}",
        String::from_utf8_lossy(&marks)
    );
    eprintln!(
        "[sc-vdj overlap-trace] B  {}",
        String::from_utf8_lossy(&b_line)
    );
}

fn known_offset_is_compatible_packed(
    a: &OneHotSequence,
    b: &OneHotSequence,
    off: isize,
    min_overlap: usize,
    max_mismatches: usize,
) -> bool {
    let a0 = off.max(0) as usize;
    let b0 = (-off).max(0) as usize;
    if a0 >= a.len() || b0 >= b.len() {
        return false;
    }
    let ov = (a.len() - a0).min(b.len() - b0);
    if ov < min_overlap {
        return false;
    }
    let Some((informative, compatible)) = a.compatibility_counts(a0, b, b0, ov) else {
        return false;
    };
    informative >= min_overlap && informative.saturating_sub(compatible) <= max_mismatches
}

#[allow(dead_code)]
fn overlap_is_compatible_packed(
    a: &OneHotSequence,
    b: &OneHotSequence,
    off: isize,
    min_overlap: usize,
) -> bool {
    let a0 = off.max(0) as usize;
    let b0 = (-off).max(0) as usize;
    if a0 >= a.len() || b0 >= b.len() {
        return false;
    }
    let ov = (a.len() - a0).min(b.len() - b0);
    if ov < min_overlap {
        return false;
    }
    let Some((informative, compatible)) = a.compatibility_counts(a0, b, b0, ov) else {
        return false;
    };
    informative >= min_overlap && compatible * 100 >= informative * 90
}

fn best_offset_packed(
    a: &OneHotSequence,
    b: &OneHotSequence,
    min_overlap: usize,
) -> Option<(isize, usize)> {
    if a.len() < min_overlap || b.len() < min_overlap {
        return None;
    }
    let mut best = None;
    let lo = -(b.len() as isize) + min_overlap as isize;
    let hi = a.len() as isize - min_overlap as isize;
    for off in lo..=hi {
        let a0 = off.max(0) as usize;
        let b0 = (-off).max(0) as usize;
        let ov = (a.len() - a0).min(b.len() - b0);
        if ov < min_overlap {
            continue;
        }
        let Some((informative, compatible)) = a.compatibility_counts(a0, b, b0, ov) else {
            continue;
        };
        if informative < min_overlap || compatible * 100 < informative * 90 {
            continue;
        }
        let cand = (off, compatible);
        if best.is_none_or(|x: (isize, usize)| cand.1 > x.1) {
            best = Some(cand);
        }
    }
    best
}

pub(super) fn fast_anchor_offset(reference: &[u8], query: &[u8], seed_len: usize) -> Option<isize> {
    let k = seed_len.min(reference.len()).min(query.len());
    if k < 4 {
        return None;
    }

    // Probe a few deterministic seeds across the observed sequence.  This
    // avoids a full dynamic-programming alignment for every BAM fragment while
    // still tolerating junction sequence outside the anchored germline region.
    let max_q = query.len() - k;
    let mut starts = [0usize, max_q / 3, (max_q * 2) / 3, max_q];
    starts.sort_unstable();
    let mut best = None::<(usize, isize)>;

    for &qs in &starts {
        let seed = &query[qs..qs + k];
        for rs in 0..=reference.len() - k {
            if &reference[rs..rs + k] != seed {
                continue;
            }
            let off = rs as isize - qs as isize;
            let r0 = off.max(0) as usize;
            let q0 = (-off).max(0) as usize;
            let ov = (reference.len() - r0).min(query.len() - q0);
            if ov < k {
                continue;
            }
            let matches = (0..ov)
                .filter(|i| reference[r0 + i] == query[q0 + i])
                .count();
            if matches * 100 < ov * 80 {
                continue;
            }
            if best.is_none_or(|x| matches > x.0) {
                best = Some((matches, off));
            }
        }
    }
    best.map(|(_, off)| off)
}

#[cfg(test)]
mod direct_assembly_tests {
    use super::*;

    #[test]
    fn conflicting_offsets_and_ambiguous_placements_are_rejected() {
        assert_eq!(unique_offset([3, 3].into_iter()), Some(3));
        assert_eq!(unique_offset([3, 4].into_iter()), None);
        let a = IntToDna::try_new(b"ACGTGCTAGCTGATCGATGCTAGCTGAC").unwrap();
        assert!(verified_overlap(&a, &a, 0, 24));
        assert!(!verified_overlap(&a, &a, 20, 24));
    }

    #[test]
    fn unmapped_containment_and_extension() {
        let index = VdjIndex::from_segments(vec![]).unwrap();
        let bases = b"ACGTTGCAACCTGATCGTACCGATGCTAGCATGGA";
        let read = PendingPackedRead {
            packed: IntToDna::try_new(bases).unwrap(),
            qualities: vec![30; bases.len()],
            segment_ids: vec![],
            germline_anchors: vec![],
            umi: Some(b"AAAA".to_vec()),
        };
        let mut model = read.into_summary(&index);
        let before = model.base_counts.clone();
        let contained = IntToDna::try_new(bases).unwrap();
        let offset = model
            .unmapped_offset(&contained, &contained.overlap_seeds(), 12)
            .unwrap();
        assert!(!model.admit_unmapped(contained, vec![], Some(b"CCCC".to_vec()), offset, &index));
        assert_eq!(model.base_counts, before);
        assert_eq!(model.supporting_umis.len(), 2);
        let mut extended = bases.to_vec();
        extended.extend_from_slice(b"TTGAC");
        let packed = IntToDna::try_new(&extended).unwrap();
        let offset = model
            .unmapped_offset(&packed, &packed.overlap_seeds(), 12)
            .unwrap();
        assert!(model.admit_unmapped(packed, vec![30; extended.len()], None, offset, &index));
        assert_eq!(model.consensus(&index), extended);
        assert!(model
            .unmapped_offset(
                &IntToDna::try_new(b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA").unwrap(),
                &[],
                12
            )
            .is_none());
    }

    #[test]
    fn direct_accumulation_preserves_deep_counts_and_unique_umis() {
        let index = VdjIndex::from_segments(vec![]).unwrap();
        let read = PendingPackedRead {
            packed: IntToDna::try_new(b"ACGTACGT").unwrap(),
            qualities: vec![30; 8],
            segment_ids: vec![],
            germline_anchors: vec![],
            umi: Some(b"ACGT".to_vec()),
        };
        let mut model = read.clone().into_summary(&index);
        for _ in 0..70_000 {
            model.merge_packed_at(&read, 0, &index);
        }
        assert_eq!(model.base_counts[0][0], 70_001);
        assert_eq!(model.support_features, 70_001);
        assert_eq!(model.supporting_umis.len(), 1);
        assert_eq!(model.consensus(&index), b"ACGTACGT");
    }
}
