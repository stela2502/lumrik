use crate::IntToDna;
use std::collections::BTreeSet;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct GermlineAnchor<I> {
    pub segment_id: I,
    pub summary_start: isize,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct EmergingSequence<I> {
    pub base_counts: [Vec<u32>; 4],
    pub base_max_qual: [Vec<u8>; 4],
    /// (segment id, number of contributing BAM features nominating it).
    pub segment_support: Vec<(I, u32)>,
    /// Placement of germline segment coordinate 0 in summary coordinates.
    /// Missing placements are simply omitted; the segment can still be used as
    /// a merge/indexing identity and for downstream support scoring.
    pub germline_anchors: Vec<GermlineAnchor<I>>,
    pub support_features: u32,
    /// Unique corrected molecule barcodes contributing to this assembled receptor.
    pub supporting_umis: BTreeSet<Vec<u8>>,
    /// Packed current best sequence. Kept in lock-step with the A/C/G/T
    /// evidence so hot-path matching and the later rediscovery pass do not
    /// have to rebuild a sequence representation from the count vectors.
    /// `None` means the current consensus contains an unobserved/ambiguous N.
    pub packed_consensus: Option<IntToDna>,
    pub overlap_seeds: Vec<(usize, u16)>,
    pub origins: Vec<GenomicOrigin>,
}

/// Original genomic blocks; assembled range describes the contributing fragment,
/// not a base-by-base genomic alignment.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct GenomicOrigin {
    pub tid: i32,
    pub reverse: bool,
    pub blocks: Vec<(u32, u32)>,
    pub assembled: std::ops::Range<usize>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct FinalizedSequence<I> {
    pub sequence: Option<IntToDna>,
    pub ambiguous_sequence: Option<Vec<u8>>,
    pub segment_support: Vec<(I, u32)>,
    pub germline_anchors: Vec<GermlineAnchor<I>>,
    pub origins: Vec<GenomicOrigin>,
    pub supporting_umis: BTreeSet<Vec<u8>>,
    pub support_features: u32,
}

impl<I: Copy + Eq + std::hash::Hash> EmergingSequence<I> {
    pub fn len(&self) -> usize { self.base_counts.iter().map(Vec::len).max().unwrap_or(0) }
    /// Infer short insertion errors from a sharp internal coverage valley.
    /// Returns removed bases; coverage is evidence, not a direct gap count.
    pub fn correct_insertion_errors(&mut self) -> usize {
        let n = self.len();
        let coverage: Vec<u64> = (0..n).map(|i| self.base_counts.iter()
            .map(|v| u64::from(v.get(i).copied().unwrap_or(0))).sum()).collect();
        let mut remove = vec![false; n];
        let mut i = 1;
        while i + 1 < n {
            let left = coverage[i - 1];
            if left < 8 || coverage[i] == 0 || coverage[i] * 4 > left {
                i += 1;
                continue;
            }
            let mut end = i + 1;
            while end < n && coverage[end] > 0 && coverage[end] * 4 <= left {
                end += 1;
            }
            if end < n && end - i <= 3 {
                let right = coverage[end];
                let flank = left.min(right);
                if flank >= 8 && left.max(right) <= flank * 2
                    && coverage[i..end].iter().all(|&c| c * 4 <= flank) {
                    remove[i..end].fill(true);
                }
            }
            i = end;
        }
        let removed = remove.iter().filter(|&&r| r).count();
        if removed == 0 { return 0; }
        let mut next = 0;
        let map: Vec<Option<usize>> = remove.iter().map(|&r| {
            if r { None } else { let pos = next; next += 1; Some(pos) }
        }).collect();
        for counts in &mut self.base_counts {
            *counts = counts.iter().enumerate().filter_map(|(i, &v)| (!remove[i]).then_some(v)).collect();
        }
        for quals in &mut self.base_max_qual {
            *quals = quals.iter().enumerate().filter_map(|(i, &v)| (!remove[i]).then_some(v)).collect();
        }
        // Anchors are signed placements of reference position zero, not ranges.
        // Shift by deleted columns before the anchor, including out-of-range anchors.
        for anchor in &mut self.germline_anchors {
            if anchor.summary_start > 0 {
                let end = (anchor.summary_start as usize).min(n);
                anchor.summary_start -= remove[..end].iter().filter(|&&r| r).count() as isize;
            }
        }
        self.origins = self.origins.iter().filter_map(|o| {
            // Preserve genomic provenance even if its entire assembled interval was removed.
            let mut out = o.clone();
            let start = o.assembled.start.min(n);
            let end = o.assembled.end.min(n).max(start);
            let before = |p: usize| p - remove[..p].iter().filter(|&&r| r).count();
            out.assembled = before(start)..before(end);
            Some(out)
        }).collect();
        self.packed_consensus = None;
        self.overlap_seeds.clear();
        debug_assert_eq!(map.iter().flatten().count(), self.len());
        removed
    }
    pub fn finalize(self, consensus: Vec<u8>) -> FinalizedSequence<I> {
        let sequence = IntToDna::try_new(&consensus).ok();
        let ambiguous_sequence = sequence.is_none().then_some(consensus);
        FinalizedSequence { sequence, ambiguous_sequence, segment_support: self.segment_support,
            germline_anchors: self.germline_anchors, origins: self.origins,
            supporting_umis: self.supporting_umis, support_features: self.support_features }
    }
    pub fn merge_aligned(&mut self, other: &Self, columns: &[(Option<usize>, Option<usize>)]) {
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

        self.origins = self.origins.iter().filter_map(|o| o.lift_origin(&self_to_new))
            .chain(other.origins.iter().filter_map(|o| o.lift_origin(&other_to_new))).collect();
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
        let mut seen: std::collections::HashSet<_> = self.germline_anchors.iter().copied().collect();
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
                if seen.insert(shifted) {
                    self.germline_anchors.push(shifted);
                }
            }
        }
        for &(id, n) in &other.segment_support {
            self.add_segment_support(id, n);
        }
        self.support_features = self.support_features.saturating_add(other.support_features);
        self.supporting_umis.extend(other.supporting_umis.iter().cloned());
    }
    pub fn merge_at(&mut self, other: &Self, offset: isize) {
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
        for origin in &mut self.origins { origin.assembled.start += prepend; origin.assembled.end += prepend; }
        self.origins.extend(other.origins.iter().cloned().map(|mut o| { o.assembled.start += start; o.assembled.end += start; o }));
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
            self.add_segment_support(id, n);
        }
        let mut seen: std::collections::HashSet<_> = self.germline_anchors.iter().copied().collect();
        for anchor in &other.germline_anchors {
            let shifted = GermlineAnchor {
                segment_id: anchor.segment_id,
                summary_start: anchor.summary_start + start as isize,
            };
            if seen.insert(shifted) {
                self.germline_anchors.push(shifted);
            }
        }
        self.support_features = self.support_features.saturating_add(other.support_features);
        self.supporting_umis.extend(other.supporting_umis.iter().cloned());
    }
}
impl GenomicOrigin {
    fn lift_origin(&self, map: &[Option<usize>]) -> Option<GenomicOrigin> {
        let mut positions = map.get(self.assembled.clone())?.iter().filter_map(|p| *p);
        let start = positions.next()?;
        let end = positions.last().unwrap_or(start) + 1;
        let mut out = self.clone(); out.assembled = start..end; Some(out)
    }
}
impl<I: Copy + Eq + std::hash::Hash> EmergingSequence<I> {
fn add_segment_support(&mut self, id: I, n: u32) {
    let dst = &mut self.segment_support;
    if let Some((_, count)) = dst.iter_mut().find(|(x, _)| *x == id) { *count = count.saturating_add(n); }
    else { dst.push((id, n)); }
}
}

#[cfg(test)]
mod insertion_tests {
    use super::*;

    fn model(coverage: &[u32]) -> EmergingSequence<u32> {
        EmergingSequence {
            base_counts: [coverage.to_vec(), vec![0; coverage.len()], vec![0; coverage.len()], vec![0; coverage.len()]],
            base_max_qual: std::array::from_fn(|_| vec![30; coverage.len()]),
            ..Default::default()
        }
    }

    #[test]
    fn correct_short_internal_valleys_and_lift_provenance() {
        let mut s = model(&[11, 1, 1, 10]);
        s.germline_anchors.push(GermlineAnchor { segment_id: 1, summary_start: 3 });
        s.origins.push(GenomicOrigin { tid: 2, reverse: false, blocks: vec![(100, 104)], assembled: 1..4 });
        assert_eq!(s.correct_insertion_errors(), 2);
        assert_eq!(s.base_counts[0], vec![11, 10]);
        assert_eq!(s.germline_anchors[0].summary_start, 1);
        assert_eq!(s.origins[0].assembled, 1..2);
        assert_eq!(s.origins[0].blocks, vec![(100, 104)]);
    }

    #[test]
    fn retain_boundaries_gradients_and_weak_or_long_valleys() {
        for coverage in [&[1, 11, 10][..], &[11, 10, 10], &[11, 8, 5, 3], &[3, 1, 3], &[11, 1, 1, 1, 1, 10], &[11, 0, 10]] {
            let mut s = model(coverage);
            assert_eq!(s.correct_insertion_errors(), 0, "{coverage:?}");
        }
        let mut s = model(&[11, 1, 10]);
        assert_eq!(s.correct_insertion_errors(), 1);
        assert_eq!(s.base_counts[0], vec![11, 10]);
    }
}
