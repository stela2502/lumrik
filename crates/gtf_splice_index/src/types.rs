use serde::{Deserialize, Serialize};

/// Genomic strand/orientation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Strand {
    Plus,
    Minus,
    Unknown,
}

impl Strand {
    #[inline]
    pub fn is_compatible_with(self, other: Strand) -> bool {
        // "Unknown" is treated as compatible with either.
        self == Strand::Unknown || other == Strand::Unknown || self == other
    }
}

/// A contiguous genomic interval.
/// Coordinates are 0-based, half-open: [start, end)
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct RefBlock {
    pub start: u32,
    pub end: u32,
}

impl From<(u32, u32)> for RefBlock {
    fn from((start, end): (u32, u32)) -> Self {
        Self::new(start, end)
    }
}

impl RefBlock {
    /// Create a new block. Panics if start >= end.
    pub fn new(start: u32, end: u32) -> Self {
        assert!(start < end, "RefBlock requires start < end");
        Self { start, end }
    }

    #[inline]
    pub fn len(self) -> u32 {
        self.end - self.start
    }

    #[inline]
    pub fn overlaps(self, other: RefBlock) -> bool {
        self.start < other.end && other.start < self.end
    }

    #[inline]
    pub fn contains(self, other: RefBlock) -> bool {
        self.start <= other.start && other.end <= self.end
    }

}

/// Owned interval collection. Order and boundaries are preserved until explicitly merged.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(transparent)]
pub struct RefBlocks(Vec<RefBlock>);

impl From<Vec<RefBlock>> for RefBlocks {
    fn from(blocks: Vec<RefBlock>) -> Self { Self(blocks) }
}

impl From<Vec<(u32, u32)>> for RefBlocks {
    fn from(intervals: Vec<(u32, u32)>) -> Self {
        intervals.into_iter().map(RefBlock::from).collect()
    }
}

impl FromIterator<RefBlock> for RefBlocks {
    fn from_iter<I: IntoIterator<Item = RefBlock>>(iter: I) -> Self {
        Self(iter.into_iter().collect())
    }
}

impl std::ops::Deref for RefBlocks {
    type Target = [RefBlock];
    fn deref(&self) -> &Self::Target { &self.0 }
}

impl<'a> IntoIterator for &'a RefBlocks {
    type Item = &'a RefBlock;
    type IntoIter = std::slice::Iter<'a, RefBlock>;
    fn into_iter(self) -> Self::IntoIter { self.0.iter() }
}

impl RefBlocks {
    pub fn push(&mut self, block: RefBlock) { self.0.push(block); }

    pub fn into_vec(self) -> Vec<RefBlock> { self.0 }

    pub fn cursor_is_past_current_exon(
        &self,
        strand: Strand,
        exon_idx: usize,
        genome_pos0: u32,
    ) -> anyhow::Result<bool> {
        let exon = self
            .get(exon_idx)
            .ok_or_else(|| anyhow::anyhow!("CIGAR extends beyond transcript"))?;

        Ok(match strand {
            Strand::Plus => genome_pos0 >= exon.end,
            Strand::Minus => genome_pos0 < exon.start,
            _ => anyhow::bail!("cannot map unknown-strand transcript"),
        })
    }

    pub fn remaining_in_current_exon(
        &self,
        strand: Strand,
        exon_idx: usize,
        genome_pos0: u32,
    ) -> anyhow::Result<u32> {
        let exon = self.get(exon_idx).ok_or_else(|| anyhow::anyhow!("CIGAR extends beyond transcript"))?;
        match strand {
            Strand::Plus => exon
                .end
                .checked_sub(genome_pos0)
                .filter(|n| *n > 0)
                .ok_or_else(|| {
                    anyhow::anyhow!(
                        "genome position {genome_pos0} not inside plus-strand exon [{}, {})",
                        exon.start,
                        exon.end
                    )
                }),
            Strand::Minus => genome_pos0
                .checked_sub(exon.start)
                .map(|n| n + 1)
                .filter(|n| *n > 0)
                .ok_or_else(|| {
                    anyhow::anyhow!(
                        "genome position {genome_pos0} not inside minus-strand exon [{}, {})",
                        exon.start,
                        exon.end
                    )
                }),
            _ => anyhow::bail!("cannot map unknown-strand transcript"),
        }
    }

    pub fn move_to_next_exon(
        &self,
        strand: Strand,
        exon_idx: &mut usize,
        genome_pos0: &mut u32,
    ) -> anyhow::Result<u32> {
        let current = *self
            .get(*exon_idx)
            .ok_or_else(|| anyhow::anyhow!("missing current exon"))?;

        *exon_idx += 1;

        let next = *self
            .get(*exon_idx)
            .ok_or_else(|| anyhow::anyhow!("CIGAR extends beyond transcript"))?;

        let intron_len = match strand {
            Strand::Plus => next
                .start
                .checked_sub(current.end)
                .ok_or_else(|| anyhow::anyhow!("overlapping or unsorted plus-strand exons"))?,
            Strand::Minus => current
                .start
                .checked_sub(next.end)
                .ok_or_else(|| anyhow::anyhow!("overlapping or unsorted minus-strand exons"))?,
            Strand::Unknown => anyhow::bail!("cannot map unknown-strand transcript"),
        };

        *genome_pos0 = match strand {
            Strand::Plus => next.start,
            Strand::Minus => next.end - 1,
            _ => anyhow::bail!("cannot map unknown-strand transcript"),
        };

        Ok(intron_len)
    }

    /// Positive gaps between consecutive blocks in genomic order.
    pub fn gaps(&self) -> impl Iterator<Item = RefBlock> + '_ {
        self.windows(2).filter_map(|pair| {
            (pair[0].end < pair[1].start)
                .then(|| RefBlock::new(pair[0].end, pair[1].start))
        })
    }

    /// Merge blocks in genomic order, optionally merging touching intervals.
    /// Input must be ordered by start; original gaps are retained.
    pub fn merge_ordered(blocks: impl IntoIterator<Item = RefBlock>, merge_touching: bool) -> Vec<RefBlock> {
        let mut merged: Vec<RefBlock> = Vec::new();
        for block in blocks {
            match merged.last_mut() {
                Some(last) if block.start < last.end || (merge_touching && block.start == last.end) => {
                    last.end = last.end.max(block.end);
                }
                _ => merged.push(block),
            }
        }
        merged
    }

    /// Sort and merge blocks, returning the genomic span (0, 0 for empty input).
    pub fn finalize(&mut self) -> (u32, u32) {
        self.0.sort_unstable_by_key(|b| (b.start, b.end));
        self.0 = Self::merge_ordered(self.0.iter().copied(), true);
        match (self.first(), self.last()) {
            (Some(first), Some(last)) => (first.start, last.end),
            _ => (0, 0),
        }
    }

    /// Sum lengths without merging overlapping blocks.
    pub fn total_length(blocks: &[RefBlock]) -> u64 {
        blocks.iter().map(|block| u64::from(block.len())).sum()
    }

    /// Sum pairwise intersections (not the intersection of interval unions).
    /// Both lists must refer to the same coordinate system.
    pub fn overlap_total(a: &[RefBlock], b: &[RefBlock]) -> u64 {
        a.iter().flat_map(|left| b.iter().map(move |right| {
            u64::from(left.end.min(right.end).saturating_sub(left.start.max(right.start)))
        })).sum()
    }

    /// Length of the union, accepting unsorted valid blocks.
    pub fn union_length(blocks: &[RefBlock]) -> u64 {
        let mut blocks = blocks.to_vec();
        blocks.sort_unstable_by_key(|b| (b.start, b.end));
        let (mut total, mut end) = (0u64, 0u64);
        for block in blocks {
            let start = u64::from(block.start);
            let next_end = u64::from(block.end);
            if next_end > end {
                total += next_end - start.max(end);
                end = next_end;
            }
        }
        total
    }

    /// Compute splice junctions from an ordered list of blocks.
    ///
    /// Junction i is: (blocks[i].end, blocks[i+1].start),
    /// except that small gaps (<= allowed_gap_size) are treated as sequencing/alignment artifacts
    /// and do NOT produce junctions.
    ///
    /// For unspliced reads (len < 2), this returns an empty vec.
    pub fn junctions_from_blocks(blocks: &[RefBlock], allowed_gap_size: u32) -> Vec<(u32, u32)> {
        let mut out = Vec::new();
        if blocks.len() < 2 {
            return out;
        }

        for w in blocks.windows(2) {
            let a = w[0];
            let b = w[1];

            // Overlapping or touching blocks: not a junction
            if b.start <= a.end {
                continue;
            }

            let gap = b.start - a.end;

            // Small gap inside an exon (sequencing/alignment artifact): ignore
            if gap <= allowed_gap_size {
                continue;
            }

            // Real splice junction
            out.push((a.end, b.start));
        }

        out
    }
}

/// A spliced read/query in genomic coordinates (BAM-independent).
///
/// Design:
/// - `chr_id` (usize) is the pre-mapped chromosome index used by the Index.
/// - `strand` is the read orientation (or Unknown).
/// - `blocks` are genomic blocks (0-based, half-open), usually exonic align blocks.
///
/// You can create it with unsorted blocks and then call `finalize()`
/// to sort and merge/clean them for stable matching.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SplicedRead {
    pub chr_id: usize,
    pub strand: Strand,
    pub blocks: RefBlocks,
    /// Splice junctions observed as CIGAR N, never inferred from coverage gaps.
    pub junctions: Vec<(u32, u32)>,
    finalized: bool,
}

impl SplicedRead {
    pub fn new(chr_id: usize, strand: Strand, blocks: Vec<RefBlock>) -> Self {
        Self {
            chr_id,
            strand,
            blocks: blocks.into(),
            junctions: Vec::new(),
            finalized: false,
        }
    }

    /// Sort blocks by start and merge overlaps/adjacent.
    ///
    /// This makes matching stable and guards against messy upstream block creation.
    pub fn finalize(&mut self) -> (u32, u32) {
        let span = self.blocks.finalize();
        self.finalized = true;
        span
    }

    /// Panics if not finalized (development-time safety).
    #[inline]
    pub fn assert_finalized(&self) {
        assert!(
            self.finalized,
            "SplicedRead must be finalized() before use in matching"
        );
    }

    /// Span of the read blocks (min start, max end).
    pub fn span(&self) -> Option<(u32, u32)> {
        if self.blocks.is_empty() {
            return None;
        }
        Some((
            self.blocks.first().unwrap().start,
            self.blocks.last().unwrap().end,
        ))
    }

    /// Junctions implied by the read blocks.
    pub fn junctions(&self) -> Vec<(u32, u32)> {
        RefBlocks::junctions_from_blocks(&self.blocks, 0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn collection_preserves_serialized_vec_and_interval_boundaries() {
        let blocks = RefBlocks::from(vec![(10, 20), (20, 30)]);
        let old = vec![RefBlock::new(10, 20), RefBlock::new(20, 30)];
        assert_eq!(bincode::serialize(&blocks).unwrap(), bincode::serialize(&old).unwrap());
        assert_eq!(bincode::deserialize::<RefBlocks>(&bincode::serialize(&old).unwrap()).unwrap(), blocks);
        assert_eq!(blocks.len(), 2);
    }

    #[test]
    fn merge_preserves_gaps_and_optional_touching_boundaries() {
        let blocks = [(10, 20), (12, 15), (20, 25), (30, 40)].map(RefBlock::from);
        assert_eq!(RefBlocks::merge_ordered(blocks, true), [(10, 25), (30, 40)].map(RefBlock::from));
        assert_eq!(RefBlocks::merge_ordered(blocks, false), [(10, 20), (20, 25), (30, 40)].map(RefBlock::from));
        let mut unsorted: RefBlocks = blocks.into_iter().rev().collect();
        assert_eq!(unsorted.finalize(), (10, 40));
        assert_eq!(unsorted.into_vec(), [(10, 25), (30, 40)].map(RefBlock::from));
        assert_eq!(RefBlocks::default().finalize(), (0, 0));
    }

    #[test]
    fn block_collection_lengths() {
        let a = [RefBlock::new(10, 20), RefBlock::new(0, 15)];
        let b = [RefBlock::new(12, 18), RefBlock::new(20, 25)];
        assert_eq!(RefBlocks::total_length(&a), 25);
        assert_eq!(RefBlocks::union_length(&a), 20);
        assert_eq!(RefBlocks::overlap_total(&a, &b), 9);
        assert_eq!(RefBlocks::overlap_total(&b, &a), 9);
        assert_eq!(RefBlocks::overlap_total(&a, &[]), 0);
        assert_eq!(RefBlocks::union_length(&[]), 0);
        assert_eq!(RefBlocks::overlap_total(&[RefBlock::new(0, 10)], &[RefBlock::new(10, 20)]), 0);
    }

    #[test]
    fn refblock_junctions() {
        let blocks = vec![
            RefBlock::new(10, 20),
            RefBlock::new(30, 40),
            RefBlock::new(50, 60),
        ];
        assert_eq!(
            RefBlocks::junctions_from_blocks(&blocks, 0),
            vec![(20, 30), (40, 50)]
        );
    }

    #[test]
    fn spliced_read_finalize_sorts_and_merges() {
        let mut sr = SplicedRead::new(
            1,
            Strand::Plus,
            vec![
                RefBlock::new(100, 120),
                RefBlock::new(110, 130), // overlap with first
                RefBlock::new(200, 210),
                RefBlock::new(210, 220), // adjacent
            ],
        );

        sr.finalize();
        assert_eq!(
            sr.blocks.to_vec(),
            vec![RefBlock::new(100, 130), RefBlock::new(200, 220)]
        );
        assert_eq!(sr.junctions(), vec![(130, 200)]);
        assert_eq!(sr.span(), Some((100, 220)));
    }
}
