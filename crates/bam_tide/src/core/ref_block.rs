//ref_block.rs

use gtf_splice_index::RefBlocks;
use rust_htslib::bam::Record;
use rust_htslib::bam::record::Cigar;

use gtf_splice_index::RefBlock;

/// Convert a BAM record into reference-covered blocks using its CIGAR string.
///
/// - Only reference-consuming *and* coverage-producing ops (M, =, X) create blocks.
/// - Ops that consume reference but do not represent coverage (D, N) advance the reference
///   without emitting blocks.
/// - Other ops (I, S, H, P) do not consume reference and do not emit blocks.
/// - Output blocks are 0-based, half-open and adjacent blocks are merged.
///
/// This function assumes the record is mapped; callers should filter unmapped reads beforehand.
pub trait BamReferenceBlocks { fn record_to_blocks(&self) -> Vec<RefBlock>; }
impl BamReferenceBlocks for Record {
fn record_to_blocks(&self) -> Vec<RefBlock> {
    let pos0 = self.pos();
    if pos0 < 0 {
        return Vec::new();
    }

    let mut ref_pos: u64 = pos0 as u64;
    let cigar = self.cigar();
    RefBlocks::merge_ordered(cigar.iter().filter_map(|op| {
        match *op {
            Cigar::Match(len) | Cigar::Equal(len) | Cigar::Diff(len) if len > 0 => {
                let start = ref_pos;
                ref_pos += u64::from(len);
                // Preserve the existing coordinate clipping and checked construction.
                Some(RefBlock::from((start.min(u64::from(u32::MAX)) as u32,
                    ref_pos.min(u64::from(u32::MAX)) as u32)))
            }
            Cigar::Del(len) | Cigar::RefSkip(len) => {
                ref_pos += u64::from(len);
                None
            }
            _ => None,
        }
    }), true)
}
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::Record;
    use rust_htslib::bam::record::{Cigar, CigarString};

    fn fake_record(pos: i64, cigar: CigarString) -> Record {
        let mut rec = Record::new();
        rec.set_pos(pos);
        rec.set_cigar(Some(&cigar));
        rec
    }

    #[test]
    fn test_simple_match() {
        let rec = fake_record(100, CigarString(vec![Cigar::Match(10)]));
        let blocks = rec.record_to_blocks();
        assert_eq!(
            blocks,
            vec![RefBlock {
                start: 100,
                end: 110
            }]
        );
    }

    #[test]
    fn test_splice() {
        let rec = fake_record(
            100,
            CigarString(vec![Cigar::Match(5), Cigar::RefSkip(10), Cigar::Match(5)]),
        );
        let blocks = rec.record_to_blocks();
        assert_eq!(
            blocks,
            vec![
                RefBlock {
                    start: 100,
                    end: 105
                },
                RefBlock {
                    start: 115,
                    end: 120
                }
            ]
        );
    }

    /// Helper: build a BAM record with given position and CIGAR
    fn make_record(pos: i64, cigar: Vec<Cigar>) -> Record {
        let mut rec = Record::new();
        rec.set_pos(pos);
        rec.set_cigar(Some(&CigarString(cigar)));
        rec
    }

    #[test]
    fn test_deletion_splits_blocks() {
        // CIGAR: 56M1D35M
        let rec = make_record(
            108_996,
            vec![Cigar::Match(56), Cigar::Del(1), Cigar::Match(35)],
        );

        let blocks = rec.record_to_blocks();

        // Deletion creates a gap in coverage
        assert_eq!(blocks.len(), 2);

        assert_eq!(blocks[0].start, 108_996);
        assert_eq!(blocks[0].end, 109_052);

        assert_eq!(blocks[1].start, 109_053);
        assert_eq!(blocks[1].end, 109_088);
    }
    #[test]
    fn test_split_blocks_across_splice() {
        // CIGAR: 50M1000N50M
        // Expected: two blocks
        let rec = make_record(
            1_000,
            vec![Cigar::Match(50), Cigar::RefSkip(1000), Cigar::Match(50)],
        );

        let blocks = rec.record_to_blocks();

        assert_eq!(blocks.len(), 2, "Splice should split blocks");

        assert_eq!(blocks[0].start, 1_000);
        assert_eq!(blocks[0].end, 1_050);

        assert_eq!(blocks[1].start, 2_050);
        assert_eq!(blocks[1].end, 2_100);
    }
}
