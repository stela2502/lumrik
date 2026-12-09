//! Directional, substitution-tolerant edge recognition.
use super::{DegenerateIndex, Mask};
use onehot_dna::{OneHot, OneHotSequence};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum EdgeDirection {
    Prefix,
    Suffix,
}
#[derive(Debug, Clone, Copy)]
pub struct EdgeConfig {
    pub min_bases: usize,
    pub max_mismatches: u32,
    /// Minimum score in quarter-bit units; mismatches cost 12 units.
    pub min_score: i32,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EdgeHit {
    pub direction: EdgeDirection,
    pub length: usize,
    pub mismatches: u32,
    pub score: i32,
    pub offset: usize,
    pub reverse: bool,
}
impl Mask {
    /// Positions are in sequence order, starting at the low nibble.
    pub fn edge<const N: usize>(
        self,
        query: OneHot<N>,
        direction: EdgeDirection,
        cfg: EdgeConfig,
    ) -> Option<EdgeHit> {
        if cfg.min_bases == 0 || cfg.min_bases > N || N > 32 {
            return None;
        }
        let x = self.bits() & query.bits();
        let hits = (x | x >> 1 | x >> 2 | x >> 3) & 0x11111111111111111111111111111111u128;
        let region = |len: usize| {
            let low = u128::MAX >> (128 - 4 * len);
            if direction == EdgeDirection::Prefix {
                low
            } else {
                low << (4 * (N - len))
            }
        };
        // Reject before inspecting degeneracy or individual positions.
        if cfg.min_bases as u32 - (hits & region(cfg.min_bases)).count_ones() > cfg.max_mismatches {
            return None;
        }
        let mut best: Option<EdgeHit> = None;
        let mut score = 0;
        let mut mismatches = 0;
        for i in 0..N {
            let pos = if direction == EdgeDirection::Prefix {
                i
            } else {
                N - 1 - i
            };
            if hits & (1u128 << (4 * pos)) != 0 {
                // Conservative quarter-bit approximation of log2(4/k).
                score += match ((self.bits() >> (4 * pos)) & 15).count_ones() {
                    1 => 8,
                    2 => 4,
                    3 => 1,
                    _ => 0,
                };
            } else {
                mismatches += 1;
                score -= 12;
            }
            if mismatches > cfg.max_mismatches {
                break;
            }
            if i + 1 >= cfg.min_bases
                && score >= cfg.min_score
                && best.as_ref().map_or(true, |h| score >= h.score)
            {
                best = Some(EdgeHit {
                    direction,
                    length: i + 1,
                    mismatches,
                    score,
                    offset: 0,
                    reverse: false,
                });
            }
        }
        best
    }
}
impl<const N: usize> DegenerateIndex<N, EdgeDirection> {
    /// First convincing edge, not a global best alignment. Ambiguous query bases
    /// are zeroed once as they enter the rolling window.
    pub fn first_edge(&self, read: &OneHotSequence, cfg: EdgeConfig) -> Option<EdgeHit> {
        if N == 0 || N > 32 || read.len() < N {
            return None;
        }
        let base = |i| {
            let b = read.mask_at(i).unwrap_or(0) as u128;
            if b.count_ones() == 1 {
                b
            } else {
                0
            }
        };
        let mut bits = (0..N).fold(0u128, |x, i| x | (base(i) << (4 * i)));
        for offset in 0..=read.len() - N {
            let q = OneHot::<N>::from_bits(bits);
            for (reverse, query) in [(false, q), (true, q.reverse_complement())] {
                for (&direction, masks) in self.masks() {
                    for mask in masks {
                        if let Some(mut hit) = mask.edge(query, direction, cfg) {
                            hit.offset = offset;
                            hit.reverse = reverse;
                            return Some(hit);
                        }
                    }
                }
            }
            if offset + N < read.len() {
                bits = (bits >> 4) | (base(offset + N) << (4 * (N - 1)));
            }
        }
        None
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    fn q(s: &str) -> OneHot<32> {
        OneHotSequence::from_bytes(s.as_bytes())
            .window::<32>(0)
            .unwrap()
    }
    #[test]
    fn directional_edges_and_noise() {
        let reference = q("ACGTACGTACGTACGTACGTACGTACGTACGT");
        let mask = Mask(reference.bits());
        let cfg = EdgeConfig {
            min_bases: 20,
            max_mismatches: 2,
            min_score: 112,
        };
        let v = q("ACGTACGTACGTACGTACGTACGTCCCCCCCC");
        let j = q("CCCCCCCCACGTACGTACGTACGTACGTACGT");
        assert_eq!(mask.edge(v, EdgeDirection::Prefix, cfg).unwrap().length, 24);
        assert_eq!(mask.edge(j, EdgeDirection::Suffix, cfg).unwrap().length, 24);
        assert!(mask.edge(v, EdgeDirection::Suffix, cfg).is_none());
        assert!(mask
            .edge(
                q("CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC"),
                EdgeDirection::Prefix,
                cfg
            )
            .is_none());
        assert!(Mask(u128::MAX)
            .edge(reference, EdgeDirection::Prefix, cfg)
            .is_none());
        let idx = DegenerateIndex::<32, _>::from_masks(EdgeDirection::Prefix, vec![mask]);
        let reverse = OneHotSequence::from_bytes(b"GGGGGGGGACGTACGTACGTACGTACGTACGT");
        assert!(idx.first_edge(&reverse, cfg).unwrap().reverse);
    }
}
