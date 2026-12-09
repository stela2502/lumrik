//! Labelled, substitution-tolerant DNA recognition. No biological routing policy.
use onehot_dna::{OneHot, OneHotSequence};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
mod edge;
pub use edge::{EdgeConfig, EdgeDirection, EdgeHit};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct Mask(u128);

impl Mask {
    pub fn bits(self) -> u128 {
        self.0
    }
    pub fn union(self, other: Self) -> Self {
        Self(self.0 | other.0)
    }
    /// Number of incompatible positions, including unknown query bases.
    /// Collapse each intersecting nibble to one bit, even for IUPAC queries.
    pub fn mismatches<const N: usize>(self, query: OneHot<N>) -> u32 {
        assert!((1..=32).contains(&N));
        let x = self.0 & query.bits();
        let hits = (x | (x >> 1) | (x >> 2) | (x >> 3)) & 0x11111111111111111111111111111111u128;
        N as u32 - (hits & (u128::MAX >> (128 - 4 * N))).count_ones()
    }
    /// Uniform-background information in bits (not a calibrated specificity).
    pub fn information(self, n: usize) -> f64 {
        (0..n)
            .map(|i| {
                let k = ((self.0 >> (4 * i)) & 15).count_ones();
                2.0 - (k.max(1) as f64).log2()
            })
            .sum()
    }
}

#[derive(Debug, Clone, Copy)]
pub struct BuildConfig {
    pub min_information_bits: f64,
    /// Maximum positions changed when merging two masks.
    pub max_merge_positions: u32,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(bound(deserialize = "L: Ord + Deserialize<'de>"))]
pub struct DegenerateIndex<const N: usize, L> {
    window_length: usize,
    masks: BTreeMap<L, Vec<Mask>>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Hit {
    pub mismatches: u32,
    pub offset: usize,
    pub reverse: bool,
}

pub struct Builder<const N: usize, L> {
    windows: BTreeMap<L, BTreeSet<u128>>,
    config: BuildConfig,
}

impl<const N: usize, L: Ord> Builder<N, L> {
    pub fn new(config: BuildConfig) -> Self {
        assert!((1..=32).contains(&N));
        assert!(config.min_information_bits.is_finite());
        assert!((0.0..=2.0 * N as f64).contains(&config.min_information_bits));
        Self {
            windows: BTreeMap::new(),
            config,
        }
    }
    /// All overlapping reference windows. Skip low-information/empty masks.
    pub fn add(&mut self, label: L, sequence: &OneHotSequence) {
        let windows = self.windows.entry(label).or_default();
        if sequence.len() < N {
            return;
        }
        for start in 0..=sequence.len() - N {
            let bits = sequence.window::<N>(start).unwrap().bits();
            if (0..N).any(|i| (bits >> (4 * i)) & 15 == 0) {
                continue;
            }
            if Mask(bits).information(N) >= self.config.min_information_bits {
                windows.insert(bits);
            }
        }
    }
    /// Deterministic greedy compression, independently for each label.
    /// Every retained input window remains covered by its resulting mask.
    pub fn build(self) -> DegenerateIndex<N, L> {
        let mut result = BTreeMap::new();
        for (label, windows) in self.windows {
            let mut masks: Vec<Mask> = Vec::new();
            for bits in windows {
                let incoming = Mask(bits);
                let mut best: Option<(usize, f64, Mask)> = None;
                for (i, &existing) in masks.iter().enumerate() {
                    let union = existing.union(incoming);
                    let x = existing.0 ^ incoming.0;
                    let changed = ((x | x >> 1 | x >> 2 | x >> 3)
                        & 0x11111111111111111111111111111111u128)
                        .count_ones();
                    if changed > self.config.max_merge_positions {
                        continue;
                    }
                    let info = union.information(N);
                    if info < self.config.min_information_bits {
                        continue;
                    }
                    let loss = existing.information(N) - info;
                    if best.as_ref().map_or(true, |(_, old, _)| loss < *old) {
                        best = Some((i, loss, union));
                    }
                }
                if let Some((i, _, union)) = best {
                    masks[i] = union;
                } else {
                    masks.push(incoming);
                }
            }
            result.insert(label, masks);
        }
        DegenerateIndex {
            window_length: N,
            masks: result,
        }
    }
}

impl<const N: usize, L: Ord + Clone> DegenerateIndex<N, L> {
    pub fn from_labelled_masks(masks: impl IntoIterator<Item = (L, Vec<Mask>)>) -> Self {
        Self {
            window_length: N,
            masks: masks.into_iter().collect(),
        }
    }
    /// Retain the supplied masks in priority order, for a single label.
    pub fn from_masks(label: L, masks: Vec<Mask>) -> Self {
        Self {
            window_length: N,
            masks: BTreeMap::from([(label, masks)]),
        }
    }
    /// Stop at the first acceptable window/mask pair.
    pub fn recognizes(&self, read: &OneHotSequence, max_mismatches: u32) -> bool {
        if read.len() < N {
            return false;
        }
        for offset in 0..=read.len() - N {
            let mut bits = read.window::<N>(offset).unwrap().bits();
            for i in 0..N {
                if ((bits >> (4 * i)) & 15).count_ones() != 1 {
                    bits &= !(15u128 << (4 * i));
                }
            }
            let q = OneHot::<N>::from_bits(bits);
            let rev = q.reverse_complement();
            if self
                .masks
                .values()
                .flatten()
                .any(|m| m.mismatches(q) <= max_mismatches || m.mismatches(rev) <= max_mismatches)
            {
                return true;
            }
        }
        false
    }
    pub fn masks(&self) -> &BTreeMap<L, Vec<Mask>> {
        &self.masks
    }
    pub fn mask_count(&self) -> usize {
        self.masks.values().map(Vec::len).sum()
    }
    /// Best hit per label, on either strand. Query ambiguity is treated as
    /// unknown rather than positive evidence. Offsets refer to the input read.
    pub fn find_matches(&self, read: &OneHotSequence, max_mismatches: u32) -> BTreeMap<L, Hit> {
        assert!((1..=32).contains(&N) && self.window_length == N);
        assert!(max_mismatches < N as u32);
        let mut hits: BTreeMap<L, Hit> = BTreeMap::new();
        if read.len() < N {
            return hits;
        }
        for offset in 0..=read.len() - N {
            let mut bits = read.window::<N>(offset).unwrap().bits();
            for i in 0..N {
                if ((bits >> (4 * i)) & 15).count_ones() != 1 {
                    bits &= !(15u128 << (4 * i));
                }
            }
            let forward = OneHot::<N>::from_bits(bits);
            for (reverse, query) in [(false, forward), (true, forward.reverse_complement())] {
                for (label, masks) in &self.masks {
                    if hits.get(label).is_some_and(|h| h.mismatches == 0) {
                        continue;
                    }
                    for mask in masks {
                        let mismatches = mask.mismatches(query);
                        if mismatches <= max_mismatches
                            && hits.get(label).map_or(true, |h| mismatches < h.mismatches)
                        {
                            hits.insert(
                                label.clone(),
                                Hit {
                                    mismatches,
                                    offset,
                                    reverse,
                                },
                            );
                            if mismatches == 0 {
                                break;
                            }
                        }
                    }
                }
            }
        }
        hits
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn seq(s: &str) -> OneHotSequence {
        OneHotSequence::from_bytes(s.as_bytes())
    }
    #[test]
    fn compression_and_matching() {
        let mut b = Builder::<8, u8>::new(BuildConfig {
            min_information_bits: 14.0,
            max_merge_positions: 2,
        });
        b.add(1, &seq("AACCGGTT"));
        b.add(1, &seq("AGCCGGTT"));
        b.add(2, &seq("CCCCCCCC"));
        let idx = b.build();
        assert_eq!(idx.mask_count(), 2);
        for s in ["AACCGGTT", "AGCCGGTT"] {
            assert_eq!(idx.find_matches(&seq(s), 0)[&1].mismatches, 0);
        }
        assert_eq!(idx.find_matches(&seq("AGCCGGTA"), 1)[&1].mismatches, 1);
        assert!(idx.find_matches(&seq("NNNNNNNN"), 2).is_empty());
        assert!(idx.find_matches(&seq("AGC"), 2).is_empty());
        let bytes = bincode::serialize(&idx).unwrap();
        let decoded: DegenerateIndex<8, u8> = bincode::deserialize(&bytes).unwrap();
        assert_eq!(idx, decoded);
    }
    #[test]
    fn reverse_and_information_limit() {
        let mut b = Builder::<8, u8>::new(BuildConfig {
            min_information_bits: 16.0,
            max_merge_positions: 8,
        });
        b.add(1, &seq("AAAACCCC"));
        b.add(1, &seq("AAAAGCCC"));
        let idx = b.build();
        assert_eq!(idx.mask_count(), 2);
        let hits = idx.find_matches(&seq("TGGGGTTTT"), 0);
        assert_eq!(
            hits[&1],
            Hit {
                mismatches: 0,
                offset: 1,
                reverse: true
            }
        );
    }
    #[test]
    fn full_width_and_ambiguity() {
        let mask = Mask(u128::MAX);
        assert_eq!(mask.mismatches(OneHot::<32>::from_bits(u128::MAX)), 0);
        assert_eq!(mask.mismatches(OneHot::<32>::from_bits(0)), 32);
    }
}
