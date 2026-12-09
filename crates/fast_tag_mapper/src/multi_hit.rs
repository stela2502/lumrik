//! Exact seed candidate retrieval for homologous reference collections.
//! Unlike full-feature alignment, partial query sequences are sufficient.
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap};

pub type CandidateSetId = u32;
pub type ReferenceId = u64;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CandidateHit {
    pub reference_id: ReferenceId,
    pub seed_hits: usize,
}

/// Build-time index. Repeated seeds within one reference are deduplicated.
#[derive(Debug)]
pub struct MultiHitBuilder {
    k: usize,
    seeds: BTreeMap<u64, BTreeSet<ReferenceId>>,
}

/// Immutable index. Candidate-set IDs are local to this index and survive
/// serialization. Rebuilding an index may assign different IDs.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MultiHitMapper {
    k: usize,
    seeds: BTreeMap<u64, CandidateSetId>,
    candidate_sets: Vec<Vec<ReferenceId>>,
}

impl MultiHitBuilder {
    pub fn new(k: usize) -> anyhow::Result<Self> {
        anyhow::ensure!((1..=32).contains(&k), "seed length must be 1..=32");
        Ok(Self {
            k,
            seeds: BTreeMap::new(),
        })
    }

    pub fn add_reference(&mut self, id: ReferenceId, sequence: &[u8]) {
        for seed in seeds(sequence, self.k) {
            self.seeds.entry(seed).or_default().insert(id);
        }
    }

    pub fn build(self) -> MultiHitMapper {
        let mut interned = HashMap::<Vec<ReferenceId>, CandidateSetId>::new();
        let mut candidate_sets = Vec::new();
        let mut index = BTreeMap::new();
        for (seed, ids) in self.seeds {
            let ids: Vec<_> = ids.into_iter().collect();
            let set_id = *interned.entry(ids.clone()).or_insert_with(|| {
                let id = u32::try_from(candidate_sets.len()).expect("too many candidate sets");
                candidate_sets.push(ids);
                id
            });
            index.insert(seed, set_id);
        }
        MultiHitMapper {
            k: self.k,
            seeds: index,
            candidate_sets,
        }
    }
}

impl MultiHitMapper {
    pub fn seed_len(&self) -> usize {
        self.k
    }
    pub fn seed_count(&self) -> usize {
        self.seeds.len()
    }
    pub fn candidate_set_count(&self) -> usize {
        self.candidate_sets.len()
    }

    pub fn candidate_set(&self, id: CandidateSetId) -> Option<&[ReferenceId]> {
        self.candidate_sets.get(id as usize).map(Vec::as_slice)
    }

    /// Canonical two-bit seeds, A=0 C=1 G=2 T=3, first base in high bits.
    /// Both strands are represented by the smaller of forward and reverse.
    pub fn indexed_seeds(&self) -> impl Iterator<Item = (u64, CandidateSetId)> + '_ {
        self.seeds.iter().map(|(&seed, &id)| (seed, id))
    }

    /// Return the number of distinct query seeds supporting each candidate set.
    pub fn matching_sets(&self, query: &[u8]) -> BTreeMap<CandidateSetId, usize> {
        let mut seen = BTreeSet::new();
        let mut counts = BTreeMap::new();
        for seed in seeds(query, self.k) {
            if seen.insert(seed) {
                if let Some(&id) = self.seeds.get(&seed) {
                    *counts.entry(id).or_insert(0) += 1;
                }
            }
        }
        counts
    }

    /// Rank all candidates, preserving ties. Counts are evidence, not alignment
    /// scores or probabilities. Repeated query seeds do not inflate support.
    pub fn candidates(&self, query: &[u8]) -> Vec<CandidateHit> {
        let mut votes = HashMap::<ReferenceId, usize>::new();
        for (set_id, count) in self.matching_sets(query) {
            for &id in &self.candidate_sets[set_id as usize] {
                *votes.entry(id).or_default() += count;
            }
        }
        let mut hits: Vec<_> = votes
            .into_iter()
            .map(|(reference_id, seed_hits)| CandidateHit {
                reference_id,
                seed_hits,
            })
            .collect();
        hits.sort_unstable_by(|a, b| {
            b.seed_hits
                .cmp(&a.seed_hits)
                .then_with(|| a.reference_id.cmp(&b.reference_id))
        });
        hits
    }
}

/// Rolling canonical exact seeds. Ambiguous bases break a window.
fn seeds(sequence: &[u8], k: usize) -> impl Iterator<Item = u64> + '_ {
    let mask = u64::MAX >> (64 - 2 * k);
    let shift = 2 * (k - 1);
    let (mut forward, mut reverse, mut valid) = (0u64, 0u64, 0usize);
    sequence.iter().filter_map(move |base| {
        let code = match base.to_ascii_uppercase() {
            b'A' => 0u64,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => {
                forward = 0;
                reverse = 0;
                valid = 0;
                return None;
            }
        };
        forward = ((forward << 2) | code) & mask;
        reverse = (reverse >> 2) | ((3 - code) << shift);
        valid = (valid + 1).min(k);
        (valid == k).then_some(forward.min(reverse))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shared_seeds_and_partial_queries() {
        let mut b = MultiHitBuilder::new(4).unwrap();
        b.add_reference(10, b"AAAACCCCGGGG");
        b.add_reference(20, b"AAAACCCCTATA");
        let m = b.build();
        assert_eq!(
            m.candidates(b"AAAACCCC"),
            vec![
                CandidateHit {
                    reference_id: 10,
                    seed_hits: 5
                },
                CandidateHit {
                    reference_id: 20,
                    seed_hits: 5
                },
            ]
        );
        assert_eq!(m.candidates(b"AAAACCCCTATA")[0].reference_id, 20);
        assert_eq!(m.candidates(b"GGGGTTTT"), m.candidates(b"AAAACCCC"));
        assert!(m.candidates(b"NNNAAA").is_empty());
        assert!(m.candidate_set_count() < m.seed_count());
    }

    #[test]
    fn repeated_seeds_do_not_inflate_votes() {
        let mut b = MultiHitBuilder::new(4).unwrap();
        b.add_reference(1, b"AAAAAAAA");
        b.add_reference(1, b"AAAA");
        assert_eq!(b.build().candidates(b"AAAAAAAAAAAA")[0].seed_hits, 1);
    }

    #[test]
    fn full_width_and_invalid_lengths() {
        assert!(MultiHitBuilder::new(0).is_err());
        assert!(MultiHitBuilder::new(33).is_err());
        let mut b = MultiHitBuilder::new(32).unwrap();
        b.add_reference(42, &[b'T'; 32]);
        let m = b.build();
        assert_eq!(m.candidates(&[b'A'; 32])[0].reference_id, 42);
        assert!(m.candidates(&[b'A'; 31]).is_empty());
    }
}
