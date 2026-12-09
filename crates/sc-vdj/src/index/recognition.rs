//! Bounded junction-oriented receptor admission filter, not a locus classifier.
use super::{Chain, SegmentKind, VdjSegment};
use degenerate_index::{BuildConfig, Builder, DegenerateIndex, EdgeConfig, EdgeDirection, Mask};
use onehot_dna::{OneHot, OneHotSequence};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeSet, HashMap};
const N: usize = 32;
const BUDGET: usize = 100;
const FLANK: usize = 64;
const EDGE: EdgeConfig = EdgeConfig {
    min_bases: 20,
    max_mismatches: 2,
    min_score: 112,
};

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize, Default)]
pub struct RecognitionStats {
    pub unique_windows: usize,
    pub candidate_masks: usize,
    pub covered_windows: usize,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RecognitionIndex {
    pub index: DegenerateIndex<N, EdgeDirection>,
    pub stats: RecognitionStats,
}
fn concrete(w: &[u8]) -> bool {
    w.iter().all(|b| matches!(*b, b'A' | b'C' | b'G' | b'T'))
}
fn flank(s: &VdjSegment) -> &[u8] {
    match s.kind {
        SegmentKind::V => &s.sequence[s.sequence.len().saturating_sub(FLANK)..],
        SegmentKind::J => &s.sequence[..s.sequence.len().min(FLANK)],
        _ => &[],
    }
}
impl RecognitionIndex {
    pub(super) fn build(segments: &[VdjSegment]) -> Self {
        let mut builder = Builder::<N, EdgeDirection>::new(BuildConfig {
            min_information_bits: 40.0,
            max_merge_positions: 12,
        });
        let mut unique = BTreeSet::new();
        for s in segments {
            let direction = match s.kind {
                SegmentKind::V => EdgeDirection::Prefix,
                SegmentKind::J => EdgeDirection::Suffix,
                _ => continue,
            };
            for w in flank(s).windows(N).filter(|w| concrete(w)) {
                let seq = OneHotSequence::from_bytes(w);
                if unique.insert((direction, seq.window::<N>(0).unwrap().bits())) {
                    builder.add(direction, &seq);
                }
            }
        }
        let candidates = builder.build();
        let mut stats = RecognitionStats::default();
        let mut selected = Vec::new();
        for direction in [EdgeDirection::Prefix, EdgeDirection::Suffix] {
            let masks = candidates
                .masks()
                .get(&direction)
                .map(Vec::as_slice)
                .unwrap_or(&[]);
            let queries: Vec<_> = unique
                .iter()
                .filter(|(d, _)| *d == direction)
                .map(|&(_, b)| OneHot::<N>::from_bits(b))
                .collect();
            let coverage: Vec<Vec<usize>> = masks
                .par_iter()
                .map(|m| {
                    queries
                        .iter()
                        .enumerate()
                        .filter_map(|(i, q)| m.edge(*q, direction, EDGE).is_some().then_some(i))
                        .collect()
                })
                .collect();
            let mut covered = vec![false; queries.len()];
            let mut chosen: Vec<Mask> = Vec::new();
            for _ in 0..BUDGET / 2 {
                let best = coverage
                    .iter()
                    .enumerate()
                    .map(|(i, c)| {
                        (
                            c.iter().filter(|&&j| !covered[j]).count(),
                            std::cmp::Reverse(i),
                        )
                    })
                    .max();
                let Some((gain, std::cmp::Reverse(i))) = best else {
                    break;
                };
                if gain == 0 {
                    break;
                }
                chosen.push(masks[i]);
                for &j in &coverage[i] {
                    covered[j] = true;
                }
            }
            stats.unique_windows += queries.len();
            stats.candidate_masks += masks.len();
            stats.covered_windows += covered.iter().filter(|&&x| x).count();
            eprintln!(
                "Recognition {direction:?}: {} masks, {}/{} windows covered",
                chosen.len(),
                covered.iter().filter(|&&x| x).count(),
                queries.len()
            );
            selected.push((direction, chosen));
        }
        Self {
            index: DegenerateIndex::from_labelled_masks(selected),
            stats,
        }
    }
    pub fn recognizes(&self, read: &[u8]) -> bool {
        self.index
            .first_edge(&OneHotSequence::from_bytes(read), EDGE)
            .is_some()
    }
    fn benchmark(&self, segments: &[VdjSegment], per_locus: usize, background: &[Vec<u8>]) {
        if background.is_empty() || per_locus == 0 {
            return;
        }
        let mut rng = Rng(1234567);
        println!("source\tedge\tretained\tmutations\tqueries\taccepted\tcorrect_direction\tboundary_within_3");
        for chain in Chain::ALL {
            for (kind, direction) in [
                (SegmentKind::V, EdgeDirection::Prefix),
                (SegmentKind::J, EdgeDirection::Suffix),
            ] {
                let refs: Vec<_> = segments
                    .iter()
                    .filter(|s| s.chain == chain && s.kind == kind && flank(s).len() >= N)
                    .collect();
                if refs.is_empty() {
                    continue;
                }
                for retained in [16, 20, 24, 28, 32] {
                    for mutations in [0, 2] {
                        let (mut n, mut accepted, mut correct, mut boundary) = (0, 0, 0, 0);
                        for _ in 0..per_locus {
                            let a = flank(refs[rng.pick(refs.len())]);
                            let trim = rng.pick((a.len() - retained + 1).min(9));
                            let start = if kind == SegmentKind::V {
                                a.len() - trim - retained
                            } else {
                                trim
                            };
                            let mut edge = a[start..start + retained].to_vec();
                            if !concrete(&edge) {
                                continue;
                            }
                            let mut positions = BTreeSet::new();
                            while positions.len() < mutations {
                                positions.insert(rng.pick(retained));
                            }
                            for i in positions {
                                edge[i] = b"ACGT"
                                    [(b"ACGT".iter().position(|&x| x == edge[i]).unwrap() + 1) % 4];
                            }
                            let noise = &background[rng.pick(background.len())][..N - retained];
                            let read = if direction == EdgeDirection::Prefix {
                                [edge.as_slice(), noise].concat()
                            } else {
                                [noise, edge.as_slice()].concat()
                            };
                            n += 1;
                            if let Some(hit) = self
                                .index
                                .first_edge(&OneHotSequence::from_bytes(&read), EDGE)
                            {
                                accepted += 1;
                                if hit.direction == direction && !hit.reverse {
                                    correct += 1;
                                    boundary += (hit.length.abs_diff(retained) <= 3) as usize;
                                }
                            }
                        }
                        println!("{chain}\t{direction:?}\t{retained}\t{mutations}\t{n}\t{accepted}\t{correct}\t{boundary}");
                    }
                }
            }
        }
    }
    pub(super) fn background(
        &self,
        genome: &HashMap<String, Vec<u8>>,
        segments: &[VdjSegment],
        count: usize,
        benchmark: usize,
    ) {
        let mut chromosomes: Vec<_> = genome.iter().filter(|(_, s)| s.len() >= 80).collect();
        chromosomes.sort_by_key(|(name, _)| name.as_str());
        let total: usize = chromosomes.iter().map(|(_, s)| s.len() - 79).sum();
        if total == 0 {
            return;
        }
        let mut samples = Vec::new();
        let started = std::time::Instant::now();
        let mut rng = Rng(987654321);
        let mut n = 0;
        let mut hits = 0;
        for _ in 0..count.saturating_mul(20) {
            if n == count {
                break;
            }
            let mut p = rng.pick(total);
            for (name, seq) in &chromosomes {
                let len = seq.len() - 79;
                if p >= len {
                    p -= len;
                    continue;
                }
                if !segments.iter().any(|s| {
                    &s.chromosome == *name && p < s.end as usize && p + 80 >= s.start as usize
                }) && concrete(&seq[p..p + 80])
                {
                    n += 1;
                    hits += self.recognizes(&seq[p..p + 80]) as usize;
                    if benchmark > 0 {
                        samples.push(seq[p..p + 80].to_vec());
                    }
                }
                break;
            }
        }
        eprintln!(
            "Recognition genomic background (80 bases): {hits}/{n} accepted in {:.3}s",
            started.elapsed().as_secs_f64()
        );
        self.benchmark(segments, benchmark, &samples);
    }
}
struct Rng(u64);
impl Rng {
    fn pick(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 % n as u64) as usize
    }
}
