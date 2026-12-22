//! Receptor-family data model.
//!
//! This module owns biological collection, alignment validation, outlier
//! HC membership validation and LC clone splitting. Reassignment of rejected
//! cells is deliberately owned by the outer analysis/orchestration layer. Plotting consumes the frozen
//! result; it does not decide family membership or recompute mutation depths.

use crate::ReferenceModels;
use onehot_dna::OneHotSequence;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use anyhow::{Context, bail};
use sc_vdj::RecombinationId;
use std::str::FromStr;

/// Independent biological receptor systems, shared by selection and family logic.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum ReceptorSystem { Bcr, TcrAb, TcrGd }
impl ReceptorSystem {
    pub fn from_chain(chain: &str) -> Option<Self> {
        match chain { "IGH" | "IGK" | "IGL" => Some(Self::Bcr),
            "TRA" | "TRB" => Some(Self::TcrAb), "TRG" | "TRD" => Some(Self::TcrGd), _ => None }
    }
    pub fn is_primary(chain: &str) -> bool { matches!(chain, "IGH" | "TRB" | "TRD") }
    pub fn is_secondary(chain: &str) -> bool { matches!(chain, "IGK" | "IGL" | "TRA" | "TRG") }
    pub fn directory(self) -> &'static str { match self { Self::Bcr => "BCR", Self::TcrAb => "TCR_ab", Self::TcrGd => "TCR_gd" } }
}

#[derive(Debug, Clone)]
pub struct Receptor {
    pub id: String,
    pub chain: String,
    pub v: String,
    pub d: String,
    pub j: String,
    pub c: String,
    pub cdr3_nt: String,
    pub naive: String,
    pub observed: String,
    /// Number of raw sc-vdj reconstructions collapsed into this selected receptor.
    pub alternative_reconstructions: usize,
    /// Read-level support for this receptor reconstruction. Used only to guard
    /// provisional V registration against single-read accidents.
    pub evidence_reads: usize,
    /// UMI support reported by sc-vdj for this receptor reconstruction.
    pub support_umis: usize,
}

#[derive(Debug, Clone)]
pub struct CellReceptor {
    pub cell_id: String,
    pub hc: Receptor,
    /// Productive light-chain receptor observations for this cell. Their clone
    /// membership is owned entirely by the finalized HC Family.
    pub lc: Vec<Receptor>,
}

#[derive(Debug, Clone, Copy)]
pub struct FamilyConfig {
    pub max_cdr3_distance: usize,
    /// Permissive first-pass alignment identity. Failure ejects the cell.
    pub min_alignment_identity: f64,
    /// Hard identity required when an ejected cell tries another family/clone.
    pub hard_alignment_identity: f64,
    /// Robust mutation outlier fence: median + max(min_extra, MAD * multiplier).
    pub mutation_mad_multiplier: usize,
    pub mutation_min_extra: usize,
}

impl Default for FamilyConfig {
    fn default() -> Self {
        Self {
            max_cdr3_distance: 3,
            min_alignment_identity: 0.50,
            hard_alignment_identity: 0.75,
            mutation_mad_multiplier: 4,
            mutation_min_extra: 6,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IndelEvent {
    pub naive_pos: usize,
    pub inserted: bool,
    pub len: usize,
}

#[derive(Debug, Clone)]
pub struct MutationMeasurement {
    pub substitutions: usize,
    /// Reference coordinates of substitutions within the mutually observed span.
    pub substitution_positions: Vec<usize>,
    pub indels: Vec<IndelEvent>,
    pub informative_pairs: usize,
    pub matching_pairs: usize,
    pub identity: f64,
}

impl MutationMeasurement {
    pub fn mutation_events(&self) -> usize {
        self.substitutions + self.indels.len()
    }
}

#[derive(Debug, Clone)]
pub struct SharedHcMutationReport {
    pub family: String,
    pub cells: usize,
    pub lc_clusters: usize,
    pub lc_clusters_evaluable: usize,
    pub hc_mutation_min: Option<usize>,
    pub hc_mutation_mean: Option<f64>,
    pub hc_mutation_max: Option<usize>,
    /// HC substitution positions observed in every cell of every evaluable LC cluster.
    /// This deliberately ignores indels for the first empirical landscape.
    pub shared_substitution_positions: Vec<usize>,
}

impl SharedHcMutationReport {
    pub fn shared_substitutions(&self) -> usize {
        self.shared_substitution_positions.len()
    }
}

#[derive(Debug, Clone)]
pub struct AlignedCell {
    pub cell: CellReceptor,
    pub hc_mutations: MutationMeasurement,
}

#[derive(Debug, Clone)]
pub struct LightMember {
    pub cell: String,
    pub receptor: Receptor,
    pub mutations: MutationMeasurement,
}

#[derive(Debug, Clone)]
pub struct LightClone {
    pub name: String,
    pub root: Receptor,
    pub members: Vec<LightMember>,
}

#[derive(Debug, Clone)]
pub struct Family {
    pub name: String,
    pub root: Receptor,
    candidates: Vec<CellReceptor>,
    pub members: Vec<AlignedCell>,
    pub light_clones: Vec<LightClone>,
    pub max_hc_mutations: Option<usize>,
}

impl Family {
    pub fn new(name: impl Into<String>, seed: CellReceptor) -> Self {
        let root = seed.hc.clone();
        Self {
            name: name.into(),
            root,
            candidates: vec![seed],
            members: Vec::new(),
            light_clones: Vec::new(),
            max_hc_mutations: None,
        }
    }

    /// Initial collection is deliberately structural only. No NW decision is
    /// allowed here. Complete-link CDR3 compatibility is checked against every
    /// cell already collected in this provisional family.
    pub fn add_candidate(
        &mut self,
        cell: CellReceptor,
        cfg: &FamilyConfig,
    ) -> Result<(), CellReceptor> {
        if !self.root.same_hc_labels(&cell.hc)
            || self
                .candidates
                .iter()
                .any(|x| MutationMeasurement::edit_distance(&x.hc.cdr3_nt, &cell.hc.cdr3_nt) > cfg.max_cdr3_distance)
        {
            return Err(cell);
        }
        self.candidates.push(cell);
        Ok(())
    }

    /// Align all provisional members to this family's model, report mutation
    /// depths, and eject alignment failures plus robust mutation-count outliers.
    /// The surviving member set is frozen until explicit reassignment.
    pub fn align(&mut self, cfg: &FamilyConfig, novel_v: &ReferenceModels) -> Vec<CellReceptor> {
        let candidates = std::mem::take(&mut self.candidates);
        let mut measured = Vec::new();
        let mut ejected = Vec::new();
        for cell in candidates {
            match MutationMeasurement::align_fragment(&novel_v.effective_naive(&cell.hc), &cell.hc.observed) {
                Some(m) if m.identity >= cfg.min_alignment_identity => measured.push((cell, m)),
                Some(_) | None => ejected.push(cell),
            }
        }
        let depths: Vec<usize> = measured.iter().map(|(_, m)| m.mutation_events()).collect();
        let cutoff = Family::robust_upper_cutoff(&depths, cfg);
        self.members.clear();
        for (cell, m) in measured {
            if cutoff.is_some_and(|c| m.mutation_events() > c) {
                ejected.push(cell);
            } else {
                self.members.push(AlignedCell {
                    cell,
                    hc_mutations: m,
                });
            }
        }
        self.max_hc_mutations = self
            .members
            .iter()
            .map(|x| x.hc_mutations.mutation_events())
            .max();
        ejected
    }

    /// Second-pass admission for an ejected HC. Structural HC labels must fit;
    /// then the cell is aligned directly into this family's alignment model and
    /// must pass the hard alignment gate. CDR3 is not used as a second rescue
    /// veto: the alignment model is the final arbiter on reassignment.
    pub fn try_integrate(
        &mut self,
        cell: CellReceptor,
        cfg: &FamilyConfig,
        novel_v: &ReferenceModels,
    ) -> Result<(), CellReceptor> {
        if !self.root.same_hc_labels(&cell.hc) {
            return Err(cell);
        }
        let Some(m) = MutationMeasurement::align_fragment(&novel_v.effective_naive(&cell.hc), &cell.hc.observed) else {
            return Err(cell);
        };
        if m.identity < cfg.hard_alignment_identity {
            return Err(cell);
        }
        if let Some(cutoff) = Family::robust_upper_cutoff(
            &self
                .members
                .iter()
                .map(|x| x.hc_mutations.mutation_events())
                .collect::<Vec<_>>(),
            cfg,
        ) {
            if m.mutation_events() > cutoff {
                return Err(cell);
            }
        }
        self.members.push(AlignedCell {
            cell,
            hc_mutations: m,
        });
        self.max_hc_mutations = self
            .members
            .iter()
            .map(|x| x.hc_mutations.mutation_events())
            .max();
        Ok(())
    }

    /// Split light chains only after HC membership is final.
    ///
    /// LC clone membership is evaluated against the candidate clone's naive
    /// root sequence, not against the receptor's own naive reconstruction.
    /// That makes the alignment informative for clone assignment: a receptor
    /// can fit one LC root well and another poorly even when both share V/J.
    /// After the first structural pass, mutation-count outliers are removed
    /// from their current clone and tried against every other compatible LC
    /// clone in this HC family. A receptor that fits none becomes a new root.
    pub fn split_light_chains(&mut self, cfg: &FamilyConfig, novel_v: &ReferenceModels) {
        self.light_clones.clear();
        let mut pending: Vec<(String, Receptor)> = self
            .members
            .iter()
            .flat_map(|m| {
                m.cell
                    .lc
                    .iter()
                    .filter(|lc| ReceptorSystem::is_secondary(&lc.chain) && ReceptorSystem::from_chain(&lc.chain) == ReceptorSystem::from_chain(&m.cell.hc.chain))
                    .cloned()
                    .map(|lc| (m.cell.cell_id.clone(), lc))
            })
            .collect();
        pending.sort_by(|a, b| {
            (&a.1.chain, &a.1.v, &a.1.j, &a.1.cdr3_nt, &a.0).cmp(&(
                &b.1.chain,
                &b.1.v,
                &b.1.j,
                &b.1.cdr3_nt,
                &b.0,
            ))
        });

        // First collection is observation-driven. A bad/missing genomic V must
        // not prevent mutually compatible receptor observations from meeting.
        for (cell, receptor) in pending {
            if let Some((i, _membership)) = Family::best_light_clone(
                &self.light_clones,
                &receptor,
                cfg,
                None,
                false,
                true,
                novel_v,
            ) {
                self.light_clones[i].add_member(cell, receptor, novel_v);
            } else {
                self.light_clones
                    .push(LightClone::new(cell, receptor, novel_v));
            }
        }

        self.redistribute_lc_outliers(cfg, novel_v);
    }

    /// Remove mutation-depth outliers from their current LC clone and give
    /// every ejected receptor a genuine second chance against the other LC
    /// roots in the same finalized HC family. The target clone must satisfy
    /// the structural V/J/CDR3 gate, the hard identity gate, and its existing
    /// mutation-depth distribution. If no existing clone explains the receptor,
    /// it seeds a new LC clone rather than being discarded.
    fn redistribute_lc_outliers(&mut self, cfg: &FamilyConfig, novel_v: &ReferenceModels) {
        let mut ejected: Vec<(String, LightMember)> = Vec::new();
        for clone in &mut self.light_clones {
            let depths: Vec<usize> = clone
                .members
                .iter()
                .map(|x| x.mutations.mutation_events())
                .collect();
            let cutoff = Family::robust_upper_cutoff(&depths, cfg);
            let Some(cutoff) = cutoff else {
                continue;
            };

            let source = clone.name.clone();
            let mut keep = Vec::new();
            for member in std::mem::take(&mut clone.members) {
                if member.mutations.mutation_events() > cutoff {
                    ejected.push((source.clone(), member));
                } else {
                    keep.push(member);
                }
            }
            clone.members = keep;
        }
        self.light_clones.retain(|clone| !clone.members.is_empty());

        // Hardest cases first. This prevents an easy low-mutation receptor from
        // broadening a target clone's robust cutoff before a difficult receptor
        // is evaluated against it.
        ejected.sort_by(|a, b| {
            b.1.mutations
                .mutation_events()
                .cmp(&a.1.mutations.mutation_events())
                .then_with(|| a.1.cell.cmp(&b.1.cell))
        });

        for (source, member) in ejected {
            if let Some((i, _membership)) = Family::best_light_clone(
                &self.light_clones,
                &member.receptor,
                cfg,
                Some(source.as_str()),
                true,
                false,
                novel_v,
            ) {
                self.light_clones[i].add_member(member.cell, member.receptor, novel_v);
            } else {
                self.light_clones
                    .push(LightClone::new(member.cell, member.receptor, novel_v));
            }
        }
    }

    pub fn provisional_len(&self) -> usize {
        self.candidates.len()
    }

    pub fn worst_lc_alignments(
        &self,
        limit: usize,
        novel_v: &ReferenceModels,
    ) -> Vec<WorstLightAlignment> {
        let mut rows: Vec<WorstLightAlignment> = self
            .light_clones
            .iter()
            .flat_map(|clone| {
                clone.members.iter().filter_map(move |member| {
                    let (expected, observed, differences) = MutationMeasurement::render_fragment_alignment(
                        &novel_v.effective_naive(&member.receptor),
                        &member.receptor.observed,
                    )?;
                    Some(WorstLightAlignment {
                        cell: member.cell.clone(),
                        clone_name: clone.name.clone(),
                        receptor_id: member.receptor.id.clone(),
                        mutation_events: member.mutations.mutation_events(),
                        substitutions: member.mutations.substitutions,
                        indel_events: member.mutations.indels.len(),
                        informative_pairs: member.mutations.informative_pairs,
                        matching_pairs: member.mutations.matching_pairs,
                        identity: member.mutations.identity,
                        expected,
                        observed,
                        differences,
                    })
                })
            })
            .collect();
        rows.sort_by(|a, b| {
            b.mutation_events
                .cmp(&a.mutation_events)
                .then_with(|| a.cell.cmp(&b.cell))
                .then_with(|| a.receptor_id.cmp(&b.receptor_id))
        });
        rows.truncate(limit);
        rows
    }

    /// Summarize HC substitutions that survive across independent LC clusters.
    ///
    /// For each LC cluster we first intersect the HC substitution positions of
    /// all cells represented by that cluster. We then intersect those cluster
    /// consensus sets. Consequently a reported shared position is present in
    /// every contributing cell, while even a 1-cell LC cluster remains valid
    /// evidence. Families need at least two evaluable LC clusters to report a
    /// shared set; one cluster alone cannot demonstrate cross-LC invariance.
    pub fn shared_hc_mutation_report(&self) -> SharedHcMutationReport {
        let hc_by_cell: std::collections::HashMap<&str, &MutationMeasurement> = self
            .members
            .iter()
            .map(|m| (m.cell.cell_id.as_str(), &m.hc_mutations))
            .collect();

        let mut cluster_consensus = Vec::<BTreeSet<usize>>::new();
        for lc in &self.light_clones {
            let mut member_sets = lc.members.iter().filter_map(|member| {
                hc_by_cell.get(member.cell.as_str()).map(|m| {
                    m.substitution_positions
                        .iter()
                        .copied()
                        .collect::<BTreeSet<_>>()
                })
            });
            let Some(mut consensus) = member_sets.next() else {
                continue;
            };
            for positions in member_sets {
                consensus = consensus.intersection(&positions).copied().collect();
            }
            cluster_consensus.push(consensus);
        }

        let shared_substitution_positions = if cluster_consensus.len() >= 2 {
            let mut shared = cluster_consensus[0].clone();
            for positions in &cluster_consensus[1..] {
                shared = shared.intersection(positions).copied().collect();
            }
            shared.into_iter().collect()
        } else {
            Vec::new()
        };

        let depths: Vec<usize> = self
            .members
            .iter()
            .map(|m| m.hc_mutations.mutation_events())
            .collect();
        let hc_mutation_mean =
            (!depths.is_empty()).then(|| depths.iter().sum::<usize>() as f64 / depths.len() as f64);
        SharedHcMutationReport {
            family: self.name.clone(),
            cells: self.members.len(),
            lc_clusters: self.light_clones.len(),
            lc_clusters_evaluable: cluster_consensus.len(),
            hc_mutation_min: depths.iter().copied().min(),
            hc_mutation_mean,
            hc_mutation_max: depths.iter().copied().max(),
            shared_substitution_positions,
        }
    }

    pub fn mutation_report(&self) -> FamilyMutationReport {
        FamilyMutationReport {
            family: self.name.clone(),
            cells: self.members.len(),
            max_hc_mutations: self.max_hc_mutations,
            lc_clones: self.light_clones.len(),
            lc_mutations: Family::mutation_stats(
                self.light_clones
                    .iter()
                    .flat_map(|c| c.members.iter())
                    .map(|x| x.mutations.mutation_events()),
            ),
        }
    }
}

#[derive(Debug, Clone)]
pub struct WorstLightAlignment {
    pub cell: String,
    pub clone_name: String,
    pub receptor_id: String,
    pub mutation_events: usize,
    pub substitutions: usize,
    pub indel_events: usize,
    pub informative_pairs: usize,
    pub matching_pairs: usize,
    pub identity: f64,
    /// Gapped expected (naive) sequence for the selected semi-global placement.
    pub expected: String,
    /// Gapped observed sequence in the exact same alignment columns.
    pub observed: String,
    /// Same-width diagnostic line: spaces are matches, bases are substitutions/
    /// insertions, and '-' marks bases missing from the observation.
    pub differences: String,
}

#[derive(Debug, Clone)]
pub struct FamilyMutationReport {
    pub family: String,
    pub cells: usize,
    pub max_hc_mutations: Option<usize>,
    pub lc_clones: usize,
    pub lc_mutations: MutationStats,
}

#[derive(Debug, Clone, Default)]
pub struct MutationStats {
    pub n: usize,
    pub mean: Option<f64>,
    pub sd: Option<f64>,
    /// The three largest mutation depths, ordered from lower to higher.
    pub max3: Vec<usize>,
}

impl Family {
    fn mutation_stats<I>(depths: I) -> MutationStats
    where
        I: IntoIterator<Item = usize>,
    {
        let mut values: Vec<usize> = depths.into_iter().collect();
        if values.is_empty() {
            return MutationStats::default();
        }

        let n = values.len();
        let mean = values.iter().map(|&x| x as f64).sum::<f64>() / n as f64;
        // Population SD: this describes all LC observations in this finalized HC family.
        let variance = values
            .iter()
            .map(|&x| {
                let d = x as f64 - mean;
                d * d
            })
            .sum::<f64>()
            / n as f64;
        let sd = variance.sqrt();

        values.sort_unstable();
        let keep_from = values.len().saturating_sub(3);
        let max3 = values[keep_from..].to_vec();

        MutationStats {
            n,
            mean: Some(mean),
            sd: Some(sd),
            max3,
        }
    }

    /// Find the best existing LC clone for a receptor. Mutation measurement is
    /// clone-relative: candidate observed sequence versus the clone root's naive
    /// sequence. This is the key distinction that makes LC redistribution real
    /// rather than re-measuring the same receptor against itself for every clone.
    fn best_light_clone(
        clones: &[LightClone],
        receptor: &Receptor,
        cfg: &FamilyConfig,
        exclude_name: Option<&str>,
        enforce_target_cutoff: bool,
        observed_seed: bool,
        novel_v: &ReferenceModels,
    ) -> Option<(usize, MutationMeasurement)> {
        let mut best: Option<(usize, usize, MutationMeasurement)> = None;
        for (i, clone) in clones.iter().enumerate() {
            if exclude_name.is_some_and(|name| clone.name == name) {
                continue;
            }
            if !clone.root.same_lc_labels(receptor) {
                continue;
            }
            let cdr3_distance = MutationMeasurement::edit_distance(&clone.root.cdr3_nt, &receptor.cdr3_nt);
            if cdr3_distance > cfg.max_cdr3_distance {
                continue;
            }

            let effective_root_naive;
            let reference = if observed_seed {
                clone.root.observed.as_str()
            } else {
                effective_root_naive = novel_v.effective_naive(&clone.root);
                effective_root_naive.as_str()
            };
            let Some(measurement) = MutationMeasurement::align_fragment(reference, &receptor.observed) else {
                continue;
            };
            if measurement.identity < cfg.hard_alignment_identity {
                continue;
            }

            if enforce_target_cutoff {
                let depths: Vec<usize> = clone
                    .members
                    .iter()
                    .map(|x| x.mutations.mutation_events())
                    .collect();
                if let Some(cutoff) = Family::robust_upper_cutoff(&depths, cfg) {
                    if measurement.mutation_events() > cutoff {
                        continue;
                    }
                }
            }

            let replace = best.as_ref().is_none_or(|(_, old_distance, old)| {
                (
                    measurement.mutation_events(),
                    cdr3_distance,
                    std::cmp::Reverse(measurement.matching_pairs),
                ) < (
                    old.mutation_events(),
                    *old_distance,
                    std::cmp::Reverse(old.matching_pairs),
                )
            });
            if replace {
                best = Some((i, cdr3_distance, measurement));
            }
        }
        best.map(|(i, _, measurement)| (i, measurement))
    }
}

impl Receptor {
    fn measure_receptor(&self, novel_v: &ReferenceModels) -> MutationMeasurement {
        MutationMeasurement::align_fragment(&novel_v.effective_naive(self), &self.observed).unwrap_or(
            MutationMeasurement {
                substitutions: 0,
                substitution_positions: Vec::new(),
                indels: Vec::new(),
                informative_pairs: 0,
                matching_pairs: 0,
                identity: 0.0,
            },
        )
    }

    fn same_hc_labels(&self, b: &Receptor) -> bool {
        self.chain == b.chain && ReceptorSystem::is_primary(&self.chain) && self.v == b.v && self.j == b.j
            && (self.chain == "IGH" || self.cdr3_nt == b.cdr3_nt)
    }
    fn same_lc_labels(&self, b: &Receptor) -> bool {
        self.chain == b.chain && ReceptorSystem::is_secondary(&self.chain) && self.v == b.v && self.j == b.j
            && (matches!(self.chain.as_str(), "IGK" | "IGL") || self.cdr3_nt == b.cdr3_nt)
    }
}

impl Family {
    fn robust_upper_cutoff(depths: &[usize], cfg: &FamilyConfig) -> Option<usize> {
        if depths.len() < 4 {
            return None;
        }
        let med = Family::median(depths);
        let deviations: Vec<usize> = depths.iter().map(|x| x.abs_diff(med)).collect();
        let mad = Family::median(&deviations);
        Some(
            med + cfg
                .mutation_min_extra
                .max(mad.saturating_mul(cfg.mutation_mad_multiplier)),
        )
    }
    fn median(xs: &[usize]) -> usize {
        let mut v = xs.to_vec();
        v.sort_unstable();
        v[v.len() / 2]
    }
}

impl MutationMeasurement {
    fn edit_distance(a: &str, b: &str) -> usize {
        let (a, b) = (a.as_bytes(), b.as_bytes());
        let mut prev: Vec<usize> = (0..=b.len()).collect();
        let mut cur = vec![0; b.len() + 1];
        for (i, &x) in a.iter().enumerate() {
            cur[0] = i + 1;
            for (j, &y) in b.iter().enumerate() {
                cur[j + 1] = (prev[j] + usize::from(!x.eq_ignore_ascii_case(&y)))
                    .min(prev[j + 1] + 1)
                    .min(cur[j] + 1);
            }
            std::mem::swap(&mut prev, &mut cur);
        }
        prev[b.len()]
    }
}

const MAX_SHORT_INDEL: usize = 3;
const INDEL_RESCUE_ANCHOR: usize = 4;

impl MutationMeasurement {
    fn rescue_anchor_matches(a: &[u8], b: &[u8], i: usize, j: usize) -> bool {
        let available = (a.len() - i).min(b.len() - j);
        if available < INDEL_RESCUE_ANCHOR {
            return false;
        }
        (0..INDEL_RESCUE_ANCHOR).all(|k| {
            let left = OneHotSequence::iupac_mask(a[i + k]);
            let right = OneHotSequence::iupac_mask(b[j + k]);
            left != 0 && right != 0 && OneHotSequence::compatible_masks(left, right)
        })
    }

    fn walk_in_register(a: &[u8], b: &[u8]) -> Vec<(Option<usize>, Option<usize>)> {
        let (mut i, mut j) = (0usize, 0usize);
        let mut path = Vec::new();
        while i < a.len() && j < b.len() {
            if a[i].eq_ignore_ascii_case(&b[j]) {
                path.push((Some(i), Some(j)));
                i += 1;
                j += 1;
                continue;
            }

            let ins = (1..=MAX_SHORT_INDEL)
                .find(|&d| j + d < b.len() && MutationMeasurement::rescue_anchor_matches(a, b, i, j + d));
            let del = (1..=MAX_SHORT_INDEL)
                .find(|&d| i + d < a.len() && MutationMeasurement::rescue_anchor_matches(a, b, i + d, j));
            match (ins, del) {
                (Some(di), Some(dd)) if di <= dd => {
                    for x in 0..di {
                        path.push((None, Some(j + x)));
                    }
                    j += di;
                }
                (Some(_), Some(dd)) | (None, Some(dd)) => {
                    for x in 0..dd {
                        path.push((Some(i + x), None));
                    }
                    i += dd;
                }
                (Some(di), None) => {
                    for x in 0..di {
                        path.push((None, Some(j + x)));
                    }
                    j += di;
                }
                (None, None) => {
                    path.push((Some(i), Some(j)));
                    i += 1;
                    j += 1;
                }
            }
        }
        path
    }
}

impl MutationMeasurement {
/// Build a mutation-measurement path without allowing a global aligner to
/// scatter terminal sequence through the opposite receptor as isolated gaps.
/// The longest exact common block anchors the two receptor observations. From
/// that block we walk outwards in register. A 1..=3 bp skip is accepted as an
/// indel only when it restores four consecutive matching bases; otherwise the
/// disagreement is a substitution. Sequence left after either side ends is
/// coverage outside the mutually observed span and is ignored.
pub(crate) fn fragment_path(
    reference: &[u8],
    observed: &[u8],
) -> Option<Vec<(Option<usize>, Option<usize>)>> {
    if reference.is_empty() || observed.is_empty() {
        return None;
    }

    // Longest exact common substring: an unambiguous seed inside the receptor.
    let mut prev = vec![0usize; observed.len() + 1];
    let mut best_len = 0usize;
    let mut best_a_end = 0usize;
    let mut best_b_end = 0usize;
    for i in 1..=reference.len() {
        let mut cur = vec![0usize; observed.len() + 1];
        for j in 1..=observed.len() {
            if reference[i - 1].eq_ignore_ascii_case(&observed[j - 1]) {
                cur[j] = prev[j - 1] + 1;
                if cur[j] > best_len {
                    best_len = cur[j];
                    best_a_end = i;
                    best_b_end = j;
                }
            }
        }
        prev = cur;
    }
    if best_len == 0 {
        return None;
    }
    let seed_a = best_a_end - best_len;
    let seed_b = best_b_end - best_len;

    // Walk the left side in reverse, then map it back to forward coordinates.
    let ar: Vec<u8> = reference[..seed_a].iter().rev().copied().collect();
    let br: Vec<u8> = observed[..seed_b].iter().rev().copied().collect();
    let mut left = MutationMeasurement::walk_in_register(&ar, &br)
        .into_iter()
        .map(|(ai, bj)| (ai.map(|x| seed_a - 1 - x), bj.map(|x| seed_b - 1 - x)))
        .collect::<Vec<_>>();
    left.reverse();

    let mut path = left;
    for k in 0..best_len {
        path.push((Some(seed_a + k), Some(seed_b + k)));
    }

    let right = MutationMeasurement::walk_in_register(&reference[best_a_end..], &observed[best_b_end..]);
    path.extend(
        right
            .into_iter()
            .map(|(ai, bj)| (ai.map(|x| best_a_end + x), bj.map(|x| best_b_end + x))),
    );
    Some(path)
}
}

impl MutationMeasurement {
/// Reconstruct a length-matched mature receptor by applying only confidently
/// aligned substitutions from the observed fragment to the inferred naive
/// receptor. Unobserved sequence remains naive; indels are deliberately not
/// projected in this first model-space representation.
/// Project the mutually observed receptor bases onto reference coordinates.
///
/// This uses the exact same semi-global placement as mutation measurement.
/// Insertions have no reference coordinate and are therefore omitted; callers
/// that validate clone states must inspect `MutationMeasurement::indels` as
/// separate evidence rather than silently treating this projection as complete.
pub fn project_observed_bases(reference: &str, observed: &str) -> Option<Vec<(usize, u8)>> {
    let path = MutationMeasurement::fragment_path(reference.as_bytes(), observed.as_bytes())?;
    let mut projected = Vec::new();
    for (ai, bj) in path {
        let (Some(ai), Some(bj)) = (ai, bj) else {
            continue;
        };
        let base = observed.as_bytes()[bj].to_ascii_uppercase();
        if base != b'N' {
            projected.push((ai, base));
        }
    }
    Some(projected)
}
}

impl MutationMeasurement {
pub fn reconstruct_substitutions(reference: &str, observed: &str) -> Option<String> {
    let path = MutationMeasurement::fragment_path(reference.as_bytes(), observed.as_bytes())?;
    let mut mature = reference.as_bytes().to_vec();
    for (ai, bj) in path {
        let (Some(ai), Some(bj)) = (ai, bj) else {
            continue;
        };
        let alt = observed.as_bytes()[bj].to_ascii_uppercase();
        let reference_base = reference.as_bytes()[ai].to_ascii_uppercase();
        if reference_base != b'N' && alt != b'N' && reference_base != alt {
            mature[ai] = alt;
        }
    }
    String::from_utf8(mature).ok()
}
}

impl MutationMeasurement {
    /// Render the exact semi-global placement used by mutation measurement.
    /// The first line is the expected/naive sequence. The second line intentionally
    /// suppresses matching bases: only substitutions, insertions, and deletions are
    /// visible, at exactly the same columns as the expected sequence.
    fn render_fragment_alignment(reference: &str, observed: &str) -> Option<(String, String, String)> {
        let a = reference.as_bytes();
        let b = observed.as_bytes();
        let path = MutationMeasurement::fragment_path(a, b)?;

        let mut expected = String::with_capacity(path.len());
        let mut observed_line = String::with_capacity(path.len());
        let mut differences = String::with_capacity(path.len());
        for &(ai, bj) in &path {
            match (ai, bj) {
                (Some(ai), Some(bj)) => {
                    let x = a[ai].to_ascii_uppercase() as char;
                    let y = b[bj].to_ascii_uppercase() as char;
                    expected.push(x);
                    observed_line.push(y);
                    differences.push(if x.eq_ignore_ascii_case(&y) { ' ' } else { y });
                }
                (Some(ai), None) => {
                    expected.push(a[ai].to_ascii_uppercase() as char);
                    observed_line.push('-');
                    differences.push('-');
                }
                (None, Some(bj)) => {
                    expected.push('-');
                    observed_line.push(b[bj].to_ascii_uppercase() as char);
                    differences.push(b[bj].to_ascii_uppercase() as char);
                }
                (None, None) => unreachable!(),
            }
        }
        Some((expected, observed_line, differences))
    }
}

impl MutationMeasurement {
/// Fragment-aware mutation measurement for partial receptor observations.
///
/// A longest exact common block anchors the two sequences. From that anchor we
/// walk towards both ends in register. Short (1..=3 bp) indels are accepted
/// only when they restore four consecutive matches; otherwise disagreement is
/// counted as substitutions. Once either sequence ends, the remaining tail is
/// coverage outside the mutually observed span and is ignored.
///
/// This is mutation measurement only, never the initial structural family gate.
pub fn align_fragment(reference: &str, observed: &str) -> Option<MutationMeasurement> {
    let a = reference.as_bytes();
    let b = observed.as_bytes();
    let path = MutationMeasurement::fragment_path(a, b)?;

    let mut informative = 0;
    let mut matches = 0;
    let mut substitutions = 0;
    let mut substitution_positions = Vec::new();
    let mut indels = Vec::new();
    let mut k = 0;
    while k < path.len() {
        match path[k] {
            (Some(ai), Some(bj)) => {
                let x = a[ai].to_ascii_uppercase();
                let y = b[bj].to_ascii_uppercase();
                if x != b'N' && y != b'N' {
                    informative += 1;
                    if x == y {
                        matches += 1
                    } else {
                        substitutions += 1;
                        substitution_positions.push(ai)
                    }
                }
                k += 1
            }
            (Some(ai), None) => {
                let start = ai;
                let mut n = 0;
                while k < path.len() && matches!(path[k], (Some(_), None)) {
                    n += 1;
                    k += 1
                }
                indels.push(IndelEvent {
                    naive_pos: start,
                    inserted: false,
                    len: n,
                })
            }
            (None, Some(_)) => {
                let pos = path[..k]
                    .iter()
                    .rev()
                    .find_map(|x| x.0)
                    .map_or(0, |x| x + 1);
                let mut n = 0;
                while k < path.len() && matches!(path[k], (None, Some(_))) {
                    n += 1;
                    k += 1
                }
                indels.push(IndelEvent {
                    naive_pos: pos,
                    inserted: true,
                    len: n,
                })
            }
            (None, None) => unreachable!(),
        }
    }
    if informative == 0 {
        return None;
    }
    let identity = matches as f64 / informative as f64;
    Some(MutationMeasurement {
        substitutions,
        substitution_positions,
        indels,
        informative_pairs: informative,
        matching_pairs: matches,
        identity,
    })
}
}

#[cfg(test)]
mod tests {
    use super::*;
    fn r(id: &str, chain: &str, v: &str, j: &str, cdr3: &str, naive: &str, obs: &str) -> Receptor {
        Receptor {
            id: id.into(),
            chain: chain.into(),
            v: v.into(),
            d: String::new(),
            j: j.into(),
            c: String::new(),
            cdr3_nt: cdr3.into(),
            naive: naive.into(),
            observed: obs.into(),
            alternative_reconstructions: 0,
            evidence_reads: 2,
            support_umis: 1,
        }
    }
    fn cell(name: &str, cdr3: &str, obs: &str) -> CellReceptor {
        CellReceptor {
            cell_id: name.into(),
            hc: r(name, "IGH", "V1", "J1", cdr3, "AAAACCCCGGGGTTTT", obs),
            lc: vec![],
        }
    }
    #[test]
    fn tcr_exact_cdr3_and_locus_are_required() {
        let cfg = FamilyConfig::default();
        let mut a = cell("a", "AAAA", "AAAACCCCGGGGTTTT");
        a.hc.chain = "TRB".into();
        let mut b = a.clone(); b.cell_id = "b".into();
        let mut f = Family::new("T", a.clone());
        assert!(f.add_candidate(b.clone(), &cfg).is_ok());
        b.hc.cdr3_nt = "AAAT".into();
        assert!(f.add_candidate(b.clone(), &cfg).is_err());
        assert!(f.try_integrate(b, &cfg, &ReferenceModels::default()).is_err());
        a.hc.chain = "TRD".into();
        assert!(f.add_candidate(a, &cfg).is_err());
    }

    #[test]
    fn tcr_secondary_matching_is_exact_and_system_specific() {
        let cfg = FamilyConfig::default();
        let refs = ReferenceModels::default();
        let mut a = cell("a", "AAAA", "AAAACCCCGGGGTTTT");
        a.hc.chain = "TRB".into();
        let alpha = r("alpha", "TRA", "V1", "J1", "AAAA", "AAAACCCCGGGGTTTT", "AAAACCCCGGGGTTTT");
        let mut other = alpha.clone(); other.cdr3_nt = "AAAT".into();
        let mut wrong = alpha.clone(); wrong.chain = "IGK".into();
        a.lc = vec![alpha, other, wrong];
        let mut f = Family::new("T", a);
        assert!(f.align(&cfg, &refs).is_empty());
        f.split_light_chains(&cfg, &refs);
        assert_eq!(f.light_clones.len(), 2);
        assert!(f.light_clones.iter().all(|c| c.root.chain == "TRA"));
    }

    #[test]
    fn initial_collection_is_cdr3_complete_link() {
        let cfg = FamilyConfig::default();
        let mut f = Family::new("F", cell("a", "AAAA", "AAAACCCCGGGGTTTT"));
        assert!(
            f.add_candidate(cell("b", "AAAT", "AAAACCCCGGGGTTTT"), &cfg)
                .is_ok()
        );
        assert!(
            f.add_candidate(cell("c", "TTTT", "AAAACCCCGGGGTTTT"), &cfg)
                .is_err()
        );
    }
    #[test]
    fn mutation_stats_reports_mean_sd_and_top_three() {
        let s = Family::mutation_stats([1, 2, 3, 4, 53]);
        assert_eq!(s.n, 5);
        assert!((s.mean.unwrap() - 12.6).abs() < 1e-9);
        assert!((s.sd.unwrap() - 20.22473732833136).abs() < 1e-9);
        assert_eq!(s.max3, vec![3, 4, 53]);
    }

    #[test]
    fn best_light_clone_uses_target_root_not_receptors_own_naive() {
        let cfg = FamilyConfig::default();
        let root_a = r(
            "a",
            "IGK",
            "VK",
            "JK",
            "AAAA",
            "AAAACCCCGGGGTTTT",
            "AAAACCCCGGGGTTTT",
        );
        let root_b = r(
            "b",
            "IGK",
            "VK",
            "JK",
            "AAAT",
            "TTTTCCCCGGGGAAAA",
            "TTTTCCCCGGGGAAAA",
        );
        let receptor = r(
            "x",
            "IGK",
            "VK",
            "JK",
            "AAAT",
            "AAAACCCCGGGGTTTT",
            "TTTTCCCCGGGGAAAA",
        );
        let clones = vec![
            LightClone::new("a".into(), root_a, &ReferenceModels::default()),
            LightClone::new("b".into(), root_b, &ReferenceModels::default()),
        ];
        let (i, m) = Family::best_light_clone(
            &clones,
            &receptor,
            &cfg,
            None,
            false,
            false,
            &ReferenceModels::default(),
        )
        .unwrap();
        assert_eq!(i, 1);
        assert_eq!(m.mutation_events(), 0);
        assert_eq!(m.identity, 1.0);
    }

    #[test]
    fn fragment_alignment_ignores_reference_ends() {
        let m = MutationMeasurement::align_fragment("TTTTAAAACCCCGGGGAAAA", "AAAACCCCGGGG").unwrap();
        assert_eq!(m.mutation_events(), 0);
        assert_eq!(m.identity, 1.0);
    }
    #[test]
    fn fragment_alignment_ignores_observed_ends() {
        let m = MutationMeasurement::align_fragment("AAAACCCCGGGG", "TTTTAAAACCCCGGGGAAAA").unwrap();
        assert_eq!(m.mutation_events(), 0);
        assert_eq!(m.identity, 1.0);
        assert_eq!(m.informative_pairs, 12);
    }
    #[test]
    fn fragment_alignment_keeps_internal_indels() {
        let m = MutationMeasurement::align_fragment("AAAACCCCGGGG", "AAAACCCCAGGGG").unwrap();
        assert_eq!(m.indels.len(), 1);
        assert_eq!(m.identity, 1.0);
    }
    #[test]
    fn fragment_alignment_counts_supported_prefix_disagreement() {
        let m = MutationMeasurement::align_fragment("ATGATGAAAACCCCGGGG", "TATCGATCAAAAACCCCGGGG").unwrap();
        assert_eq!(m.mutation_events(), 6);
        assert_eq!(m.informative_pairs, 18);
    }
    #[test]
    fn fragment_alignment_keeps_single_internal_substitution() {
        let m = MutationMeasurement::align_fragment("AAAACCCCGGGG", "AAAATCCCGGGG").unwrap();
        assert_eq!(m.substitutions, 1);
        assert!(m.indels.is_empty());
        assert_eq!(m.informative_pairs, 12);
    }
    #[test]
    fn fragment_alignment_rescues_three_base_internal_insertion() {
        let m = MutationMeasurement::align_fragment("AAAACCCCGGGGTTTT", "AAAACCCAAACGGGGTTTT").unwrap();
        assert_eq!(m.substitutions, 0);
        assert_eq!(m.indels.len(), 1);
        assert_eq!(m.indels[0].len, 3);
    }
    #[test]
    fn fragment_alignment_does_not_fish_matches_from_terminal_extension() {
        let m = MutationMeasurement::align_fragment("AAAACCCCGGGGAAAA", "AAAACCCCGGGGTTTTCCCC").unwrap();
        assert_eq!(m.substitutions, 4);
        assert!(m.indels.is_empty());
        assert_eq!(m.informative_pairs, 16);
    }
    #[test]
    fn difference_render_hides_matches() {
        let (expected, observed, diff) =
            MutationMeasurement::render_fragment_alignment("AAAACCCCGGGG", "AAAATCCCGGGG").unwrap();
        assert_eq!(expected, "AAAACCCCGGGG");
        assert_eq!(observed, "AAAATCCCGGGG");
        assert_eq!(diff, "    T       ");
    }
}

impl MutationMeasurement {
    pub fn mutation_distance(&self) -> usize {
        self.substitutions + self.indels.iter().map(|x| x.len).sum::<usize>()
    }
}

impl MutationMeasurement {
    pub fn indel_signature(&self) -> String {
        self.indels
            .iter()
            .map(|x| {
                format!(
                    "{}:{}:{}",
                    x.naive_pos,
                    if x.inserted { "ins" } else { "del" },
                    x.len
                )
            })
            .collect::<Vec<_>>()
            .join(",")
    }
}

impl MutationMeasurement {
    pub fn mutation_signature(&self) -> String {
        let substitutions = self
            .substitution_positions
            .iter()
            .map(|x| x.to_string())
            .collect::<Vec<_>>()
            .join(",");
        let indels = self
            .indels
            .iter()
            .map(|x| {
                format!(
                    "{}{}:{}",
                    if x.inserted { "+" } else { "-" },
                    x.naive_pos,
                    x.len
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        format!("S[{substitutions}]I[{indels}]")
    }
}

impl Receptor {
    pub fn receptor_complete(&self) -> bool {
        !self.v.is_empty()
            && !self.j.is_empty()
            && !self.cdr3_nt.is_empty()
            && !self.naive.is_empty()
            && !self.observed.is_empty()
    }
}

impl LightClone {
    fn new(cell: String, receptor: Receptor, novel_v: &ReferenceModels) -> Self {
        let name = format!("LC:{}:{}:{}:{}", receptor.chain, receptor.v, receptor.j, receptor.cdr3_nt);
        let mut clone = Self { name, root: receptor.clone(), members: Vec::new() };
        clone.add_member(cell, receptor, novel_v);
        clone
    }

    fn add_member(&mut self, cell: String, receptor: Receptor, novel_v: &ReferenceModels) {
        let mutations = receptor.measure_receptor(novel_v);
        self.members.push(LightMember { cell, receptor, mutations });
    }
}

impl Receptor {
    /// Deliberately lossy, mutation-agnostic chain identity used by ClonoMap clones.
    /// Layout is five fixed-width u16 hex fields: V segment id, V 3' clipping,
    /// reconstructed V->J intervening length, J 5' clipping, J segment id.
    pub fn clone_chain_hex(&self) -> anyhow::Result<String> {
        let id = RecombinationId::from_str(&self.id)
            .map_err(anyhow::Error::msg)
            .with_context(|| format!("decode recombination id {}", self.id))?;
        let decoded = id
            .decode_numeric_candidates()
            .map_err(anyhow::Error::msg)
            .with_context(|| format!("decode recombination id {}", self.id))?;
        if decoded.len() != 1 {
            bail!(
                "clone id requires an unambiguous numeric recombination id, got {} candidates for {}",
                decoded.len(),
                self.id
            );
        }
        let d = decoded.into_iter().next().unwrap();
        let vj_distance = u32::from(d.p_v3_len)
            + u32::from(d.n1_len)
            + u32::from(d.p_d5_len.unwrap_or(0))
            + u32::from(d.d_retained_len.unwrap_or(0))
            + u32::from(d.p_d3_len.unwrap_or(0))
            + u32::from(d.n2_len.unwrap_or(0))
            + u32::from(d.p_j5_len);
        if d.v_id > u16::MAX as usize || d.j_id > u16::MAX as usize || vj_distance > u16::MAX as u32 {
            bail!(
                "clone structural fields exceed 16-bit encoding for {}",
                self.id
            );
        }
        Ok(format!(
            "{:04X}{:04X}{:04X}{:04X}{:04X}",
            d.v_id, d.v_del_3, vj_distance, d.j_del_5, d.j_id
        ))
    }

    pub fn clone_id(&self, lc: &Receptor) -> anyhow::Result<String> {
        Ok(format!(
            "CLONE:{}:{}",
            self.clone_chain_hex()?,
            lc.clone_chain_hex()?
        ))
    }

    pub fn rescue_key(&self) -> anyhow::Result<String> {
        if matches!(self.chain.as_str(), "IGK" | "IGL") { self.clone_chain_hex() }
        else { Ok(format!("{}:{}:{}:{}", self.chain, self.v, self.j, self.cdr3_nt)) }
    }
}

impl Family {
    pub fn hc_c_counts(&self) -> String {
        let mut counts = BTreeMap::<String, usize>::new();
        for member in &self.members {
            let c = if member.cell.hc.c.is_empty() {
                "unknown"
            } else {
                member.cell.hc.c.as_str()
            };
            *counts.entry(c.to_string()).or_default() += 1;
        }
        counts
            .into_iter()
            .map(|(c, n)| format!("{c}={n}"))
            .collect::<Vec<_>>()
            .join(";")
    }

    /// Number of distinct paired HC/LC mutation states already present in one
    /// finalized light-chain clone.  This is deliberately a clone-level selector:
    /// cell abundance does not increase the number of vault queries.
    pub fn light_clone_state_depth(&self, clone: &LightClone) -> usize {
        let hc_by_cell: HashMap<&str, usize> = self
            .members
            .iter()
            .map(|m| (m.cell.cell_id.as_str(), m.hc_mutations.mutation_events()))
            .collect();
        clone
            .members
            .iter()
            .filter_map(|m| {
                hc_by_cell
                    .get(m.cell.as_str())
                    .map(|hc| (*hc, m.mutations.mutation_events()))
            })
            .collect::<BTreeSet<_>>()
            .len()
    }
}
