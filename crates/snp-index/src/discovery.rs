//! Fragment-level SNV evidence in genomic orientation.
use crate::{AlignedRead, Genome, ReadOpKind, VcfReadOptions};
use std::collections::BTreeMap;

pub type Site = (usize, u32);

#[derive(Clone, Copy, Debug)]
pub struct DiscoveryQuality {
    pub mapq: u8,
    pub baseq: u8,
    pub read_end: u32,
    pub indel_distance: u32,
}
impl Default for DiscoveryQuality {
    fn default() -> Self { Self { mapq: 40, baseq: 30, read_end: 5, indel_distance: 5 } }
}
#[derive(Default, Clone, Debug)]
pub struct FragmentObservation {
    pub raw: [u32; 4],
    pub duplicate: u32,
    pub accepted: Option<(u8, u8)>,
    pub conflict: bool,
}
impl FragmentObservation {
pub fn base_index(base: u8) -> Option<usize> { b"ACGT".iter().position(|&b| b == base) }
}
impl FragmentObservation {
    pub fn add(&mut self, base: u8, quality: u8, eligible: bool, duplicate: bool) {
        let Some(i) = FragmentObservation::base_index(base) else { return };
        self.raw[i] += 1;
        self.duplicate += u32::from(duplicate);
        if !eligible || self.conflict { return; }
        match self.accepted {
            None => self.accepted = Some((base, quality)),
            Some((b, q)) if b == base => self.accepted = Some((b, q.max(quality))),
            Some(_) => { self.conflict = true; self.accepted = None; }
        }
    }
}
impl DiscoveryQuality {
    pub fn collect(&self, read: &AlignedRead, genome: &Genome, mapq: u8, duplicate: bool,
                   qc_fail: bool, observations: &mut BTreeMap<Site, FragmentObservation>) {
        for op in &read.ops {
            if !op.kind.aligned_bases() { continue; }
            for offset in 0..op.len {
                let pos = op.ref_start0 + offset;
                let qpos = op.read_start + offset;
                let Some(reference) = genome.base(read.chr_id, pos) else { continue };
                if !VcfReadOptions::is_acgt(reference) { continue; }
                let Some(&base) = read.seq.get(qpos as usize) else { continue };
                if FragmentObservation::base_index(base).is_none() { continue; }
                let q = read.qual.as_ref().and_then(|v| v.get(qpos as usize)).copied().unwrap_or(255);
                let near_indel = self.indel_distance > 0 && read.ops.iter().any(|o| {
                    matches!(o.kind, ReadOpKind::Ins | ReadOpKind::Del) &&
                    pos >= o.ref_start0.saturating_sub(self.indel_distance) &&
                    pos < o.ref_end0().saturating_add(self.indel_distance)
                });
                let eligible = !duplicate && !qc_fail && mapq != 255 && mapq >= self.mapq &&
                    q != 255 && q >= self.baseq && qpos >= self.read_end &&
                    (qpos as usize).saturating_add(self.read_end as usize) < read.seq.len() && !near_indel;
                observations.entry((read.chr_id, pos)).or_default().add(base, q, eligible, duplicate);
            }
        }
    }
}
#[derive(Clone, Debug, Default)]
pub struct SiteEvidence {
    pub raw: [u64; 4],
    pub filtered: [u64; 4],
    pub duplicates: u64,
    pub conflicts: u64,
    pub fragments: u64,
    pub expected_errors: f64,
}
impl SiteEvidence {
    pub fn add(&mut self, obs: &FragmentObservation) {
        for i in 0..4 { self.raw[i] += u64::from(obs.raw[i]); }
        self.duplicates += u64::from(obs.duplicate);
        self.conflicts += u64::from(obs.conflict);
        self.fragments += 1;
        if let Some((base, q)) = obs.accepted {
            self.filtered[FragmentObservation::base_index(base).unwrap()] += 1;
            self.expected_errors += 10f64.powf(-f64::from(q) / 10.0);
        }
    }
    pub fn depth(&self) -> u64 { self.filtered.iter().sum() }
    /// Conservative Chernoff upper bound for independent base errors (any wrong base).
    /// Not a posterior probability of biological mutation.
    pub fn error_bound(&self, alt: u64) -> f64 {
        let k = alt as f64;
        let mu = self.expected_errors;
        if k <= mu || k == 0.0 { return 1.0; }
        if mu == 0.0 { return 0.0; }
        (k * (mu / k).ln() + k - mu).exp().min(1.0)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test] fn overlapping_mates_are_one_fragment() {
        let mut o = FragmentObservation::default();
        o.add(b'T', 30, true, false); o.add(b'T', 40, true, false);
        let mut e = SiteEvidence::default(); e.add(&o);
        assert_eq!(e.raw[3], 2); assert_eq!(e.filtered[3], 1);
        o.add(b'C', 40, true, false); assert!(o.conflict); assert!(o.accepted.is_none());
    }
    #[test] fn error_bound_decreases_with_support() {
        let e = SiteEvidence { expected_errors: 0.02, ..Default::default() };
        assert!(e.error_bound(5) < 1e-5); assert_eq!(e.error_bound(0), 1.0);
    }
}
