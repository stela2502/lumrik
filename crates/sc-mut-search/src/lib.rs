use bam_tide::fragment_processing::{DataCollector, FragmentBuffer};
use anyhow::{Context, Result, ensure};
use bam_tide::quantification::bam_collector::read_group::ReadGroup;
use rust_htslib::bam::{self, Read};
use snp_index::{AlignedRead, Genome, RawSnpRecord, VcfReadOptions};
use snp_index::discovery::{DiscoveryQuality, FragmentObservation, Site};
use snp_index::vcf::SnpVcfWriter;
use std::{collections::{BTreeMap, BTreeSet, HashSet}, path::Path};

pub struct ScanOptions {
    pub threads: usize,
    pub batch_size: usize,
    pub saturation_windows: usize,
    pub quality: DiscoveryQuality,
    pub min_alt: u64,
    pub min_depth: u64,
    pub max_error: f64,
    pub substitutions: BTreeSet<(u8, u8)>,
    pub context_before: u32,
    pub context_after: u32,
}
impl ScanOptions {
    pub fn parse_substitutions(values: &[String]) -> Result<BTreeSet<(u8, u8)>> {
        values.iter().map(|s| {
            let b = s.as_bytes();
            ensure!(b.len() == 3 && b[1] == b':' && FragmentObservation::base_index(b[0]).is_some() && FragmentObservation::base_index(b[2]).is_some() && b[0] != b[2], "invalid substitution {s}; expected C:T");
            Ok((b[0], b[2]))
        }).collect()
    }
    fn accepts(&self, r: u8, a: u8) -> bool { r != a && (self.substitutions.is_empty() || self.substitutions.contains(&(r,a))) }
}
#[derive(Default)]
struct DiscoveryCounts {
    depth: u64,
    alt: [u64; 4],
    expected_errors: f64,
}
impl DiscoveryCounts {
    fn error_bound(&self, alt: u64) -> f64 {
        snp_index::discovery::SiteEvidence {
            expected_errors: self.expected_errors,
            ..Default::default()
        }.error_bound(alt)
    }
}
#[derive(Default)]
struct DiscoveryEvidence(BTreeMap<Site, DiscoveryCounts>);
impl DataCollector for DiscoveryEvidence {
    type MergeReport = ();
    fn merge(&mut self, other: Self) -> Result<()> {
        for (site, counts) in other.0 {
            let dst = self.0.entry(site).or_default();
            dst.depth += counts.depth;
            dst.expected_errors += counts.expected_errors;
            for i in 0..4 { dst.alt[i] += counts.alt[i]; }
        }
        Ok(())
    }
}
pub struct Scanner { genome: Genome, options: ScanOptions }
impl Scanner {
    pub fn new(reference: &Path, options: ScanOptions) -> Result<Self> { Ok(Self { genome: Genome::from_fasta(reference)?, options }) }
    fn fragments(&self, path: &Path, mut consume: impl FnMut(&[ReadGroup], &[usize]) -> Result<bool>) -> Result<()> {
        let mut reader = bam::Reader::from_path(path)?;
        let mut mapping = Vec::new();
        for (tid, name) in reader.header().target_names().iter().enumerate() {
            let name = std::str::from_utf8(name)?;
            let id = self.genome.chr_id(name).with_context(|| format!("BAM contig {name} absent from reference"))?;
            ensure!(reader.header().target_len(tid as u32) == self.genome.chr_len(id).map(u64::from), "reference length mismatch for {name}");
            mapping.push(id);
        }
        let mut fragments = FragmentBuffer::new(true);
        let mut batch = Vec::new();
        let mut processed_in_checkpoint = 0usize;
        let mut records = reader.records();
        loop {
            let limit = self.options.batch_size.min(40_000).min(self.options.batch_size - processed_in_checkpoint);
            fragments.next_batch(&mut records, &mut batch, limit)?;
            if batch.is_empty() { break; }
            if !consume(&batch, &mapping)? { break; }
            processed_in_checkpoint = (processed_in_checkpoint + batch.len()) % self.options.batch_size;
        }
        Ok(())
    }
    fn resolve(&self, group: &ReadGroup, mapping: &[usize]) -> Result<BTreeMap<Site, FragmentObservation>> {
        let mut result = BTreeMap::new();
        let primary: Vec<_> = group.records().iter().filter(|r| !r.is_secondary() && !r.is_supplementary()).collect();
        ensure!(primary.len() <= 2 && (primary.len() != 2 || (primary.iter().all(|r| r.is_paired()) && primary[0].is_first_in_template() != primary[1].is_first_in_template())), "ambiguous primary records for {}", String::from_utf8_lossy(group.qname()));
        let duplicate = primary.iter().any(|r| r.is_duplicate());
        for r in primary {
            if r.is_unmapped() { continue; }
            let chr = *mapping.get(usize::try_from(r.tid())?).context("invalid BAM target")?;
            ensure!(r.pos() >= 0 && r.pos() <= i64::from(u32::MAX), "invalid BAM position");
            let mut read = AlignedRead::from_record(r, chr);
            read.finalize().map_err(anyhow::Error::msg)?;
            self.options.quality.collect(&read, &self.genome, r.mapq(), duplicate, r.is_quality_check_failed(), &mut result);
        }
        Ok(result)
    }
    fn collect_fragment(&self, sites: &mut DiscoveryEvidence, group: &ReadGroup, mapping: &[usize]) -> Result<()> {
        for (site, o) in self.resolve(group, mapping)? {
            if let Some((base, q)) = o.accepted {
                let counts = sites.0.entry(site).or_default();
                counts.depth += 1;
                counts.expected_errors += 10f64.powf(-f64::from(q) / 10.0);
                let reference = self.genome.base(site.0, site.1).unwrap();
                if self.options.accepts(reference, base) {
                    counts.alt[FragmentObservation::base_index(base).unwrap()] += 1;
                }
            }
        }
        Ok(())
    }
    fn qualify(&self, sites: &BTreeMap<Site, DiscoveryCounts>, candidates: &mut BTreeSet<(Site, u8)>) {
        for (&site, counts) in sites {
            if counts.depth < self.options.min_depth { continue; }
            for (i, alt) in b"ACGT".iter().copied().enumerate() {
                let n = counts.alt[i];
                if n >= self.options.min_alt && counts.error_bound(n) <= self.options.max_error {
                    candidates.insert((site, alt));
                }
            }
        }
    }
    pub fn run(&self, paths: &[&Path], out: &Path, annotation: Option<&Path>, known: Option<&Path>) -> Result<()> {
        ensure!(self.options.threads > 0 && self.options.batch_size > 0, "threads and batch size must be positive");
        let pool = rayon::ThreadPoolBuilder::new().num_threads(self.options.threads).build()?;
        let mut candidates = BTreeSet::new();
        let mut names = HashSet::new();
        for path in paths {
            let name = path.file_stem().and_then(|x| x.to_str()).context("invalid sample filename")?;
            ensure!(!name.chars().any(char::is_whitespace) && names.insert(name), "duplicate or invalid sample name {name}");
            // Keep eligible depth and error expectation even before the first ALT.
            // Otherwise a late-discovered candidate would lose earlier REF evidence.
            let mut sites = DiscoveryEvidence::default();
            let mut processed = 0usize;
            let mut zeros = 0usize;
            let mut checkpoint = 0usize;
            let mut saturated = false;
            // Provisional checkpoint hits must not leak into the final VCF:
            // additional REF evidence can invalidate an earlier error bound.
            let mut previous = candidates.clone();
            self.fragments(path, |batch, mapping| {
                // Fixed chunk size independent of thread count preserves reduction order.
                for wave in batch.chunks(10_000usize.saturating_mul(self.options.threads)) {
                    pool.install(|| sites.collect_batch(wave, 10_000,
                        |data, group| self.collect_fragment(data, group, mapping)))?;
                }
                processed += batch.len();
                if processed - checkpoint >= self.options.batch_size {
                    checkpoint = processed;
                    if self.options.saturation_windows > 0 {
                    let mut current = candidates.clone();
                    self.qualify(&sites.0, &mut current);
                    let added = current.difference(&previous).count();
                    zeros = if added == 0 { zeros + 1 } else { 0 };
                    previous = current;
                    saturated = zeros >= self.options.saturation_windows;
                    eprintln!("{name}: {processed} fragments, {added} new candidates, {zeros} zero batches");
                } else {
                    eprintln!("{name}: {processed} fragments");
                }
                }
                Ok(!saturated)
            })?;
            self.qualify(&sites.0, &mut candidates);
            eprintln!("{name}: stopped after {processed} fragments ({})", if saturated { "saturation" } else { "EOF" });
            eprintln!("{}: {} union candidates", path.display(), candidates.len());
        }
        let records: Vec<_> = candidates.into_iter().map(|((chr,pos),a)| {
            let r = self.genome.base(chr,pos).unwrap();
            let id = VcfReadOptions::fallback_name(&self.genome.chr_names[chr],pos,r,&[a]);
            RawSnpRecord::new(chr,pos,r,&[a],&id,&id)
        }).collect();
        let known: BTreeSet<_> = if let Some(path) = known {
            VcfReadOptions::read_path(path, &self.genome.name_to_id, &VcfReadOptions { pass_only: false, ..Default::default() })?.into_iter()
                .flat_map(|r| r.alternates.into_iter().map(move |a| (r.chr_id,r.pos0,r.reference,a))).collect()
        } else { BTreeSet::new() };
        let omm = annotation.map(ommverse::Ommverse::load).transpose()?;
        let mut writer = SnpVcfWriter::new(out,&self.genome,&[])?;
        for record in records {
            let site = (record.chr_id,record.pos0);
            let alt = record.alternates[0];
            let chr = &self.genome.chr_names[site.0];
            let context: String = (-(i64::from(self.options.context_before))..=i64::from(self.options.context_after)).map(|d| {
                u32::try_from(i64::from(site.1)+d).ok().and_then(|p| self.genome.base(site.0,p)).unwrap_or(b'N') as char
            }).collect();
            let tx = if let Some(omm) = &omm { omm.variant_contexts(chr,site.1,record.reference,self.options.context_before,self.options.context_after)? } else { Vec::new() };
            writer.write(&record,&[],&context,known.contains(&(site.0,site.1,record.reference,alt)),&tx)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn substitution_selection() {
        let s = ScanOptions::parse_substitutions(&["C:T".into(), "G:A".into()]).unwrap();
        assert!(s.contains(&(b'C',b'T')));
        assert!(ScanOptions::parse_substitutions(&["C:C".into()]).is_err());
    }
}
