use anyhow::{Context, Result, ensure};
use bam_tide::quantification::bam_collector::read_group::ReadGroup;
use rust_htslib::bam::{self, Read};
use snp_index::{AlignedRead, Genome, RawSnpRecord, SnpVcfReader, VcfReadOptions};
use snp_index::discovery::{DiscoveryQuality, FragmentObservation, Site, base_index};
use snp_index::vcf::SnpVcfWriter;
use std::{collections::{BTreeMap, BTreeSet, HashSet}, path::Path};

pub struct ScanOptions {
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
            ensure!(b.len() == 3 && b[1] == b':' && base_index(b[0]).is_some() && base_index(b[2]).is_some() && b[0] != b[2], "invalid substitution {s}; expected C:T");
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
pub struct Scanner { genome: Genome, options: ScanOptions }
impl Scanner {
    pub fn new(reference: &Path, options: ScanOptions) -> Result<Self> { Ok(Self { genome: Genome::from_fasta(reference)?, options }) }
    fn fragments(&self, path: &Path, mut consume: impl FnMut(BTreeMap<Site, FragmentObservation>) -> Result<()>) -> Result<()> {
        let mut reader = bam::Reader::from_path(path)?;
        let mut mapping = Vec::new();
        for (tid, name) in reader.header().target_names().iter().enumerate() {
            let name = std::str::from_utf8(name)?;
            let id = self.genome.chr_id(name).with_context(|| format!("BAM contig {name} absent from reference"))?;
            ensure!(reader.header().target_len(tid as u32) == self.genome.chr_len(id).map(u64::from), "reference length mismatch for {name}");
            mapping.push(id);
        }
        let mut group: Option<ReadGroup> = None;
        // Explicitly verify collation rather than silently double-count separated mates.
        let mut seen = HashSet::new();
        for record in reader.records() {
            let record = record?;
            if group.as_ref().is_some_and(|g| g.qname() != record.qname()) {
                let g = group.take().unwrap();
                seen.insert(g.qname().to_vec());
                consume(self.resolve(&g, &mapping)?)?;
            }
            if let Some(g) = group.as_mut() { g.push(record)?; }
            else {
                ensure!(!seen.contains(record.qname()), "non-collated BAM {}; use samtools collate or sort -n", path.display());
                group = Some(ReadGroup::new(record));
            }
        }
        if let Some(g) = group { consume(self.resolve(&g, &mapping)?)?; }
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
    pub fn run(&self, paths: &[&Path], out: &Path, annotation: Option<&Path>, known: Option<&Path>) -> Result<()> {
        let mut candidates = BTreeSet::new();
        let mut names = Vec::new();
        for path in paths {
            let name = path.file_stem().and_then(|x| x.to_str()).context("invalid sample filename")?.to_owned();
            ensure!(!names.contains(&name) && !name.chars().any(char::is_whitespace), "duplicate or invalid sample name {name}");
            names.push(name);
            // Keep eligible depth and error expectation even before the first ALT.
            // Otherwise a late-discovered candidate would lose earlier REF evidence.
            let mut sites = BTreeMap::<Site, DiscoveryCounts>::new();
            self.fragments(path, |obs| {
                for (site, o) in obs {
                    if let Some((base, q)) = o.accepted {
                        let counts = sites.entry(site).or_default();
                        counts.depth += 1;
                        counts.expected_errors += 10f64.powf(-f64::from(q) / 10.0);
                        let reference = self.genome.base(site.0, site.1).unwrap();
                        if self.options.accepts(reference, base) {
                            counts.alt[base_index(base).unwrap()] += 1;
                        }
                    }
                }
                Ok(())
            })?;
            for (site, counts) in sites {
                if counts.depth < self.options.min_depth { continue; }
                for (i, alt) in b"ACGT".iter().copied().enumerate() {
                    let n = counts.alt[i];
                    if n >= self.options.min_alt && counts.error_bound(n) <= self.options.max_error {
                        candidates.insert((site, alt));
                    }
                }
            }
            eprintln!("{}: {} union candidates", path.display(), candidates.len());
        }
        let records: Vec<_> = candidates.into_iter().map(|((chr,pos),a)| {
            let r = self.genome.base(chr,pos).unwrap();
            let id = SnpVcfReader::fallback_name(&self.genome.chr_names[chr],pos,r,&[a]);
            RawSnpRecord::new(chr,pos,r,&[a],&id,&id)
        }).collect();
        let known: BTreeSet<_> = if let Some(path) = known {
            SnpVcfReader::read_path(path, &self.genome.name_to_id, &VcfReadOptions { pass_only: false, ..Default::default() })?.into_iter()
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
