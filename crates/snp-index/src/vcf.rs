//! VCF/BCF parsing for `snp-index`.
//!
//! This module reads variant files and converts accepted SNV records into a
//! small intermediate representation. It does not build bins and it does not
//! inspect BAM reads.

use anyhow::{Context, Result};
use rust_htslib::bcf;
use rust_htslib::bcf::Read as BcfRead;
use std::collections::HashMap;
use std::path::Path;

/// One raw SNP record parsed from a VCF/BCF file.
///
/// Coordinates are already converted to 0-based Rust/internal coordinates.
/// `chr_id` must refer to the chromosome id space provided by the caller,
/// typically derived from the BAM header.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RawSnpRecord {
    pub vcf_id: String,
    pub chr_id: usize,
    pub pos0: u32,
    pub reference: u8,
    pub alternates: Vec<u8>,
    pub name: String,
}

impl RawSnpRecord {
    pub fn new(
        chr_id: usize,
        pos0: u32,
        reference: u8,
        alternates: &[u8],
        name: &str,
        vcf_id: &str,
    ) -> Self {
        Self {
            vcf_id: vcf_id.to_string(),
            chr_id,
            pos0,
            reference,
            alternates: alternates.to_vec(),
            name: name.to_string(),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SnpLocus {
    pub id: usize,
    pub chr_id: usize,
    pub pos0: u32,
    pub reference: u8,
    pub alternates: Vec<u8>,
    pub name: String,
    pub vcf_id: String,
}

/// Options controlling which VCF/BCF records are accepted.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct VcfReadOptions {
    /// Keep only records with FILTER=PASS or no FILTER.
    pub pass_only: bool,

    /// Keep only simple SNVs: REF length 1 and all ALT alleles length 1.
    pub snps_only: bool,

    /// Keep only canonical A/C/G/T REF and ALT bases.
    pub acgt_only: bool,
}

impl Default for VcfReadOptions {
    /// Return strict defaults suitable for single-cell SNP counting.
    fn default() -> Self {
        Self {
            pass_only: true,
            snps_only: true,
            acgt_only: true,
        }
    }
}

/// Reader/converter for VCF/BCF SNP files.
pub struct SnpVcfReader;

impl SnpVcfReader {
    /// Read a VCF/BCF file and return accepted SNP records.
    ///
    /// `chr_map` translates VCF chromosome names into your internal chromosome
    /// ids. In your case this should normally come from the BAM header.
    ///
    /// Supported by htslib:
    /// - `.vcf`
    /// - `.vcf.gz` if bgzip-compressed
    /// - `.bcf`
    pub fn read_path<P: AsRef<Path>>(
        path: P,
        chr_map: &HashMap<String, usize>,
        options: &VcfReadOptions,
    ) -> Result<Vec<RawSnpRecord>> {
        let path_ref = path.as_ref();

        let mut reader = bcf::Reader::from_path(path_ref)
            .with_context(|| format!("failed to open VCF/BCF file {}", path_ref.display()))?;

        let header = reader.header().clone();
        let mut records = Vec::new();

        for rec_result in reader.records() {
            let record = rec_result.with_context(|| {
                format!("failed to read VCF/BCF record from {}", path_ref.display())
            })?;

            if let Some(raw) = Self::convert_record(&record, &header, chr_map, options)? {
                records.push(raw);
            }
        }

        Ok(records)
    }

    /// Convert one htslib BCF record into a raw SNP record.
    ///
    /// Returns `Ok(None)` when the record should simply be skipped.
    pub fn convert_record(
        record: &bcf::Record,
        header: &bcf::header::HeaderView,
        chr_map: &HashMap<String, usize>,
        options: &VcfReadOptions,
    ) -> Result<Option<RawSnpRecord>> {
        if options.pass_only && !Self::record_is_pass(record) {
            return Ok(None);
        }

        let rid = match record.rid() {
            Some(rid) => rid,
            None => return Ok(None),
        };

        let chr_name = std::str::from_utf8(header.rid2name(rid)?)
            .context("VCF/BCF chromosome name is not valid UTF-8")?;

        let chr_id = match chr_map.get(chr_name) {
            Some(chr_id) => *chr_id,
            None => return Ok(None),
        };

        let pos0 = match Self::record_pos0(record) {
            Some(pos0) => pos0,
            None => return Ok(None),
        };

        let alleles = record.alleles();
        let (reference, alternates) = match Self::parse_alleles(&alleles, options) {
            Some(parsed) => parsed,
            None => return Ok(None),
        };

        let name = Self::record_name(record, chr_name, pos0, reference, &alternates);

        let vcf_id = match std::str::from_utf8(&record.id()) {
            Ok(s) if !s.is_empty() && s != "." => s.to_owned(),
            _ => format!(
                "{}:{}:{}>{}",
                chr_name,
                pos0 + 1,
                reference as char,
                alternates.iter().map(|a| *a as char).collect::<String>()
            ),
        };

        Ok(Some(RawSnpRecord {
            vcf_id,
            chr_id,
            pos0,
            reference,
            alternates,
            name,
        }))
    }

    /// Return the 0-based record position, or `None` for invalid negative positions.
    pub fn record_pos0(record: &bcf::Record) -> Option<u32> {
        let pos = record.pos();

        if pos < 0 { None } else { Some(pos as u32) }
    }

    /// Parse REF and ALT alleles according to the supplied options.
    ///
    /// This currently focuses on SNVs. With default options:
    /// - REF must have length 1
    /// - every ALT must have length 1
    /// - all bases must be A/C/G/T
    pub fn parse_alleles(alleles: &[&[u8]], options: &VcfReadOptions) -> Option<(u8, Vec<u8>)> {
        if alleles.len() < 2 {
            return None;
        }

        let reference = alleles[0];

        if options.snps_only && reference.len() != 1 {
            return None;
        }

        if reference.is_empty() {
            return None;
        }

        let reference_base = reference[0].to_ascii_uppercase();

        if options.acgt_only && !Self::is_acgt(reference_base) {
            return None;
        }

        let mut alternates = Vec::with_capacity(alleles.len() - 1);

        for alt in &alleles[1..] {
            if alt.is_empty() {
                continue;
            }

            if options.snps_only && alt.len() != 1 {
                return None;
            }

            let alt_base = alt[0].to_ascii_uppercase();

            if options.acgt_only && !Self::is_acgt(alt_base) {
                return None;
            }

            alternates.push(alt_base);
        }

        if alternates.is_empty() {
            None
        } else {
            Some((reference_base, alternates))
        }
    }

    /// Check whether a VCF/BCF record passes filtering.
    ///
    /// Records with explicit `PASS` are accepted.
    /// Records with no FILTER values are also accepted.
    pub fn record_is_pass(record: &bcf::Record) -> bool {
        record.has_filter(&b"PASS"[..]) || record.filters().next().is_none()
    }

    /// Build a stable feature name for a SNP.
    ///
    /// If the VCF ID field is present and not `.`, that ID is used.
    /// Otherwise a coordinate-based name is generated using VCF-style 1-based
    /// coordinates:
    ///
    /// `chr17:7673803:C>T`
    pub fn record_name(
        record: &bcf::Record,
        chr_name: &str,
        pos0: u32,
        reference: u8,
        alternates: &[u8],
    ) -> String {
        let id = record.id();

        if !id.is_empty()
            && id != b"."
            && let Ok(id_string) = std::str::from_utf8(&id)
        {
            return id_string.to_string();
        }

        Self::fallback_name(chr_name, pos0, reference, alternates)
    }

    /// Build a coordinate/allele fallback name.
    pub fn fallback_name(chr_name: &str, pos0: u32, reference: u8, alternates: &[u8]) -> String {
        let pos1 = pos0 + 1;
        let alt_string = alternates.iter().map(|b| *b as char).collect::<String>();

        format!("{chr_name}:{pos1}:{}>{alt_string}", reference as char)
    }

    /// Return true for canonical DNA bases.
    pub fn is_acgt(base: u8) -> bool {
        matches!(base, b'A' | b'C' | b'G' | b'T')
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_options_are_strict() {
        let options = VcfReadOptions::default();

        assert!(options.pass_only);
        assert!(options.snps_only);
        assert!(options.acgt_only);
    }

    #[test]
    fn is_acgt_accepts_only_canonical_uppercase_bases() {
        assert!(SnpVcfReader::is_acgt(b'A'));
        assert!(SnpVcfReader::is_acgt(b'C'));
        assert!(SnpVcfReader::is_acgt(b'G'));
        assert!(SnpVcfReader::is_acgt(b'T'));

        assert!(!SnpVcfReader::is_acgt(b'N'));
        assert!(!SnpVcfReader::is_acgt(b'a'));
        assert!(!SnpVcfReader::is_acgt(b'-'));
    }

    #[test]
    fn parse_alleles_accepts_simple_snv() {
        let options = VcfReadOptions::default();
        let alleles: Vec<&[u8]> = vec![b"C", b"T"];

        let parsed = SnpVcfReader::parse_alleles(&alleles, &options).unwrap();

        assert_eq!(parsed.0, b'C');
        assert_eq!(parsed.1, vec![b'T']);
    }

    #[test]
    fn parse_alleles_uppercases_bases() {
        let options = VcfReadOptions::default();
        let alleles: Vec<&[u8]> = vec![b"c", b"t"];

        let parsed = SnpVcfReader::parse_alleles(&alleles, &options).unwrap();

        assert_eq!(parsed.0, b'C');
        assert_eq!(parsed.1, vec![b'T']);
    }

    #[test]
    fn parse_alleles_accepts_multiallelic_snv() {
        let options = VcfReadOptions::default();
        let alleles: Vec<&[u8]> = vec![b"G", b"A", b"T"];

        let parsed = SnpVcfReader::parse_alleles(&alleles, &options).unwrap();

        assert_eq!(parsed.0, b'G');
        assert_eq!(parsed.1, vec![b'A', b'T']);
    }

    #[test]
    fn parse_alleles_rejects_indel_with_default_options() {
        let options = VcfReadOptions::default();
        let alleles: Vec<&[u8]> = vec![b"A", b"AT"];

        assert!(SnpVcfReader::parse_alleles(&alleles, &options).is_none());
    }

    #[test]
    fn parse_alleles_rejects_non_acgt_with_default_options() {
        let options = VcfReadOptions::default();
        let alleles: Vec<&[u8]> = vec![b"N", b"T"];

        assert!(SnpVcfReader::parse_alleles(&alleles, &options).is_none());
    }

    #[test]
    fn parse_alleles_can_allow_non_snp_lengths() {
        let options = VcfReadOptions {
            pass_only: true,
            snps_only: false,
            acgt_only: true,
        };

        let alleles: Vec<&[u8]> = vec![b"A", b"AT"];

        let parsed = SnpVcfReader::parse_alleles(&alleles, &options).unwrap();

        assert_eq!(parsed.0, b'A');
        assert_eq!(parsed.1, vec![b'A']);
    }

    #[test]
    fn fallback_name_uses_one_based_position() {
        let name = SnpVcfReader::fallback_name("chr17", 7673802, b'C', b"T");

        assert_eq!(name, "chr17:7673803:C>T");
    }

    #[test]
    fn fallback_name_handles_multiallelic_alt_string() {
        let name = SnpVcfReader::fallback_name("chr1", 99, b'G', b"AT");

        assert_eq!(name, "chr1:100:G>AT");
    }
}

/// Multi-sample discovery VCF writer; counts are fragment-level unless marked RAW.
pub struct SnpVcfWriter {
    writer: bcf::Writer,
    samples: usize,
}
impl SnpVcfWriter {
    pub fn new(path: impl AsRef<Path>, genome: &crate::Genome, samples: &[String]) -> Result<Self> {
        let mut header = bcf::Header::new();
        for (name, seq) in genome.chr_names.iter().zip(&genome.seqs) {
            header.push_record(format!("##contig=<ID={name},length={}>", seq.len()).as_bytes());
        }
        for line in [
            "##INFO=<ID=CTX,Number=1,Type=String,Description=\"Genomic reference context\">",
            "##INFO=<ID=KNOWN,Number=0,Type=Flag,Description=\"Exact known variant overlap\">",
            "##INFO=<ID=TX,Number=.,Type=String,Description=\"Transcript|strand|position1|context\">",
            "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Filtered fragment allele depths\">",
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Filtered canonical fragment depth\">",
            "##FORMAT=<ID=BC,Number=4,Type=Integer,Description=\"Filtered A C G T counts\">",
            "##FORMAT=<ID=RAW_BC,Number=4,Type=Integer,Description=\"Raw primary read A C G T counts\">",
            "##FORMAT=<ID=DUP,Number=1,Type=Integer,Description=\"Duplicate read observations\">",
            "##FORMAT=<ID=CONFLICT,Number=1,Type=Integer,Description=\"Conflicting eligible fragments\">",
            "##FORMAT=<ID=FRAG,Number=1,Type=Integer,Description=\"Raw covering fragments\">",
            "##FORMAT=<ID=EP,Number=1,Type=Float,Description=\"Nominal independent base error upper bound\">",
        ] { header.push_record(line.as_bytes()); }
        for sample in samples { header.push_sample(sample.as_bytes()); }
        let path = path.as_ref();
        let format = if path.extension().is_some_and(|x| x == "bcf") { bcf::Format::Bcf } else { bcf::Format::Vcf };
        let uncompressed = !path.extension().is_some_and(|x| x == "gz" || x == "bcf");
        Ok(Self { writer: bcf::Writer::from_path(path, &header, uncompressed, format)?, samples: samples.len() })
    }
    pub fn write(&mut self, site: &RawSnpRecord, evidence: &[crate::discovery::SiteEvidence],
                 context: &str, known: bool, transcripts: &[String]) -> Result<()> {
        use crate::discovery::base_index;
        anyhow::ensure!(evidence.len() == self.samples && site.alternates.len() == 1, "invalid sample count or non-biallelic site");
        let r = base_index(site.reference).context("invalid REF")?;
        let a = base_index(site.alternates[0]).context("invalid ALT")?;
        let mut record = self.writer.empty_record();
        record.set_rid(Some(u32::try_from(site.chr_id)?));
        record.set_pos(i64::from(site.pos0));
        record.set_id(site.vcf_id.as_bytes())?;
        record.set_alleles(&[&[site.reference], &site.alternates])?;
        record.set_qual(<f32 as bcf::record::Numeric>::missing());
        record.set_filters(&[&b"PASS"[..]])?;
        record.push_info_string(b"CTX", &[context.as_bytes()])?;
        if known { record.push_info_flag(b"KNOWN")?; }
        if !transcripts.is_empty() { record.push_info_string(b"TX", &transcripts.iter().map(|s| s.as_bytes()).collect::<Vec<_>>())?; }
        if evidence.is_empty() {
            self.writer.write(&record)?;
            return Ok(());
        }
        let mut ad = Vec::new(); let mut dp = Vec::new(); let mut bc = Vec::new(); let mut raw = Vec::new();
        let mut dup = Vec::new(); let mut conflict = Vec::new(); let mut frag = Vec::new(); let mut ep = Vec::new();
        for e in evidence {
            ad.extend([i32::try_from(e.filtered[r])?, i32::try_from(e.filtered[a])?]);
            dp.push(i32::try_from(e.depth())?);
            for n in e.filtered { bc.push(i32::try_from(n)?); }
            for n in e.raw { raw.push(i32::try_from(n)?); }
            dup.push(i32::try_from(e.duplicates)?); conflict.push(i32::try_from(e.conflicts)?);
            frag.push(i32::try_from(e.fragments)?); ep.push(e.error_bound(e.filtered[a]) as f32);
        }
        for (tag, values) in [(b"AD".as_slice(), ad), (b"DP", dp), (b"BC", bc), (b"RAW_BC", raw), (b"DUP", dup), (b"CONFLICT", conflict), (b"FRAG", frag)] {
            record.push_format_integer(tag, &values)?;
        }
        record.push_format_float(b"EP", &ep)?;
        self.writer.write(&record)?;
        Ok(())
    }
}
