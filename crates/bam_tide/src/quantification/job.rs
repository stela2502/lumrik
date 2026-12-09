//job.rs
use anyhow::{Context, Result};
use rust_htslib::bam::record::{Aux, Cigar};
use rust_htslib::bam::{HeaderView, Record};

use crate::core::ref_block::record_to_blocks;
use gtf_splice_index::types::RefBlock;
use gtf_splice_index::{SplicedRead, Strand};

use int_to_dna::int_to_dna::IntToDna;

use run_stats::RunStats;
use snp_index::{AlignedRead, Genome, RefineOptions, SnpIndex};

use read_tag_table::ReadTagTable;

#[derive(Clone)]
pub struct Job {
    pub cell: u64,
    pub umi: u64,
    pub spliced: SplicedRead,

    /// Refined/cleaned read used for SNP matching.
    ///
    /// Currently created when genome/SNP support is active.
    pub aligned: Option<AlignedRead>,
}

pub struct JobBuilder<'a> {
    header: &'a HeaderView,
    chr_map: &'a std::collections::HashMap<String, usize>,
    genome: Option<&'a Genome>,
    snp: Option<&'a SnpIndex>,
    read_tag_table: Option<&'a ReadTagTable>,

    cell_tag: [u8; 2],
    umi_tag: [u8; 2],

    min_mapq: u8,
    read1_only: bool,
    refine_against_genome: bool,
}

impl<'a> JobBuilder<'a> {
    pub fn new(
        header: &'a HeaderView,
        chr_map: &'a std::collections::HashMap<String, usize>,
        cell_tag: [u8; 2],
        umi_tag: [u8; 2],
    ) -> Self {
        Self {
            header,
            chr_map,
            genome: None,
            snp: None,
            read_tag_table: None,
            cell_tag,
            umi_tag,
            min_mapq: 0,
            read1_only: false,
            refine_against_genome: false,
        }
    }

    pub fn with_genome(mut self, genome: Option<&'a Genome>, refine_against_genome: bool) -> Self {
        self.genome = genome;
        self.refine_against_genome = refine_against_genome;
        self
    }

    pub fn with_snp_index(mut self, snp: Option<&'a SnpIndex>) -> Self {
        self.snp = snp;
        self
    }

    pub fn with_read_tag_table(mut self, table: Option<&'a ReadTagTable>) -> Self {
        self.read_tag_table = table;
        self
    }

    pub fn with_min_mapq(mut self, min_mapq: u8) -> Self {
        self.min_mapq = min_mapq;
        self
    }

    pub fn read1_only(mut self, read1_only: bool) -> Self {
        self.read1_only = read1_only;
        self
    }

    pub fn build(&self, rec: &Record, report: &mut RunStats) -> Result<Option<Job>> {
        if !self.passes_initial_filters(rec, report) {
            return Ok(None);
        }

        let (cb_raw, ub) = if let Some(read_tag_table) = self.read_tag_table {
            let read_id =
                std::str::from_utf8(rec.qname()).context("Invalid BAM read name / qname")?;

            match read_tag_table.cell_umi_for_read(read_id) {
                Some((cell, umi)) => {
                    report.report("cell_umi from read-tag table");
                    (cell.to_string(), umi.to_string())
                }
                None => {
                    report.report("read not in read-tag table");
                    return Ok(None);
                }
            }
        } else {
            let cb_raw = match Self::aux_tag_str(rec, self.cell_tag) {
                Some(v) => v,
                None => {
                    report.report(&format!(
                        "no {} tag",
                        String::from_utf8_lossy(&self.cell_tag)
                    ));
                    return Ok(None);
                }
            };

            let ub = match Self::aux_tag_str(rec, self.umi_tag) {
                Some(v) => v,
                None => {
                    report.report(&format!(
                        "no {} tag",
                        String::from_utf8_lossy(&self.umi_tag)
                    ));
                    return Ok(None);
                }
            };

            report.report("cell_umi from BAM tags");
            (cb_raw.to_string(), ub.to_string())
        };

        let cb = Self::normalize_10x_barcode(&cb_raw);

        let cell = match Self::dna_to_u64(cb) {
            Some(v) => v,
            None => {
                report.report("invalid CB");
                return Ok(None);
            }
        };

        let umi = match Self::dna_to_u64(&ub) {
            Some(v) => v,
            None => {
                report.report("invalid UB");
                return Ok(None);
            }
        };

        self.build_filtered_with_identity(rec, report, cell, umi)
    }

    /// Build a quantification job with an identity that has already been
    /// resolved by the read grammar. This is used for unbarcoded/NONE BAM
    /// fragments, where CELL/UMI aux tags do not exist by definition.
    pub fn build_with_identity(
        &self,
        rec: &Record,
        report: &mut RunStats,
        cell: u64,
        umi: u64,
    ) -> Result<Option<Job>> {
        if !self.passes_initial_filters(rec, report) {
            return Ok(None);
        }
        self.build_filtered_with_identity(rec, report, cell, umi)
    }

    fn passes_initial_filters(&self, rec: &Record, report: &mut RunStats) -> bool {
        if rec.is_unmapped() {
            report.report("unmapped");
            return false;
        }
        if rec.mapq() < self.min_mapq {
            report.report("mapq failed");
            return false;
        }
        if rec.is_secondary() || rec.is_supplementary() {
            report.report("secondary or supplementary");
            return false;
        }
        if self.read1_only && !rec.is_first_in_template() {
            report.report("read!=1");
            return false;
        }
        true
    }

    fn build_filtered_with_identity(
        &self,
        rec: &Record,
        report: &mut RunStats,
        cell: u64,
        umi: u64,
    ) -> Result<Option<Job>> {
        let tid = rec.tid();

        if tid < 0 {
            report.report("tid below 0");
            return Ok(None);
        }

        let chr_name = std::str::from_utf8(self.header.tid2name(tid as u32))
            .context("Invalid chromosome name in BAM header")?;

        let chr_id = match self.fuzzy_chr_id(chr_name) {
            Some(id) => id,
            None => {
                report.report(&format!("contig absent from splice index: {chr_name}"));
                return Ok(None);
            }
        };

        let spliced = match Self::record_to_spliced_read(rec, chr_id) {
            Some(v) => v,
            None => {
                report.report("no ref blocks");
                return Ok(None);
            }
        };

        let aligned = self.build_aligned_read(rec, chr_name);

        Ok(Some(Job {
            cell,
            umi,
            spliced,
            aligned,
        }))
    }

    fn fuzzy_chr_id(&self, chr_name: &str) -> Option<usize> {
        if let Some(&id) = self.chr_map.get(chr_name) {
            return Some(id);
        }

        if let Some(stripped) = chr_name.strip_prefix("chr") {
            if let Some(&id) = self.chr_map.get(stripped) {
                return Some(id);
            }

            if stripped == "M" {
                if let Some(&id) = self.chr_map.get("MT") {
                    return Some(id);
                }
            }
        } else {
            let with_chr = format!("chr{chr_name}");

            if let Some(&id) = self.chr_map.get(&with_chr) {
                return Some(id);
            }

            match chr_name {
                "MT" => {
                    if let Some(&id) = self.chr_map.get("chrM") {
                        return Some(id);
                    }
                    if let Some(&id) = self.chr_map.get("M") {
                        return Some(id);
                    }
                }
                "M" => {
                    if let Some(&id) = self.chr_map.get("chrM") {
                        return Some(id);
                    }
                    if let Some(&id) = self.chr_map.get("MT") {
                        return Some(id);
                    }
                }
                _ => {}
            }
        }

        None
    }

    fn build_aligned_read(&self, rec: &Record, chr_name: &str) -> Option<AlignedRead> {
        // AlignedRead owns copies of sequence, qualities, and CIGAR-derived
        // operations. It is consumed only by the SNP side-channel, so building
        // it merely because a genome FASTA was supplied wastes substantial
        // memory during ordinary gene/transcript quantification.
        let snp = self.snp?;
        let chr_id = snp.chr_id(chr_name)?;

        let mut read = AlignedRead::from_record(rec, chr_id);

        if let Some(genome) = self.genome
            && self.refine_against_genome
        {
            read.refine_against_genome(genome, RefineOptions::default());
        }

        Some(read)
    }

    fn aux_tag_str(rec: &Record, tag: [u8; 2]) -> Option<&str> {
        match rec.aux(&tag).ok()? {
            Aux::String(s) => Some(s),
            _ => None,
        }
    }

    fn normalize_10x_barcode(cb: &str) -> &str {
        match cb.split_once('-') {
            Some((core, _)) => core,
            None => cb,
        }
    }

    /// a temporary bugfid for the https://github.com/imallona/rock_roi_method
    /// pile of crap - sorry
    fn normalize_rock_roi(raw: &str) -> String {
        raw.chars()
            .filter(|c| *c != '_' && *c != '-')
            .collect::<String>()
    }

    fn dna_to_u64(seq: &str) -> Option<u64> {
        let seq = Self::normalize_rock_roi(seq);

        if !seq.bytes().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')) {
            return None;
        }

        let tool = IntToDna::new(seq.as_bytes());
        Some(tool.into_u64())
    }

    fn record_to_spliced_read(rec: &Record, chr_id: usize) -> Option<SplicedRead> {
        let blocks: Vec<RefBlock> = record_to_blocks(rec);

        if blocks.is_empty() {
            return None;
        }

        let strand = if rec.is_reverse() {
            Strand::Minus
        } else {
            Strand::Plus
        };

        let mut spliced = SplicedRead::new(chr_id, strand, blocks);
        // Extract junctions from the original CIGAR, not the block gaps:
        // deletions (D) and distinct alignments never establish a splice.
        let mut pos = rec.pos() as u64;
        for op in rec.cigar().iter() {
            match *op {
                Cigar::RefSkip(n) => {
                    let end = pos + n as u64;
                    if end <= u32::MAX as u64 && n > 0 {
                        spliced.junctions.push((pos as u32, end as u32));
                    }
                    pos = end;
                }
                Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) | Cigar::Del(n) => {
                    pos += n as u64
                }
                _ => {}
            }
        }
        spliced.finalize();

        Some(spliced)
    }
}

#[cfg(test)]
mod splice_stress_tests {
    use super::*;
    use rust_htslib::bam::record::CigarString;
    use scdata::UmiCoverageRange;

    fn evidence(cigar: Vec<Cigar>, start: i64) -> UmiCoverageRange {
        let mut rec = Record::new();
        rec.set_pos(start);
        rec.set_cigar(Some(&CigarString(cigar)));
        let read = JobBuilder::record_to_spliced_read(&rec, 0).unwrap();
        let mut coverage = UmiCoverageRange::default();
        coverage.observe_blocks(
            &read
                .blocks
                .iter()
                .map(|b| (b.start, b.end))
                .collect::<Vec<_>>(),
        );
        for (donor, acceptor) in read.junctions {
            coverage.observe_junction(donor, acceptor);
        }
        coverage
    }

    #[test]
    fn splice_stress_imperfect_alignments() {
        use Cigar::*;
        let cases = [
            (
                "clean",
                vec![Match(50), RefSkip(304), Match(50)],
                vec![(150, 454)],
            ),
            (
                "left deletion",
                vec![Match(50), Del(1), RefSkip(304), Match(50)],
                vec![(151, 455)],
            ),
            (
                "right deletion",
                vec![Match(50), RefSkip(304), Del(1), Match(50)],
                vec![(150, 454)],
            ),
            (
                "both deletions",
                vec![Match(50), Del(1), RefSkip(304), Del(2), Match(50)],
                vec![(151, 455)],
            ),
            (
                "left insertion",
                vec![Match(50), Ins(1), RefSkip(304), Match(50)],
                vec![(150, 454)],
            ),
            (
                "right insertion",
                vec![Match(50), RefSkip(304), Ins(2), Match(50)],
                vec![(150, 454)],
            ),
            (
                "mismatch",
                vec![Equal(49), Diff(1), RefSkip(304), Match(50)],
                vec![(150, 454)],
            ),
            (
                "clipping",
                vec![SoftClip(5), Match(50), RefSkip(304), Match(50), SoftClip(5)],
                vec![(150, 454)],
            ),
            (
                "microexon",
                vec![Match(50), RefSkip(304), Match(2), RefSkip(500), Match(50)],
                vec![(150, 454), (456, 956)],
            ),
            ("small deletion", vec![Match(50), Del(2), Match(50)], vec![]),
        ];
        for (name, cigar, expected) in cases {
            assert_eq!(evidence(cigar, 100).junctions, expected, "{name}");
        }
    }

    #[test]
    fn splice_stress_merge_reads() {
        use Cigar::*;
        let mut a = evidence(vec![Match(50)], 100);
        a.merge(&evidence(vec![Match(50)], 454));
        assert!(a.junctions.is_empty());
        assert!(!a.bypasses(200, 250));
        let spliced = evidence(vec![Match(50), Del(1), RefSkip(304), Match(50)], 100);
        a.merge(&spliced);
        a.merge(&spliced);
        assert_eq!(a.junctions, vec![(151, 455)]);
        assert!(a.bypasses(200, 250));
    }

    fn parsed(cigar: Vec<Cigar>, reverse: bool) -> SplicedRead {
        let mut rec = Record::new();
        rec.set_pos(100);
        rec.set_cigar(Some(&CigarString(cigar)));
        if reverse {
            rec.set_flags(16);
        }
        JobBuilder::record_to_spliced_read(&rec, 0).unwrap()
    }

    fn reference(strand: Strand) -> gtf_splice_index::Transcript {
        let mut tx = gtf_splice_index::Transcript::new(0, 0, "tx", 0, strand);
        tx.add_exon(RefBlock::new(100, 150));
        tx.add_exon(RefBlock::new(454, 504));
        tx.finalize();
        tx
    }

    #[test]
    fn splice_stress_combined_errors_and_strands() {
        use Cigar::*;
        for reverse in [false, true] {
            let read = parsed(
                vec![
                    SoftClip(3),
                    Equal(48),
                    Diff(1),
                    Del(1),
                    Ins(2),
                    RefSkip(304),
                    Ins(1),
                    Del(2),
                    Diff(1),
                    Match(47),
                ],
                reverse,
            );
            assert_eq!(read.junctions, vec![(150, 454)]);
            assert_eq!(
                read.strand,
                if reverse { Strand::Minus } else { Strand::Plus }
            );
        }
    }

    #[test]
    fn splice_stress_annotation_boundary_grid() {
        use Cigar::*;
        use gtf_splice_index::{MatchClass, MatchOptions};
        let mut failures = Vec::new();
        for reverse in [false, true] {
            let tx = reference(if reverse { Strand::Minus } else { Strand::Plus });
            for left in -5i32..=5 {
                for right in -5i32..=5 {
                    let read = parsed(
                        vec![
                            Match((50 + left) as u32),
                            RefSkip((304 + right - left) as u32),
                            Match((50 - right) as u32),
                        ],
                        reverse,
                    );
                    assert_eq!(
                        read.junctions,
                        vec![((150 + left) as u32, (454 + right) as u32)]
                    );
                    let hit = tx.match_spliced_read(&read, MatchOptions::default());
                    if !matches!(
                        hit.class,
                        MatchClass::Compatible | MatchClass::ExactJunctionChain
                    ) {
                        failures.push(format!(
                            "reverse={reverse} left={left} right={right}: {:?}",
                            hit.class
                        ));
                    }
                }
            }
        }
        assert!(
            failures.is_empty(),
            "{} incompatible placements:\n{}",
            failures.len(),
            failures
                .iter()
                .take(8)
                .cloned()
                .collect::<Vec<_>>()
                .join("\n")
        );
    }

    #[test]
    fn splice_stress_deletion_annotation() {
        use Cigar::*;
        use gtf_splice_index::{MatchClass, MatchOptions};
        let tx = reference(Strand::Plus);
        let read = parsed(vec![Match(50), Del(304), Match(50)], false);
        assert!(read.junctions.is_empty(), "D is not raw N evidence");
        let hit = tx.match_spliced_read(&read, MatchOptions::default());
        assert!(matches!(
            hit.class,
            MatchClass::Compatible | MatchClass::ExactJunctionChain
        ));
        let unannotated = parsed(vec![Match(30), Del(324), Match(50)], false);
        let hit = tx.match_spliced_read(&unannotated, MatchOptions::default());
        assert!(!matches!(hit.class, MatchClass::ExactJunctionChain));
    }
}
