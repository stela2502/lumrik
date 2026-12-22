//chunk_processor.rs
use anyhow::Result;
use crate::summary_table::CoverageCounts;
use std::time::Instant;
use std::sync::Once;
use gtf_splice_index::{GeneExonCatalog, MatchOptions, SpliceIndex, SpliceMatchMode};
use crate::fragment_processing::DataCollector;
use run_stats::RunStats;

use crate::quantification::job::Job;
use crate::quantification::processor_options::ProcessorOptions;
use crate::quantification::snp::SnpSideChannel;
use scdata::SnpUmiEvidence;
use crate::quantification::new_transcript_data::NewTranscriptData;

pub struct ChunkProcessor<'a> {
    idx: &'a SpliceIndex,
    exon_catalogs: Vec<GeneExonCatalog>,
    gene_lengths: Vec<u64>,
    snp: Option<&'a SnpSideChannel>,
    #[allow(dead_code)]
    match_opts: MatchOptions,
    #[allow(dead_code)]
    config: ProcessorOptions,
}

impl<'a> ChunkProcessor<'a> {
    pub fn new(
        idx: &'a SpliceIndex,
        snp: Option<&'a SnpSideChannel>,
        match_opts: MatchOptions,
        config: ProcessorOptions,
    ) -> Self {
        static HOLES_WARNING: Once = Once::new();
        if idx.match_mode() == SpliceMatchMode::Transcript {
            HOLES_WARNING.call_once(|| eprintln!(
                "[bam-quant] WARNING: exon/intron evidence is OR-merged per (cell, UMI, gene); holes within one UMI are ignored."
            ));
        }
        let exon_catalogs = (0..idx.genes.len())
            .map(|gene_id| idx.gene_exon_catalog(gene_id).expect("indexed gene"))
            .collect();
        let gene_lengths = crate::summary_table::SummaryTable::new(idx).lengths().to_vec();
        Self {
            idx,
            gene_lengths,
            exon_catalogs,
            snp,
            match_opts,
            config,
        }
    }

    pub fn process_into(
        &self,
        jobs: &[Job],
        novel: &mut NewTranscriptData,
        report: &mut RunStats,
        coverage: &mut CoverageCounts,
    ) -> Result<()> {
        if jobs.is_empty() {
            return Ok(());
        }

        let threads = rayon::current_num_threads().max(1);
        let chunk_size = (jobs.len() / threads).max(10_000);

        report.start_counter();
        report.start_timer("bam_tide/multi_cpu/quantify_chunk");

        let partials = NewTranscriptData::collect_partials_with(
            jobs, chunk_size,
            |len| (
                NewTranscriptData::new(self.idx.bin_width),
                RunStats::new(None, 0.0, len),
                CoverageCounts::new(self.gene_lengths.len()),
            ),
            |(novel, report, coverage), job| {
                report.report("bam_tide/profile/jobs");
                let started = Instant::now();
                let snps = self.add_snp_hits(job, report);
                report.add_timer_duration("bam_tide/profile/snp", started.elapsed());
                novel.collect_gene_evidence(job, self.idx, &self.exon_catalogs,
                    &self.gene_lengths, self.config.require_strand, report, snps, coverage);
                Ok(())
            },
        );

        report.stop_timer("bam_tide/multi_cpu/quantify_chunk");
        report.stop_multi_processor_time();

        report.start_timer("bam_tide/single_cpu/merge_quantification");
        for partial in partials {
            let (partial_novel, partial_report, partial_coverage) = partial?;
            DataCollector::merge(coverage, partial_coverage)?;
            DataCollector::merge(novel, partial_novel)?;
            DataCollector::merge(report, partial_report)?;
        }
        report.stop_timer("bam_tide/single_cpu/merge_quantification");
        report.stop_single_processor_time();

        Ok(())
    }

    fn add_snp_hits(&self, job: &Job, report: &mut RunStats) -> SnpUmiEvidence {
        let Some(snp) = self.snp else {
            return SnpUmiEvidence::default();
        };

        snp.add_hits(job.aligned.as_ref(), report)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use gtf_splice_index::{IdNameKeys, RefBlock, SplicedRead, Strand};
    use std::io::Cursor;

    fn build_chr14_index() -> SpliceIndex {
        let gtf = "\
chr14\tsrc\texon\t101\t150\t.\t+\t.\tgene_id \"G1\"; gene_name \"Gene1\"; transcript_id \"T1\";\n\
chr14\tsrc\texon\t201\t250\t.\t+\t.\tgene_id \"G1\"; gene_name \"Gene1\"; transcript_id \"T1\";\n";

        SpliceIndex::new(100)
            .from_reader(Cursor::new(gtf.as_bytes()), IdNameKeys::default())
            .unwrap()
    }

    fn build_14_index() -> SpliceIndex {
        let gtf = "\
14\tsrc\texon\t101\t150\t.\t+\t.\tgene_id \"G1\"; gene_name \"Gene1\"; transcript_id \"T1\";\n\
14\tsrc\texon\t201\t250\t.\t+\t.\tgene_id \"G1\"; gene_name \"Gene1\"; transcript_id \"T1\";\n";

        SpliceIndex::new(100)
            .from_reader(Cursor::new(gtf.as_bytes()), IdNameKeys::default())
            .unwrap()
    }

    #[test]
    fn novel_exon_skip_is_inserted_and_umi_deduplicated() {
        let gtf = concat!(
            "chr14\tsrc\texon\t101\t150\t.\t+\t.\tgene_id \"G1\"; gene_name \"Gene1\"; transcript_id \"T1\";\n",
            "chr14\tsrc\texon\t201\t250\t.\t+\t.\tgene_id \"G1\"; gene_name \"Gene1\"; transcript_id \"T1\";\n",
            "chr14\tsrc\texon\t301\t350\t.\t+\t.\tgene_id \"G1\"; gene_name \"Gene1\"; transcript_id \"T1\";\n",
        );
        let idx = SpliceIndex::new(100)
            .from_reader(Cursor::new(gtf.as_bytes()), IdNameKeys::default()).unwrap();
        let mut read = SplicedRead::new(idx.chr_id("chr14").unwrap(), Strand::Plus,
            vec![RefBlock::new(110, 150), RefBlock::new(300, 340)]);
        read.finalize();
        let job = Job { cell: 42, umi: 99, spliced: read, aligned: None };
        let processor = ChunkProcessor::new(&idx, None, MatchOptions::default(), ProcessorOptions::default());
        let mut novel = NewTranscriptData::new(idx.bin_width);
        let mut report = RunStats::new(None, 0.0, 2);
        let id = novel.discover_novel(&idx, &processor.match_opts, &job, &idx.transcripts[0], &mut report).unwrap();
        assert_eq!(novel.indexed.index.transcripts[id].primary_name(), Some("Gene1*chr14:150-300*del"));
        novel.add_molecule(id, 42, 99, SnpUmiEvidence::default());
        novel.add_molecule(id, 42, 99, SnpUmiEvidence::default());
        let mut observed = 0;
        novel.indexed.data.for_each_umi(|_, _, _| observed += 1);
        assert_eq!(observed, 1);
    }

    #[test]
    fn novel_name_marks_coding_frameshift_but_not_intron_or_noncoding_loss() {
        for (cds, expected) in [
            // Exon 2 is 50 coding bases, although the genomic gap is 150 bp.
            (true, "Gene1*chr14:150-300*del_frameshift"),
            (false, "Gene1*chr14:150-300*del"),
        ] {
            let mut gtf = concat!(
                "chr14\tsrc\texon\t101\t150\t.\t+\t.\tgene_id \"G1\"; gene_name \"Gene1\"; transcript_id \"T1\";\n",
                "chr14\tsrc\texon\t201\t250\t.\t+\t.\tgene_id \"G1\"; gene_name \"Gene1\"; transcript_id \"T1\";\n",
                "chr14\tsrc\texon\t301\t350\t.\t+\t.\tgene_id \"G1\"; gene_name \"Gene1\"; transcript_id \"T1\";\n",
            ).to_owned();
            if cds {
                gtf.push_str("chr14\tsrc\tCDS\t101\t350\t.\t+\t0\tgene_id \"G1\"; gene_name \"Gene1\"; transcript_id \"T1\";\n");
            }
            let idx = SpliceIndex::new(100).from_reader(Cursor::new(gtf.as_bytes()), IdNameKeys::default()).unwrap();
            let mut read = SplicedRead::new(idx.chr_id("chr14").unwrap(), Strand::Plus,
                vec![RefBlock::new(110, 150), RefBlock::new(300, 340)]);
            read.finalize();
            let job = Job { cell: 42, umi: 99, spliced: read, aligned: None };
            let processor = ChunkProcessor::new(&idx, None, MatchOptions::default(), ProcessorOptions::default());
            let mut novel = NewTranscriptData::new(idx.bin_width);
            let mut report = RunStats::new(None, 0.0, 2);
            let id = novel.discover_novel(&idx, &processor.match_opts, &job, &idx.transcripts[0], &mut report).unwrap();
            assert_eq!(novel.indexed.index.transcripts[id].primary_name(), Some(expected));
            assert_eq!(novel.discover_novel(&idx, &processor.match_opts, &job, &idx.transcripts[0], &mut report), Some(id));
        }
    }

    #[test]
    fn chunk_processor_matches_read_when_job_uses_plain_chr14_against_14_index() {
        let idx = build_14_index();

        // This is the real regression check:
        // the index was built from "chr14", but lookup by "14" must work.
        let chr_id = idx
            .chr_id("chr14")
            .expect("expected chr14 index to resolve plain chromosome alias '14'");

        let mut spliced = SplicedRead::new(
            chr_id,
            Strand::Plus,
            vec![RefBlock::new(110, 150), RefBlock::new(200, 250)],
        );
        spliced.finalize();

        let job = Job {
            cell: 1,
            umi: 1,
            spliced,
            aligned: None,
        };

        let processor = ChunkProcessor::new(
            &idx,
            None,
            MatchOptions::default(),
            ProcessorOptions::default(),
        );

        let mut novel = NewTranscriptData::new(idx.bin_width);
        let mut report = RunStats::new(None, 0.0, 1);

        processor
            .process_into(&[job], &mut novel, &mut report, &mut CoverageCounts::new(idx.genes.len()))
            .unwrap();

        let mut observed = 0;
        novel.exon_evidence.for_each_umi(|cell, key, evidence| {
            assert_eq!(cell, 1);
            assert_eq!(key.1, 1);
            assert!(evidence.splice.count_ones() > 0);
            observed += 1;
        });
        assert_eq!(observed, 1, "expected one collected gene/UMI evidence entry");
    }

    #[test]
    fn chunk_processor_matches_read_when_job_uses_plain_14_against_chr14_index() {
        let idx = build_chr14_index();

        // This is the real regression check:
        // the index was built from "chr14", but lookup by "14" must work.
        let chr_id = idx
            .chr_id("14")
            .expect("expected 14 index to resolve plain chromosome alias 'chr14'");

        let mut spliced = SplicedRead::new(
            chr_id,
            Strand::Plus,
            vec![RefBlock::new(110, 150), RefBlock::new(200, 250)],
        );
        spliced.finalize();

        let job = Job {
            cell: 1,
            umi: 1,
            spliced,
            aligned: None,
        };

        let processor = ChunkProcessor::new(
            &idx,
            None,
            MatchOptions::default(),
            ProcessorOptions::default(),
        );

        let mut novel = NewTranscriptData::new(idx.bin_width);
        let mut report = RunStats::new(None, 0.0, 1);

        processor
            .process_into(&[job], &mut novel, &mut report, &mut CoverageCounts::new(idx.genes.len()))
            .unwrap();

        let mut observed = 0;
        novel.exon_evidence.for_each_umi(|cell, key, evidence| {
            assert_eq!(cell, 1);
            assert_eq!(key.1, 1);
            assert!(evidence.splice.count_ones() > 0);
            observed += 1;
        });
        assert_eq!(observed, 1, "expected one collected gene/UMI evidence entry");
    }
}
