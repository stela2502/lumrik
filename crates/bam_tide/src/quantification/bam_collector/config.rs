// crates/bam_tide/src/quantification/bam_collector/config.rs

use std::path::PathBuf;

use clap::{Args, ValueEnum};

use crate::{
    cli::AnalysisType,
    quantification::cli::{BamAuxTag, GrammarSelection, QuantMode},
};
use read_tag_table::ReadTagTableCli;

pub const DEFAULT_MAX_5P_OVERHANG_BP: u32 = 100;
pub const DEFAULT_MAX_3P_OVERHANG_BP: u32 = 100;
pub const DEFAULT_ALLOWED_INTRONIC_GAP_SIZE: u32 = 0;
pub const DEFAULT_SNP_MIN_ANCHOR: u8 = 5;

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum AlignmentSpace {
    Genomic,
    Transcriptomic,
}

#[derive(Debug, Clone, Args)]
pub struct BamCollectorConfig {
    #[arg(long, help = "Splice index used for gene/transcript assignment.")]
    pub index: lumrik_clap::ReadableFile,

    #[arg(value_parser = lumrik_clap::ReadableFile::parse_path,
        long,
        help = "Optional reference genome FASTA used for genome refinement."
    )]
    pub genome: Option<PathBuf>,

    #[arg(long, help = "Optional VCF used for SNP quantification.")]
    pub vcf: Option<lumrik_clap::ReadableFile>,

    #[arg(
        long,
        value_enum,
        default_value_t = QuantMode::Gene,
        help = "Quantification mode."
    )]
    pub quant_mode: QuantMode,

    #[arg(long, value_enum, default_value_t = AlignmentSpace::Genomic,
        help = "Coordinate space of mapper BAM alignments (genomic or transcriptomic).")]
    pub alignment_space: AlignmentSpace,

    #[arg(
        long,
        default_value_t = 0,
        help = "Minimum mapping quality accepted for quantification."
    )]
    pub min_mapq: u8,

    #[arg(long, help = "Optional maximum number of accepted reads to process.")]
    pub max_reads: Option<usize>,

    #[arg(
        long,
        default_value_t = false,
        help = "Restrict quantification to read 1 of paired alignments."
    )]
    pub read1_only: bool,

    #[arg(
        long,
        default_value_t = false,
        help = "Disable genome refinement even when --genome is supplied."
    )]
    pub no_genome_refine: bool,

    #[arg(
        long,
        default_value_t = false,
        help = "Require strand agreement for feature assignment."
    )]
    pub require_strand: bool,

    #[arg(
        long,
        default_value_t = false,
        help = "Require the exact annotated splice-junction chain."
    )]
    pub require_exact_junction_chain: bool,

    #[arg(
        long,
        default_value_t = DEFAULT_MAX_5P_OVERHANG_BP,
        help = "Maximum allowed 5-prime overhang in bp."
    )]
    pub max_5p_overhang_bp: u32,

    #[arg(
        long,
        default_value_t = DEFAULT_MAX_3P_OVERHANG_BP,
        help = "Maximum allowed 3-prime overhang in bp."
    )]
    pub max_3p_overhang_bp: u32,

    #[arg(
        long,
        default_value_t = DEFAULT_ALLOWED_INTRONIC_GAP_SIZE,
        help = "Maximum allowed intronic gap size."
    )]
    pub allowed_intronic_gap_size: u32,

    #[arg(
        long,
        default_value_t = DEFAULT_SNP_MIN_ANCHOR,
        help = "Minimum aligned anchor length required for SNP support."
    )]
    pub snp_min_anchor: u8,

    /// Required aligned bases on each side of a SNP (0 disables flank checks).
    #[arg(long, default_value_t = 5)]
    pub snp_flank: u8,

    #[command(flatten)]
    pub read_tags: ReadTagTableCli,

    #[arg(
        long,
        value_enum,
        default_value_t = AnalysisType::SingleCell,
        help = "Quantify single-cell CB/UB metadata or treat each BAM as one bulk sample."
    )]
    pub analysis_type: AnalysisType,

    #[arg(
        long,
        default_value = "CB",
        help = "BAM aux tag containing the cell barcode."
    )]
    pub cell_tag: BamAuxTag,

    #[arg(long, default_value = "UB", help = "BAM aux tag containing the UMI.")]
    pub umi_tag: BamAuxTag,

    #[arg(
        long,
        value_enum,
        default_value_t = GrammarSelection::Gex,
        help = "Primer-grammar provenance to quantify (gex, vdj, other, all)."
    )]
    pub grammar_type: GrammarSelection,

    #[arg(long, help = "Optional BAM output for a streamed mapper input.")]
    pub bam_out: Option<lumrik_clap::OutputFile>,
}
