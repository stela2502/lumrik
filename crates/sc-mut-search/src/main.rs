use anyhow::{Result, ensure};
use lumrik_clap::{Parser, Subcommand, ReadableFile, OutputFile};
use sc_mut_search::{Scanner, ScanOptions};
use snp_index::discovery::DiscoveryQuality;

#[derive(Parser)]
#[command(version,
    about = "Quality-aware genomic SNV discovery from RNA or DNA alignments",
    long_about = "Discover genomic single-nucleotide substitutions across multiple RNA or DNA alignment files. Intended for exploratory mutation discovery and chemical conversion assays such as ac4C-seq. Counts evidence per fragment, combines candidates across samples, and writes a sites-only target VCF for downstream bam-quant. This is not a diploid genotype caller or a test of treatment effects.",
    after_long_help = "Run sc-mut-search discover --help for input requirements, filtering details and examples.") ]
struct Cli { #[command(subcommand)] command: Command }
#[derive(Subcommand)]
enum Command {
    /// Discover candidate substitutions for downstream quantification.
    #[command(long_about = "Scan each name-collated alignment file once. Collect eligible fragment evidence and retain a candidate if at least one sample passes all depth, alternative support and error thresholds. Write the union as a sites-only VCF. Use Nelrune bam-quant for expression and allele quantification.", after_long_help = DISCOVERY_HELP)]
    Discover {
        #[arg(long, required = true, num_args = 1.., help = "Input alignment files, one per sample", long_help = "SAM or BAM files aligned to the supplied genomic reference. Records with the same query name must be consecutive (samtools collate or sort -n). Single-end and paired-end reads are supported. Sample names are derived from file stems and must be unique.")] bam: Vec<ReadableFile>,
        #[arg(long, help = "Reference genome FASTA", long_help = "Use the same genomic FASTA used for alignment, with matching contig names and lengths. Reference bases determine REF alleles and genomic sequence context.")] reference: ReadableFile,
        #[arg(long, help = "Output sites-only VCF, VCF.GZ or BCF", long_help = "Writes biallelic SNV targets without sample columns or genotype calls. Format is selected by extension (.vcf, .vcf.gz or .bcf). Existing files are not overwritten.")] out: OutputFile,
        #[arg(long, help = "Optional Ommverse transcript annotation", long_help = "Annotate candidates with transcript IDs, strands, transcript positions and spliced sequence context. Use an Ommverse reference matching the genome assembly. Does not restrict discovery to annotated transcripts.")] ommverse: Option<ReadableFile>,
        #[arg(long, help = "Optional known-variant VCF or BCF", long_help = "Flag exact chromosome, position, REF and ALT matches as KNOWN. Known variants are not removed. Use a matching genome assembly; this is annotation, not germline subtraction.")] known_vcf: Option<ReadableFile>,
        #[arg(long, value_delimiter = ',', help = "Allowed genomic substitutions, e.g. C:T,G:A", long_help = "Comma-separated uppercase REF:ALT pairs. Omit to discover all 12 possible canonical substitutions. Specify both C:T and G:A for C-to-T conversion on either genomic strand. Reverse complements are not added automatically.")] substitutions: Vec<String>,
        #[arg(long, default_value_t = 1, help = "Parallel fragment processing threads")] threads: usize,
        #[arg(long, default_value_t = 1_000_000, help = "Complete fragments per discovery checkpoint")] batch_size: usize,
        #[arg(long, default_value_t = 0, help = "Stop each BAM after this many consecutive batches without new global candidates; 0 scans to EOF")] saturation_windows: usize,
        #[arg(long, default_value_t = 40, help = "Minimum alignment mapping quality", long_help = "Exclude alignments below this MAPQ from filtered evidence. MAPQ 255 is treated as unavailable and excluded regardless of threshold. Check mapper conventions: STAR commonly assigns 255 to unique alignments; configure STAR to emit a usable value, e.g. --outSAMmapqUnique 60.")] min_mapq: u8,
        #[arg(long, default_value_t = 30, help = "Minimum Phred base quality", long_help = "Exclude bases below this quality from filtered evidence. Q30 corresponds to a nominal base error probability of 0.001 (0.1%). Missing quality (255) is excluded. This threshold is distinct from the site-level error bound.")] min_baseq: u8,
        #[arg(long, default_value_t = 5, help = "Minimum filtered alternative fragments in one sample", long_help = "Require at least this many eligible fragments supporting the same ALT allele in at least one sample. Agreeing overlapping mates count once. This is an absolute count, not an allele fraction.")] min_alt: u64,
        #[arg(long, default_value_t = 20, help = "Minimum filtered fragment depth in one sample", long_help = "Require at least this many eligible A/C/G/T fragment observations at the site in the same sample that passes alternative support and error thresholds. Other samples may have lower or zero coverage.")] min_depth: u64,
        #[arg(long, default_value_t = 0.00001, help = "Maximum nominal sequencing-error upper bound", long_help = "Maximum Chernoff upper bound for observing at least the ALT count from independent base errors. Expected errors are the sum of 10^(-Q/10) over eligible fragments. Default 0.00001 means 0.001%. This is not a posterior mutation probability, treatment-effect p-value or multiple-testing-adjusted threshold.")] max_error: f64,
        #[arg(long, default_value_t = 5, help = "Exclude this many bases at each read end", long_help = "Exclude observations in the first and last N sequenced bases from filtered evidence, reducing end-associated artifacts. Set to 0 to disable.")] read_end: u32,
        #[arg(long, default_value_t = 5, help = "Exclude observations near alignment insertions/deletions", long_help = "Exclude positions within the configured reference-coordinate margin around CIGAR insertions and deletions. Splice skips are not indels. Set to 0 to disable.")] indel_distance: u32,
        #[arg(long, default_value_t = 1, help = "Reference context bases before the candidate", long_help = "Number of bases preceding the site in genomic reference context and, with Ommverse, transcript-oriented context. Default 1 together with context-after 1 gives a trinucleotide. Does not filter candidates.")] context_before: u32,
        #[arg(long, default_value_t = 1, help = "Reference context bases after the candidate", long_help = "Number of bases following the site in genomic reference context and, with Ommverse, transcript-oriented context. Set both context lengths to 0 to report only the central base. Does not filter candidates.")] context_after: u32,
    }
}
const DISCOVERY_HELP: &str = r#"EVIDENCE AND FILTERING:
  Secondary, supplementary and unmapped alignments are ignored. Duplicate
  and QC-failed reads are excluded from filtered evidence. Agreeing eligible
  overlapping mates count once; conflicting eligible mates are excluded.
  Duplicate filtering relies on existing alignment flags, not UMI deduplication.

OUTPUT:
  INFO:   CTX = genomic context; KNOWN = exact known variant; TX = transcript context.
  No sample FORMAT columns or genotype calls. Use Nelrune bam-quant with
  this VCF to obtain expression and per-sample allele counts.
  No minimum alternative allele fraction is imposed.

EXAMPLES:
  Discover all substitutions:
    sc-mut-search discover --bam sample.sam --reference genome.fa --out targets.vcf

  Discover genomic C-to-T and G-to-A conversions across samples:
    sc-mut-search discover --bam control.bam treated.bam --reference genome.fa
      --substitutions C:T,G:A --out targets.vcf

  Add transcript and known-variant annotations:
    sc-mut-search discover --bam sample.bam --reference genome.fa
      --ommverse genome.ommverse --known-vcf known.vcf.gz --out targets.vcf.gz

  Examples spanning multiple lines are shown for readability; join the lines
  or use shell line continuations when executing them."#;

fn main() -> Result<()> {
    match Cli::parse().command {
        Command::Discover { bam, reference, out, ommverse, known_vcf, substitutions, threads, batch_size, saturation_windows, min_mapq, min_baseq,
            min_alt, min_depth, max_error, read_end, indel_distance, context_before, context_after } => {
            ensure!(min_alt > 0 && min_depth > 0 && max_error > 0.0 && max_error <= 1.0, "invalid discovery thresholds");
            ensure!(min_baseq < 255 && min_mapq < 255, "255 denotes missing quality");
            ensure!(context_before <= 10000 && context_after <= 10000, "context too large");
            let options = ScanOptions { threads, batch_size, saturation_windows, quality: DiscoveryQuality { mapq: min_mapq, baseq: min_baseq, read_end, indel_distance },
                min_alt, min_depth, max_error, substitutions: ScanOptions::parse_substitutions(&substitutions)?, context_before, context_after };
            ensure!(!out.as_path().exists(), "output already exists; refusing to overwrite");
            out.prepare()?;
            Scanner::new(reference.as_path(), options)?.run(&bam.iter().map(|p| p.as_path()).collect::<Vec<_>>(), out.as_path(),
                ommverse.as_ref().map(|p| p.as_path()), known_vcf.as_ref().map(|p| p.as_path()))
        }
    }
}
