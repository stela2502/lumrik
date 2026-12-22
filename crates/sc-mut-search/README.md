# sc-mut-search

Discover genomic SNVs from single-end or paired-end SAM/BAM files in one pass
per sample and write a sites-only target VCF for Nelrune bam-quant. This is not a genotype caller or an ac4C caller.

Inputs must be query-name collated (e.g. `samtools collate -o sample.bam input.bam`).
The scanner checks for repeated nonconsecutive QNAMEs. This check stores all
completed names in memory; large runs may require substantial RAM. Sample names
are BAM filename stems and must be unique. Use one BAM per sample.

```sh
sc-mut-search discover --bam sample1.bam sample2.bam --reference hg38.fa \
  --substitutions C:T,G:A --ommverse hg38.ommverse --known-vcf dbsnp.vcf.gz \
  --out targets.vcf
```

Omit substitutions for all SNVs. Default MAPQ 40, baseQ 30, five eligible
alternative fragments, depth 20, nominal error bound 1e-5, five bases from read
ends and indels, one context base each side. Missing qualities (255) are excluded.
Check actual instrument quality bins before changing thresholds.

Each sample is scanned once. Eligible depth, alternative support and expected
base errors are accumulated per covered site, then qualifying alleles are added
to the union of targets. Thresholds must all pass in the same sample.
The error bound is a Chernoff bound under independent base errors,
not a biological mutation probability or multiple-testing-adjusted p-value.
Systematic errors, mapping errors and PCR dependence are not modeled.

VCF positions and alleles are genomic. No sample columns or genotypes are
written. Use Nelrune bam-quant with this VCF for expression and allele counts.
Agreeing eligible mates count once using the higher base quality.
KNOWN flags exact known alleles.
TX entries are compatible transcript ID|strand|1-based position|reference context;
these are not read-level transcript assignments. Context uses N padding at ends.

Limitations: no UMI deduplication, coordinate-based duplicate detection, strand
bias tests, multiple-testing correction, independent annotation-update command,
or downstream matrix changes in this patch. Duplicate flags must be supplied by
upstream processing. Transcript annotation uses the Ommverse assembly and checks
reference alleles. Discovery stores eligible depth and error statistics for every covered site
of one sample in memory; benchmark before large-scale use.

## Build and executable inventory

From the Lumrik workspace root:

```sh
cargo build -r -p sc-mut-search
cargo test -r -p sc-mut-search
```

Executables built by this package: `sc-mut-search`.

Inspect the current command-line options with `cargo run -r -p sc-mut-search --bin sc-mut-search -- --help`.
