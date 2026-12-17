# sc-mut-search contract

Reuse snp-index for genomic coordinates, aligned reads, SNP index and VCF;
reuse bam_tide ReadGroup and Ommverse transcript projection. Never count mates
as independent fragments or equate missing coverage with reference support.
RNA substitutions are not genotypes. Candidate admission is separate from
per-sample evidence reporting. Transcript annotations never duplicate counts.
