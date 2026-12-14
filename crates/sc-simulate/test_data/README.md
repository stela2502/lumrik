# Candidate mixed B/T fixture
Generate with sc-simulate --dream --ommverse-index PATH --out crates/sc-simulate/test_data/dream.
Validate with production tools before committing. IMGT redistribution terms must be checked.

The dream fixture writes all biological pipeline inputs directly as gzip files:
`genome.fa.gz`, `genes.gtf.gz`, `imgt.fa.gz`, `R1.fastq.gz` and `R2.fastq.gz`.
Ground-truth tables (`cells.tsv`, `expression.tsv`, `receptors.tsv`) remain plain TSV.
