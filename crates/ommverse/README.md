# Ommverse

Ommverse is Lumrik's integrated genome-to-protein reference model. It builds a compact, serialised reference for one genome assembly from UCSC-hosted genome, gene and UniProt annotation, then adds reference regulatory annotation such as FANTOM5 enhancers and the compact union of ENCODE4 protein-binding regions when those sources are supported for the assembly.

Large experimental evidence sets are deliberately kept in the source cache rather than copied wholesale into the `.ommverse` file. For example, the full ENCODE4 TF rPeak BigBed remains available under `Chromatin/ENCODE4/` while Ommverse stores only its merged candidate binding-region union.

The normal workflow has two phases:

1. build the base genome/reference models;
2. enrich one or many base models with InterPro protein annotations in a single streaming pass.

## Binaries

- `ommverse`

## Build

From the Lumrik repository root:

```bash
cargo build -r -p ommverse
```

The examples below assume the release binary:

```bash
OMMVERSE=target/release/ommverse
```

## 1. Build a base model

`ommverse build --assembly` downloads the sources known to Ommverse, caches them, builds the model and writes a build summary beside it.

For hg38:

```bash
$OMMVERSE build \
    --assembly hg38 \
    --cache /data1/UCSC \
    --out /data1/UCSC/hg38/hg38.ommverse
```

The cache layout is assembly-centred:

```text
/data1/UCSC/hg38/
├── Genome/
├── Genes/
├── Protein/
├── Chromatin/
│   ├── FANTOM5/
│   └── ENCODE4/
├── hg38.ommverse
└── hg38.ommverse-build-summary.yaml
```

Existing files are reused. Re-running the same command therefore rebuilds from the cached source set and only fetches required files that are missing.

The build health server is enabled by default on port 8787. Its URL is printed when the build starts. The standard controls are:

```text
--health-port <PORT>
--health-hostname <HOSTNAME>
--no-health-server
```

To build the reference assemblies currently used by Lumrik, run the same operation for each assembly:

```bash
for assembly in hg38 mm39 ce11 danRer11 dm6; do
    $OMMVERSE build \
        --assembly "$assembly" \
        --cache /data1/UCSC \
        --out "/data1/UCSC/$assembly/$assembly.ommverse" || exit 1
done
```

Source availability is assembly-dependent. Optional annotation sources are skipped when Ommverse does not support them for that assembly; the genome/gene sources required to construct the base model must be available.

### Build from an already downloaded reference tree

If the UCSC-style source tree already exists and no fetching is wanted:

```bash
$OMMVERSE build \
    --reference /data1/UCSC/hg38 \
    --out /data1/UCSC/hg38/hg38.ommverse
```

`--reference` and `--assembly` are mutually exclusive.

## What is already in the base model?

The base build includes the genome/transcript model and the UniProt information imported from the UCSC UniProt tracks. The build summary reports, among other things, mapped proteins, linked transcripts, protein feature records, chromatin elements and binding-union regions.

InterPro is a separate enrichment step. A base file named `hg38.ommverse` is therefore intentionally distinct from the InterPro-enriched `hg38.interpro.ommverse` described below.

## 2. Download the InterPro bulk annotation once

The bulk importer consumes the InterPro files directly; it does not require running InterProScan for every Ommverse protein. InterPro distributes these data from its current-release download area.

Choose a shared cache location, for example:

```bash
mkdir -p /data1/UCSC/InterPro
cd /data1/UCSC/InterPro

wget -c https://ftp.ebi.ac.uk/pub/databases/interpro/current_release/protein2ipr.dat.gz
wget -c https://ftp.ebi.ac.uk/pub/databases/interpro/current_release/entry.list
wget -c https://ftp.ebi.ac.uk/pub/databases/interpro/current_release/ParentChildTreeFile.txt
```

`protein2ipr.dat.gz` is streamed and can be large. `entry.list` supplies the InterPro entry vocabulary. `ParentChildTreeFile.txt` is optional to the CLI, but supplying it preserves the InterPro parent/child relationships and is recommended for the full model.

## 3. Add the protein dimension to one model

For a single base index, `--out` is required:

```bash
$OMMVERSE ingest-interpro \
    --index /data1/UCSC/hg38/hg38.ommverse \
    --protein2ipr /data1/UCSC/InterPro/protein2ipr.dat.gz \
    --entry-list /data1/UCSC/InterPro/entry.list \
    --parent-child-tree /data1/UCSC/InterPro/ParentChildTreeFile.txt \
    --out /data1/UCSC/hg38/hg38.interpro.ommverse
```

The importer matches InterPro records by UniProt accession to proteins already present in Ommverse. It reports matching records, features added, duplicates, malformed records and unknown entries.

The original base model is not overwritten by this command.

## 4. Bulk-enrich all models

This is the preferred route after building several assemblies. `--index-dir` recursively finds base `*.ommverse` files and deliberately ignores files already ending in `.interpro.ommverse`.

```bash
$OMMVERSE ingest-interpro \
    --index-dir /data1/UCSC \
    --protein2ipr /data1/UCSC/InterPro/protein2ipr.dat.gz \
    --entry-list /data1/UCSC/InterPro/entry.list \
    --parent-child-tree /data1/UCSC/InterPro/ParentChildTreeFile.txt
```

The large `protein2ipr.dat.gz` file is streamed **once for all discovered Ommverse indices**. For every input such as:

```text
/data1/UCSC/hg38/hg38.ommverse
```

Ommverse writes:

```text
/data1/UCSC/hg38/hg38.interpro.ommverse
```

The InterPro importer also exposes the same health-server controls as the base builder and reports progress for the shared stream and each target index.

This two-stage design is intentional: rebuilding genome/reference annotation does not require repeatedly streaming the global InterPro mapping, while one InterPro pass can enrich every assembly after their base models are ready.

## Sanity checks

Inspect a gene and its mapped proteins:

```bash
$OMMVERSE gene \
    --index /data1/UCSC/hg38/hg38.interpro.ommverse \
    TP53
```

Inspect one UniProt accession, including its feature list:

```bash
$OMMVERSE protein \
    --index /data1/UCSC/hg38/hg38.interpro.ommverse \
    P04637
```

Include the reconstructed protein sequence with:

```bash
$OMMVERSE protein \
    --index /data1/UCSC/hg38/hg38.interpro.ommverse \
    P04637 \
    --sequence
```

If the base build reports proteins but unexpectedly reports zero protein features, do not treat the InterPro step as a repair for a broken base import: the UCSC/UniProt protein import and the later InterPro enrichment are separate layers and should be diagnosed separately.

## Reproducibility and source cache

Ommverse keeps downloaded source files instead of deleting them after import. The source tree is therefore both a cache and the provenance/evidence reservoir for later Lumrik stages.

In particular, large state-dependent experimental resources do not automatically become static biological truth inside Ommverse. The cached source may contain substantially richer information than the compact `.ommverse` representation. Later evidence-generating code can query those sources directly when it needs the original observations.


## MSigDB gene sets (GMT)

MSigDB collections are supplied by the user as downloaded GMT or GMT.gz files.
This does not download or redistribute MSigDB data. Obtain the appropriate
organism-specific release under its access terms; use **gene-symbol** GMTs
matching the genome organism (e.g. human Hs with hg38).

```bash
ommverse ingest-msigdb --index /data1/UCSC/hg38/hg38.interpro.ommverse \
  --release 2026.1.Hs --gmt /path/to/h.all.v2026.1.Hs.symbols.gmt \
  /path/to/c2.all.v2026.1.Hs.symbols.gmt /path/to/c3.all.v2026.1.Hs.symbols.gmt
ommverse msigdb-gene --index /data1/UCSC/hg38/hg38.interpro.ommverse TP53
ommverse msigdb-set --index /data1/UCSC/hg38/hg38.interpro.ommverse HALLMARK_P53_PATHWAY
```

This creates `<index>.msigdb.bin` beside the existing index, **without
rebuilding or modifying** its genome/protein data. Gene-to-set and set-to-gene
lookups are case-insensitive. Each gene set retains its name, description,
source GMT filename and declared release. Importing replaces the sidecar; pass
all desired collections together. Duplicate set names are rejected.

**Interpretation:** MSigDB membership is not proof of a direct TP53 target,
TF binding, regulation direction, or a cell-specific effect. The source GMT
description is retained; biological evidence must be checked separately.

## Ommverse Query Grammar (OQG), initial implementation

Discover the supported operations with `ommverse grammar describe`, and export
an editable default grammar with `ommverse grammar export > annotation.yaml`.
The existing `query` command is unchanged.

```sh
ommverse grammar check --grammar annotation.yaml --ommverse human.ommverse --offline
ommverse annotate --bed peaks.bed --ommverse human.ommverse --grammar annotation.yaml --output annotated.tsv
```

Preflight prepares the reference selections before opening the input BED. The
output includes a long TSV, `annotated.statistics.tsv` and `annotated.resolved.yaml`.
BED coordinates are zero-based half-open. Original additional BED columns are
retained in `bed_extra_yaml`; region IDs are based on physical input line number.
Unknown chromosomes fail explicitly. Chromosome bounds are checked when the
reference twoBit is accessible. Results are ordered by query and genomic position.

Example comparing an assembly-matched published peak file:

```yaml
version: 1
sources:
  published:
    path: published.bed.gz
    assembly: hg38
    metadata:
      histone_mark: H3K27me3
      experiment_id: example
queries:
  - name: concordance
    source: published
    feature: peak
    filter:
      histone_mark: H3K27me3
    summarize:
      group_by: [experiment_id]
      metrics: [input_count, reference_count, input_matched_count, reference_matched_count, input_coverage_bp, reference_coverage_bp, intersection_bp, input_coverage_fraction, reference_coverage_fraction, jaccard, dice]
```

Coverage metrics merge overlapping intervals within each set before calculating
intersection. Fold enrichment requires an explicit `background_bp` and assumes
both sets lie entirely within that eligible territory; it does not mask regions.
Zero denominators are reported as NA. Published peaks are not ground truth.

Detailed ENCODE4 rPeaks can be selected with `source: encode4`, `feature: rpeak`,
`filter: {factor: CTCF}`. The cached BigBed is read using the existing reader;
missing resources use the existing source manifest (`sources.yaml`) and download
helper. Unknown-size downloads require `--yes`; `--offline` forbids them.
The rPeak collection is not a histone-mark/biosample experiment catalog.

Initial limitations: the executor materializes selected features and input
regions and uses a sorted sweep. It does not yet support on-demand per-region
BigBed queries, automatic ENCODE histone experiment discovery, BigWig signals,
biotypes, chained biological traversal, permutation tests, multiple-testing
correction, or interactive download size/disk-space checks. Unsupported grammar
fields are rejected rather than silently ignored. Gene identifiers are internal
reference IDs; transcript names are the retained primary names.

### Discover registered operations

Use `ommverse grammar describe --help` for the discovery interface.
`ommverse grammar describe` lists the registered operations and their descriptions.
Select a category (`feature`, `relation`, `metric`) or a specific operation:

```sh
ommverse grammar describe feature promoter
ommverse grammar describe relation nearby
ommverse grammar describe metric jaccard
```

These descriptions and examples come from the same registered operation
objects used for preflight and execution. Examples are query fragments;
insert them into a named query in an exported grammar.
