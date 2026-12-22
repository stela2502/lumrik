# nelrune

> **Lumrik crate.** Nelrune is part of [Lumrik](../../README.md) and is distributed as part of the Lumrik workspace. See the [Lumrik README](../../README.md#license) and root `LICENSE` for the workspace licensing terms.

## What this crate does

Nelrune is Lumrik's integrated single-cell processing pipeline. It connects primer/read-structure detection, cell and UMI extraction, feature routing, molecule deduplication, external mapping and BAM quantification without turning every stage into another full intermediate dataset.

## Why Nelrune exists

The main goal is not to replace excellent specialized aligners. It is to make sure they only do work that is still biologically useful.

A sequencer can produce tens or hundreds of millions of reads, but many reads can be rejected or classified before genome alignment. A PCR duplicate does not become more informative because STAR maps it again. A sample-tag or guide read does not become useful genomic evidence because STAR is allowed to fail on it. Primer/barcode failures do not need to enter the mapper at all.

Nelrune therefore performs the cheap, chemistry-aware decisions first and sends only accepted genomic molecules to the external mapper. This reduces wasted CPU time, mapper I/O and temporary data, while preserving the specialized mapping quality of STAR, minimap2 or BWA.

This is also a sustainability decision: **the cheapest computation is the computation we can prove we do not need to perform.** On large sequencing runs, avoiding unnecessary mapping is more useful than merely making unnecessary mapping slightly faster.

The intended flow is:

```text
FASTQ / normalized reads
        |
        v
primer + cell/UMI detection
        |
        +---- feature/sample-tag/guide reads ---> feature processing
        |
        +---- duplicates / unusable reads ------> stop
        |
        v
accepted genomic molecules
        |
        v
STAR / minimap2 / BWA
        |
        v
BAM processing + quantification
```

## Binaries

`convert-feature-observations`, `nelrune`, `nelrune-reference-map`

## Library use

Nelrune is primarily an integration binary. Its orchestration code is also the reference implementation for composing [`sc_primer`](../sc_primer/README.md), [`bam_tide`](../bam_tide/README.md), [`sc-mapper`](../sc-mapper/README.md), [`scdata`](../scdata/README.md), `run_stats` and `lumrik-status`.

## Detailed documentation

## Build

From the Lumrik workspace root:

```bash
cargo build --release --bin nelrune
```

## Illumina example

```bash
cargo run --release --bin nelrune -- \
  --r1 sample_R1.fastq.gz \
  --r2 sample_R2.fastq.gz \
  --chemistry <CHEMISTRY> \
  --mapper minimap2 \
  --mapper-index reference.mmi \
  --mapper-threads 8 \
  --index reference.splice.idx \
  --threads 8 \
  --outpath nelrune_out
```

## ONT example

```bash
cargo run --release --bin nelrune -- \
  --bam dorado.bam \
  --chemistry <CHEMISTRY> \
  --mapper minimap2 \
  --mapper-index reference.mmi \
  --mapper-threads 8 \
  --index reference.splice.idx \
  --threads 8 \
  --outpath nelrune_out
```

Use the exact `sc_primer` chemistry/options appropriate for the experiment.

## Live health server

The server binds to `0.0.0.0` so it is reachable through the host/node network.
Nelrune prints the externally useful URL using, in order:

1. `--health-hostname`
2. `SLURMD_NODENAME`
3. `hostname -f`
4. `HOSTNAME`
5. `localhost`

Default port: `8787`.

Endpoints:

- `/` live dashboard
- `/health` simple `OK` probe
- `/status` JSON state

On clusters where the compute-node hostname used by your browser differs from
`SLURMD_NODENAME`, pass it explicitly with `--health-hostname`.

## Output

- `nelrune.log` — stage/progress log plus the original normalizer and quantifier `RunStats` reports
- `nelrune-report.txt` — final quantification report, including permanent cell-calling/accounting diagnostics
- `exonic/`, `intronic/`, and optional SNP output directories — **filtered canonical-cell matrices**
- `raw/exonic/`, `raw/intronic/`, and optional SNP directories — **all observed barcode evidence (>=1 UMI) before canonical cell calling**
- `filtered/exonic/`, `filtered/intronic/`, and optional SNP directories — **canonical called cells only**
- mapper BAM only when `--bam-out` is supplied; otherwise the temporary mapper BAM is removed after quantification

### Filtered and unfiltered matrices are both part of the output contract

Nelrune must preserve the pre-cell-calling GEX evidence. The normal top-level
matrices contain the canonical called cells used downstream; the matching
`unfiltered/` matrices contain every observed barcode with at least one UMI.
The unfiltered matrices are intentionally retained so that barcode-rank/cell
calling can be audited, alternative callers can be tested, and evidence is not
lost when a caller is unexpectedly stringent. **Do not remove the unfiltered
export as an output-size optimization or replace it with filtered-only output.**

`nelrune-report.txt` records the number of exonic/intronic barcodes before the
cutoff, UMI totals, counts above standard UMI thresholds, the cell-calling
method/cutoff, retained cells, and cells not called.

## Deliberate minimalism

This version does not add a second summary hierarchy. `RunProgress` owns only
live orchestration state; `RunStats` remains the source of truth for
normalization/quantification counters and report strings.

## V(D)J reconstruction profiling

Set `SC_VDJ_RECONSTRUCTION_PROFILE` to a writable TSV output path to enable
optional per-candidate reconstruction diagnostics. Leave it unset for normal
production runs. This setting does not change candidate selection or receptor
calling decisions.

```bash
SC_VDJ_RECONSTRUCTION_PROFILE="$PWD/reconstruction-profile.tsv" \
  nelrune vdj --bam sample.bam --index reference.vdj.idx \
  --out vdj_out --threads 8 --write-sequences

gzip reconstruction-profile.tsv
```

The profile contains one row per direct reconstruction attempt, before final
call selection. Failed attempts are included. The file is overwritten on the
first profiled attempt; use a separate path for each run. Parallel execution
means row order is not guaranteed. Use `(cell_id, locus, rank)` as the attempt
key; rank is one-based within the existing locus ranking.

Columns include collector length, independent UMI count (`umis`), supporting
features, germline anchors, nominated V/D/J/C segment counts and their summed
support, reconstruction result (including rejection reason), productivity,
stable receptor ID for successful calls, and total elapsed nanoseconds.
Stage-specific `_count` and `_ns` columns measure consensus construction,
forward/reverse V/J evaluation, bounded D and constant identification,
sequence candidate lookup, reference and local alignment, packed alignment
hits/fallbacks, orientation outcomes, candidate counts and fallback paths.
Counter-only metrics have zero timing values.

Stage timings are inclusive and overlap: do not sum them to estimate total
runtime. Profiling adds overhead, including synchronized TSV output, so use
unprofiled runs for production performance comparisons. This diagnostic covers
direct reconstruction attempts, not every alignment elsewhere in the pipeline
or final receptor selection. Compare the profile with the final AIRR output
when evaluating whether a proposed optimization preserves biological results.

## V(D)J orientation experiment

`nelrune vdj` evaluates only the forward (normally transcript-oriented)
collector consensus by default. Pass `--reverse-orientation` to evaluate
only its reverse complement instead. Neither mode falls back to the other
orientation. Use separate output and `SC_VDJ_RECONSTRUCTION_PROFILE` paths
for comparisons. The unused orientation's direct reconstruction profile
counters remain zero. Explicit failed-cell debug dumps may still inspect both
orientations for diagnostics. The historical bidirectional library default
is retained for callers that do not configure an orientation.

This experiment changes orientation selection, not the downstream V/J
connection validation. Receptor calls may differ from the historical
bidirectional caller; compare against an exhaustive baseline before using
the experiment for production.

### BAM orientation normalization

Mapped BAM SEQ/QUAL are stored in reference-alignment order. Collector
assembly converts them to transcript order using the indexed segment strand,
independently of FLAG 0x10. Minus-strand segments reverse-complement the full
sequence (including soft clips) and reverse quality order. Unmapped evidence
continues to be recruited by sequence overlap. Conflicting segment strands
retain the unflipped sequence and increment `vdj.orientation.ambiguous_strand`;
inspect that counter before interpreting single-orientation results.

## Relocated applications

The following executables are maintained in [Lumrik Apps](https://github.com/stela2502/lumrik-apps/tree/main/tools/nelrune), not built by this core crate: `mex-compare`. Examples referring to these tools require the Apps workspace.

## Build and executable inventory

From the Lumrik workspace root:

```sh
cargo build -r -p nelrune
cargo test -r -p nelrune
```

Executables built by this package: `convert-feature-observations`, `nelrune`, `nelrune-reference-map`.

Inspect the current command-line options with `cargo run -r -p nelrune --bin convert-feature-observations -- --help`.
