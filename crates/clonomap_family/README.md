# ClonoMap

ClonoMap is Lumrik's receptor-family and mutation analysis crate. `clonomap analyze`
reads reconstructed receptors from one or more `nelrune vdj` output directories,
builds HC families using the same HC/CDR3 rules across the complete input pool,
validates mutation alignments, assigns light-chain clones, and writes cell-level
and family-level outputs.

## Binaries

`clonomap`

## Joint multi-sample analysis

`clonomap analyze` accepts one or more paths after `--vdj-out`:

```bash
clonomap analyze \
  --vdj-out mouse1_bm/vdj_out mouse1_spleen/vdj_out \
  --out mouse1_clonomap \
  --reference-curator reference_curator.bin \
  --plots
```

There is deliberately no separate post-hoc merge algorithm. All receptors from
all inputs enter the normal ClonoMap family construction together. If receptors
from different inputs satisfy the ordinary HC/CDR3, HC/LC and mutation rules,
they share the same resulting family/clone. If they do not, they remain separate.

Each input receives a source label derived from its sample directory. Cell IDs
are internally scoped by that source so identical barcode strings from different
samples cannot collide. `cells.tsv` writes the source and original cell barcode
as separate columns.

When at least one family relationship is supported by more than one source,
ClonoMap additionally writes:

- `overlap_events.tsv` — machine-readable cross-source overlaps.
- `overlap_events.md` — compact human-readable summary.

The reported overlap levels are:

- `HC`: the same final HC family contains cells from multiple sources.
- `HC_LC`: the same HC family and LC clone contain cells from multiple sources.
- `HC_LC_MUTATION_SET`: cells from multiple sources share the same HC family,
  LC clone, and exact measured HC+LC mutation-coordinate set.

These files are derived summaries. `cells.tsv` remains the authoritative
cell-level output and is intended to carry the source/family/clone assignments
into later Seurat or Scanpy analysis.

A single input remains valid and behaves as before:

```bash
clonomap analyze --vdj-out sample/vdj_out --out clonomap_out
```

## Reference curation

Reference-incompatible reconstructed sequence is handed to Lumrik's
`reference_curator`. ClonoMap decides biological model grouping; the curator
owns stable candidate identity, persistence, accumulated mapping evidence and
resolution state.

```bash
clonomap analyze \
  --vdj-out sample/vdj_out \
  --out clonomap_out \
  --reference-curator reference_curator.bin
```

## Outputs

The main outputs are:

- `cells.tsv` — source-aware per-cell family, LC clone, mutation and plot metadata.
- `families.tsv` — final HC-family summaries and statistics.
- `reference_candidates.tsv` — reference-incompatible models seen by ClonoMap.
- HC-qualified receptors that cannot join another family found a new family, provided they pass the alignment validity gate. An intrinsically invalid alignment stops the run with a diagnostic rather than silently dropping the cell.
- `plots/` — optional family SVGs with `--plots`.
- `overlap_events.tsv` / `overlap_events.md` — only when cross-source overlaps exist.

## Library

The crate also exposes the lower-level `ClonoMap`, family, PCA and MST types.
The geometric PCA/MST representation is descriptive: proximity is not by itself
proof of a parent/child phylogenetic relationship.

## Workspace development

```bash
cargo test -r -p clonomap
cargo build -r -p clonomap
```

## License

ClonoMap is part of Lumrik and uses the workspace AGPL-3.0-or-later license,
with Lumrik's commercial licensing option available separately.

### Summarize existing results

```sh
clonomap summary /path/to/norn/results
clonomap summary /path/to/sample/clonomap/clonomap_out
clonomap summary /path/to/norn/results --format tsv > summary.tsv
```

The read-only command discovers result roots containing `cells.tsv` and
`families.tsv`, then reports BCR, TCR_ab and TCR_gd separately when present.
It does not load reference indices or rerun analysis. Counts are scoped to
source and cell barcode within each repertoire; do not sum across receptor
systems as the same barcode can occur in multiple systems. Functional counts
refer to selected calls. Selected paired clonotypes group functional selected
chains by locus, V, J and nucleotide CDR3, restricted to `paired` membership;
these can differ from the receptor-granular abundance plot for multi-call cells.
Family counts come from the family report and are not paired clonotype counts.
BCR mutation means use available reported primary-chain mutation counts;
missing measurements are excluded. Mixed-isotype families are not proof of
class switching. Missing receptor directories are omitted, not counted as zero.

## Relocated applications

The following executables are maintained in [Lumrik Apps](https://github.com/stela2502/lumrik-apps/tree/main/tools/clonomap_family), not built by this core crate: `clonomap_batch`, `tree_viewer`. Examples referring to these tools require the Apps workspace.

## Build and executable inventory

From the Lumrik workspace root:

```sh
cargo build -r -p clonomap
cargo test -r -p clonomap
```

Executables built by this package: `clonomap`.

Inspect the current command-line options with `cargo run -r -p clonomap --bin clonomap -- --help`.
