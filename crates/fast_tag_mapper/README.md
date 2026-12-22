# fast_tag_mapper

> **Lumrik crate.** This crate is part of [Lumrik](../../README.md) and is distributed as part of the Lumrik workspace. See the [Lumrik README](../../README.md#license) and root `LICENSE` for the workspace licensing terms.

## What this crate does

Fast short-DNA feature/tag identification for sample tags, HTOs, guides and other known feature sequences.

## Binaries

`bd-fast-map`

## Library use

Build a feature table and call the mapping API directly on read sequences when integrating tag detection into a pipeline.

## Detailed documentation

`fast_tag_mapper` is a small Rust crate for fast identification of short DNA tag sequences from FASTQ/BAM reads.

The original use case is BD Rhapsody sample-tag detection. `FastMapper` now also supports locus-restricted mapping for V(D)J references. It indexes exact seeds (16 bases by default, optionally 8), verifies candidate placements against packed reference sequences, and supports quality-aware scoring and forward/reverse-strand mapping. The exact full-overlap path can return immediately; imperfect observations use candidate verification. Configure seed width and orientation before adding references with `with_seed_config`.

The hot-path API is intentionally simple:

```rust
mapper.map_feature_id(seq, &mut run_stats) -> Option<u64>
```

`Some(feature_id)` is ready to use as a `Scdata` feature id. `None` means no unique, strong enough hit.

## Conceptual model

The crate uses two different concepts that should not be mixed up.

### FeatureEntry

A `FeatureEntry` is the biological or user-facing tag identity.

Examples:

- `SampleTag01_mm`
- `SampleTag07_hs`
- a clean FASTA record name

It owns:

- the `u64` feature id used in `Scdata`
- the clean feature name
- the 10x feature type, usually `Antibody Capture`

## Dependencies

Add the crate and its ecosystem dependencies to your `Cargo.toml`.

```toml
[dependencies]
fast_tag_mapper = { git = "https://github.com/stela2502/lumrik" }
run_stats = { git = "https://github.com/stela2502/lumrik" }
scdata = { git = "https://github.com/stela2502/lumrik" }
```

## Built-in BD sample tags

The crate includes the 12 human and 12 mouse BD sample tags.

```rust
use fast_tag_mapper::FastMapper;
use run_stats::RunStats;

let mapper = FastMapper::mouse_samples().with_min_hits(4);
let mut info = RunStats::new(None, 0.0, 0);

let read = b"GTTGTCAAGATGCTACCGTTCAGAGACCGGAGGCGTGTGTACGTGCGTTTCGAATTCCTGTAAGCCCACC";

let feature_id = mapper.map_feature_id(read, &mut info);

assert_eq!(feature_id, Some(7));
```

For human tags:

```rust
let mapper = FastMapper::human_samples().with_min_hits(4);
```

## Why `min_hits = 4`?

The default/minimum safe BD sample-tag threshold was chosen from cross-species tests.

The important regression test is:

- a mouse mapper maps all 12 mouse tags to ids `1..=12`
- a mouse mapper rejects all 12 human tags
- a human mapper maps all 12 human tags to ids `1..=12`
- a human mapper rejects all 12 mouse tags

With `min_hits = 2`, exact cross-species hits occur:

- human `SampleTag10_hs` can cross-detect as mouse `SampleTag06_mm`
- mouse `SampleTag06_mm` can cross-detect as human `SampleTag10_hs`

With `min_hits = 4`, those exact cross-species detections are rejected while exact same-species tags still have supporting seed evidence.

For noisy real reads, a higher threshold can be used:

```rust
let mapper = FastMapper::mouse_samples().with_min_hits(8);
```

The best threshold depends on how much sequencing error and truncation you expect.

## Main API

### Map a read to a feature id

```rust
pub fn map_feature_id(
    &self,
    seq: &[u8],
    mapping: &mut RunStats,
) -> Option<u64>
```

Example:

```rust
if let Some(feature_id) = mapper.map_feature_id(record.seq(), &mut run_stats) {
    // feature_id can be used directly in Scdata
}
```

The mapper updates `RunStats` internally with hit/no-hit/tie counters and timing.

### Debug mapping status

For debugging, use:

```rust
pub fn map_status(
    &self,
    seq: &[u8],
    mapping: &mut RunStats,
) -> MapStatus
```

Example:

```rust
use fast_tag_mapper::MapStatus;

match mapper.map_status(read, &mut run_stats) {
    MapStatus::Hit {
        feature_id,
        feature_index,
        hits,
    } => {
        eprintln!(
            "feature_id={feature_id} feature_index={feature_index} hits={hits}"
        );
    }
    MapStatus::NoHit => {
        eprintln!("no usable tag hit");
    }
    MapStatus::Tie { hits, feature_ids } => {
        eprintln!("tie with {hits} hits: {feature_ids:?}");
    }
}
```

The hot path should still use `map_feature_id`.

## Integration with Scdata

Because `map_feature_id` returns `Option<u64>`, integration into a count table should be direct.

Pseudo-example:

```rust
if let Some(sample_feature_id) = sample_mapper.map_feature_id(&r2.seq, &mut stats) {
    feature_tag_counts.increment(cell_id, sample_feature_id, 1);
}
```

The exact method name depends on your `Scdata` API, but the key point is that no name lookup is needed in the hot path.

## FeatureIndex integration

`FastTagFeatureIndex` exposes mapper features to `scdata::FeatureIndex`.

```rust
use fast_tag_mapper::{FastTagFeatureIndex, FastMapper};
use scdata::FeatureIndex;

let mapper = FastMapper::mouse_samples().with_min_hits(4);
let index = FastTagFeatureIndex::new(&mapper);

assert_eq!(index.feature_id("SampleTag07_mm"), Some(7));
assert_eq!(index.feature_name(7), "SampleTag07_mm");
assert_eq!(
    index.to_10x_feature_line(7),
    "SampleTag07_mm\tSampleTag07_mm\tbd_sample_mouse"
);
```

`FastTagFeatureIndex` exposes the mapper’s feature entries and supports `split_by_feature_type()`.

## Adding custom tags

To build a mapper manually, add feature sequences with clean names and stable ids.

```rust
use fast_tag_mapper::{FastMapper, FeatureEntry};

let mut mapper = FastMapper::new().with_min_hits(4);

mapper.add_feature(
    b"ACGTACGTACGTACGTACGT",
    FeatureEntry::new(1, "MyTag01", "Antibody Capture"),
);

mapper.add_feature(
    b"TGCATGCATGCATGCATGCA",
    FeatureEntry::new(2, "MyTag02", "Antibody Capture"),
);
```

The returned value from `map_feature_id` will be the `FeatureEntry.id`.

## Alignment and locus-restricted API

- `map_feature_id_with_qual` and `map_status_with_qual` accept numeric base qualities.
- `align` returns an optional `FastAlignment` with placement, strand, score and CIGAR; `align_all` returns candidate alignments.
- `add_locus_feature` and `add_locus_alias` associate indexed features with loci; `map_locus_status` restricts seed voting to a locus.
- `map_seed_status` exposes seed-only mapping with an optional locus restriction.

`FastMapper` replaces the former separate `FastTagMapper` and `FastLocusMapper` implementations. The encoded-position mapping API is no longer available.

## Tests worth keeping

The most important tests are not synthetic "does the function run" tests. They should validate the tag set.

### Same-species positive and cross-species negative test

```rust
use fast_tag_mapper::{FastMapper, HUMAN_SAMPLE_TAGS, MOUSE_SAMPLE_TAGS};
use run_stats::RunStats;

fn info() -> RunStats {
    RunStats::new(None, 0.0, 0)
}

#[test]
fn mouse_mapper_accepts_mouse_and_rejects_human() {
    let mapper = FastMapper::mouse_samples().with_min_hits(4);

    for (idx, seq) in MOUSE_SAMPLE_TAGS.iter().enumerate() {
        let mut mi = info();

        assert_eq!(
            mapper.map_feature_id(seq, &mut mi),
            Some((idx + 1) as u64),
            "Mouse SampleTag{:02} failed",
            idx + 1
        );
    }

    for (idx, seq) in HUMAN_SAMPLE_TAGS.iter().enumerate() {
        let mut mi = info();

        assert_eq!(
            mapper.map_feature_id(seq, &mut mi),
            None,
            "Human SampleTag{:02} cross-reacts with mouse mapper",
            idx + 1
        );
    }
}

#[test]
fn human_mapper_accepts_human_and_rejects_mouse() {
    let mapper = FastMapper::human_samples().with_min_hits(4);

    for (idx, seq) in HUMAN_SAMPLE_TAGS.iter().enumerate() {
        let mut mi = info();

        assert_eq!(
            mapper.map_feature_id(seq, &mut mi),
            Some((idx + 1) as u64),
            "Human SampleTag{:02} failed",
            idx + 1
        );
    }

    for (idx, seq) in MOUSE_SAMPLE_TAGS.iter().enumerate() {
        let mut mi = info();

        assert_eq!(
            mapper.map_feature_id(seq, &mut mi),
            None,
            "Mouse SampleTag{:02} cross-reacts with human mapper",
            idx + 1
        );
    }
}
```

### Real BD sample-read test

```rust
#[test]
fn real_mouse_sample_read_maps_to_sampletag07() {
    let mapper = FastMapper::mouse_samples().with_min_hits(4);
    let mut mi = RunStats::new(None, 0.0, 0);

    let read = b"GTTGTCAAGATGCTACCGTTCAGAGACCGGAGGCGTGTGTACGTGCGTTTCGAATTCCTGTAAGCCCACC";

    assert_eq!(mapper.map_feature_id(read, &mut mi), Some(7));
}
```

## Design notes

`fast_tag_mapper` deliberately avoids being a general-purpose aligner.

It is optimized for known reference sequences rather than general genome alignment. Exact seeds nominate placements; packed verification and quality-aware scoring handle imperfect observations. The candidate-resolution path reports ties and insufficient support rather than arbitrarily choosing a winner. The direct full-overlap path is an early-return optimization.

## Relocated applications

The following executables are maintained in [Lumrik Apps](https://github.com/stela2502/lumrik-apps/tree/main/tools/fast_tag_mapper), not built by this core crate: `fast-tag-stress`. Examples referring to these tools require the Apps workspace.

## Build and executable inventory

From the Lumrik workspace root:

```sh
cargo build -r -p fast_tag_mapper
cargo test -r -p fast_tag_mapper
```

Executables built by this package: `bd-fast-map`.

Inspect the current command-line options with `cargo run -r -p fast_tag_mapper --bin bd-fast-map -- --help`.
