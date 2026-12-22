# degenerate-index

Generic labelled DNA recognition using compressed IUPAC one-hot windows from
`onehot_dna`. Build once, serialize with serde, query both strands with a
substitution budget. No receptor-specific policy.

```rust
use degenerate_index::{Builder, BuildConfig};
use onehot_dna::OneHotSequence;
let mut builder = Builder::<32, u8>::new(BuildConfig {
    min_information_bits: 48.0,
    max_merge_positions: 4,
});
// Add each reference sequence with its label, then build.
builder.add(1, &OneHotSequence::from_bytes(b"AACCGGTTAACCGGTTAACCGGTTAACCGGTT"));
let index = builder.build();
let hits = index.find_matches(&OneHotSequence::from_bytes(b"AACCGGTTAACCGGTTAACCGGTTAACCGGTT"), 2);
assert!(hits.contains_key(&1));
```

Thresholds above are examples, not validated biological defaults. Greedy
compression is deterministic and preserves all admitted reference windows,
but can admit combinations not present in the reference. Low-information
windows are excluded. Ambiguous query bases count as mismatches. No indel
matching. Build and query currently scan candidate masks linearly; benchmark
before production use. Serialize with an outer application format version;
use the same const window length when loading. A hit is candidate evidence,
not a definitive classification. No VDJ integration in this initial crate.

## Build and executable inventory

From the Lumrik workspace root:

```sh
cargo build -r -p degenerate-index
cargo test -r -p degenerate-index
```

This package is library-only; it does not install a standalone executable.
