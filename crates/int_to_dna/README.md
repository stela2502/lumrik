# int_to_dna

> **Lumrik crate.** This crate is part of [Lumrik](../../README.md) and is distributed as part of the Lumrik workspace. See the [Lumrik README](../../README.md#license) and root `LICENSE` for the workspace licensing terms.

## What this crate does

Compact DNA/string-to-integer and integer-to-string conversion helpers used for high-throughput identifiers and barcodes.

## Binaries

`int_to_string`

## Library use

Use the exported conversion types/functions directly; the crate also provides a conversion CLI.

## Detailed documentation


# int_to_dna

A lightweight Rust library for encoding DNA sequences into compact 2-bit representations.

This crate allows efficient conversion between DNA strings and integer-based representations (`u16`, `u32`, `u64`, `u128`), while also supporting slicing and low-level sequence manipulation.

> ⚠️ The implementation prioritizes performance and compactness. It is designed for practical use in bioinformatics workflows rather than being a fully polished general-purpose library.

---

# Installation

Add this to your `Cargo.toml`:

```toml
[dependencies]
int-to-dna = { git = "https://github.com/stela2502/lumrik" }
```

---

# Basic Usage

Encode a DNA sequence into the internal 2-bit representation:

```rust
use int_to_dna::int_to_dna::IntToDna;

let tool = IntToDna::new(
    b"ATGACTCTCAGCATGGAAGGACAGCAGAGACCAAGAGATCCTCCCACAGGGACACTACCTCTGGGCCTGGGATAC"
);
```

You can:

* Convert to integers (`u16`, `u32`, `u64`, `u128`)
* Slice sequences efficiently
* Convert back to string representation

---

# Binary Usage

```bash
int_to_string --from utf8 --to base85 ACGTACGT
int_to_string --from utf8 --to int ACGTACGT
int_to_string --from int --to utf8 0 --length 8
```

Supported formats are `utf8` (DNA), `int` and `base85`. Integer input requires `--length` or a `length:value` prefix; integer output includes that prefix. Base85 embeds the nucleotide length, preserving trailing zero-coded bases. The CLI accepts unambiguous A/C/G/T DNA.

```rust
use int_to_dna::IntToDna;
let dna = IntToDna::new(b"ACGTACGT");
let encoded = dna.to_base85();
let decoded = IntToDna::from_base85(&encoded).unwrap();
assert_eq!(decoded.to_string(8), "ACGTACGT");
```

---

# Optional Feature: Alignment

The crate provides an optional `alignment` feature that adds sequence comparison utilities directly on top of the `IntToDna` representation.

## Enable the feature

```toml
[dependencies]
int-to-dna = { git = "https://github.com/stela2502/lumrik", features = ["alignment"] }
```

or:

```bash
cargo build --features alignment
```

---

## What it adds

When enabled, the following capabilities become available:

### Exact overlap detection

* `best_exact_overlap(...)`
* `exact_overlap_with_offset(...)`

Finds the best positional overlap between two sequences, including:

* overlap length
* mismatch count
* relative offset

---

### Mismatch-aware comparison

* `overlap_mismatches(...)`

Allows fast and deterministic comparison of overlapping regions without full alignment.

---

### Needleman–Wunsch alignment

* `needleman_wunsch(...)`
* `needleman_wunsch_distance(...)`

Provides global alignment and a normalized distance metric suitable for:

* validating overlaps
* rescuing near-matching sequences
* comparing short DNA fragments

---

## Example

```rust
use int_to_dna::IntToDna;

let a = IntToDna::new(b"AAGCAGTGGTATCAACGC");
let b = IntToDna::new(b"TGGTATCAACGCAGAGTAA");

// Exact overlap detection
if let Some(hit) = a.best_exact_overlap(&b, 10, 0.0) {
    println!("Overlap: {:?}", hit);
}

// Alignment-based similarity
let dist = a.needleman_wunsch_distance(&b);
println!("Distance: {}", dist);
```

---

## When to use this feature

Enable `alignment` if you need:

* robust overlap detection (e.g. primer reconstruction)
* mismatch-aware sequence comparison
* alignment-based validation of sequence relationships

You likely **do not need it** if you only use:

* encoding / decoding
* integer conversion
* slicing operations

---

## Design Notes

* The alignment functionality is **feature-gated** to keep the core crate lightweight.
* All operations work directly on the **2-bit encoded representation** (no string conversion overhead).
* Optimized for **short sequences (≤32 bp)**, making it ideal for:

  * primers
  * k-mers
  * short-read analysis

---

# Final Notes

This crate is intentionally minimal and pragmatic.
If you need full-scale bioinformatics tooling, you should likely combine it with other libraries.

If you need **fast, compact DNA handling with optional alignment support**, this crate is exactly that.

## Relocated applications

The following executables are maintained in [Lumrik Apps](https://github.com/stela2502/lumrik-apps/tree/main/tools/int_to_dna), not built by this core crate: `int-to-dna`. Examples referring to these tools require the Apps workspace.

## Build and executable inventory

From the Lumrik workspace root:

```sh
cargo build -r -p int-to-dna
cargo test -r -p int-to-dna
```

Executables built by this package: `int_to_string`.

Inspect the current command-line options with `cargo run -r -p int-to-dna --bin int_to_string -- --help`.
