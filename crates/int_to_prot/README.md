# int-to-prot

Compact 5-bit amino-acid encoding, residue chemistry and in silico protease digestion.

## Binaries

Library only.

## Integration and example

From a neighbouring application, add a Cargo dependency with `path = "../lumrik/crates/int_to_prot"` and package name `int-to-prot` (adjust the relative path). The following Rust fragment belongs in a function returning a compatible Result.

```rust
use int_to_prot::IntToProt;
let protein = IntToProt::try_new(b"ACDEFGHIK")?;
assert_eq!(protein.len(), 9);
assert_eq!(protein.to_bytes(), b"ACDEFGHIK");
```

Use try_new for fallible input validation. This is sequence representation, not a protein structure model.

## Tests

From the Lumrik workspace: `cargo test -r -p int-to-prot`.

## Build and executable inventory

From the Lumrik workspace root:

```sh
cargo build -r -p int-to-prot
cargo test -r -p int-to-prot
```

This package is library-only; it does not install a standalone executable.
