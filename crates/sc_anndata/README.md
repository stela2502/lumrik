# sc_anndata

AnnData/H5AD interchange for dense and sparse expression matrices and typed metadata, with warnings for unsupported content.

## Binaries

Library only.

## Integration and example

From a neighbouring application, add a Cargo dependency with `path = "../lumrik/crates/sc_anndata"` and package name `sc_anndata` (adjust the relative path). The following Rust fragment belongs in a function returning a compatible Result.

```rust
use sc_anndata::AnnData;
let result = AnnData::read_h5ad("cells.h5ad")?;
println!("{:?}", result.data.overview(10)?);
for warning in &result.warnings { eprintln!("{:?}", warning); }
result.data.write_h5ad("copy.h5ad")?;
```

Reading can skip unsupported members with warnings; this is not a lossless general-purpose H5AD copy. Writing validates supported content and dimensions.

## Tests

From the Lumrik workspace: `cargo test -r -p sc_anndata`.

## Build and executable inventory

From the Lumrik workspace root:

```sh
cargo build -r -p sc_anndata
cargo test -r -p sc_anndata
```

This package is library-only; it does not install a standalone executable.
