# lumrik_clap

Reusable Clap argument types and validators for paths and single-cell matrix formats.

## Binaries

Library only.

## Integration and example

From a neighbouring application, add a Cargo dependency with `path = "../lumrik/crates/lumrik_clap"` and package name `lumrik_clap` (adjust the relative path). The following Rust fragment belongs in a function returning a compatible Result.

```rust
use lumrik_clap::{Parser, ReadableFile, OutputDir};
#[derive(Parser)]
struct Cli {
    #[arg(long)] input: ReadableFile,
    #[arg(long)] out: OutputDir,
}
let args = Cli::parse();
args.out.prepare()?;
```

Input paths are validated at parsing; output preparation is explicit. File existence does not guarantee valid biological content.

## Tests

From the Lumrik workspace: `cargo test -r -p lumrik_clap`.

## Build and executable inventory

From the Lumrik workspace root:

```sh
cargo build -r -p lumrik_clap
cargo test -r -p lumrik_clap
```

This package is library-only; it does not install a standalone executable.
