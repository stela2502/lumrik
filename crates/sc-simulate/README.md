# sc-simulate

Reference-backed raw sequencing fixture generation for Lumrik and Norn.

Owns the existing ONT YAML experiment generator and Ommverse-backed paired-end fixture materializer. The latter rehydrates VDJ reads from a supplied BAM; it does not yet synthesize rearranged receptors. Existing experiment restrictions and expected results are preserved.

```sh
cargo run -p sc-simulate -- --config tests/data/nelrune_test_data_generation/experiment.yaml --out /tmp/lumrik-fixture
cargo run -p sc-simulate -- --config /tmp/lumrik-fixture/experiment.yaml --out /tmp/lumrik-fixture --verify
cargo test -p sc-simulate
```

Nelrune integration tests use this crate as a development dependency; external callers use the `sc-simulate` binary. Future generic experiment and synthetic VDJ support belong here, independently of production reconstruction.

## Example

```sh
cargo build -r -p sc-simulate
./target/release/sc-simulate --dream --cells-per-type 3 --out /tmp/dream-fixture
cargo test -r -p sc-simulate
```

Synthetic DREAM mode needs no external reference index. Fixture results are intended for regression tests, not biological inference.

## Build and executable inventory

From the Lumrik workspace root:

```sh
cargo build -r -p sc-simulate
cargo test -r -p sc-simulate
```

Executables built by this package: `sc-simulate`.

Inspect the current command-line options with `cargo run -r -p sc-simulate --bin sc-simulate -- --help`.
