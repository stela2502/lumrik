# sc-simulate

Reference-backed raw sequencing fixture generation for Lumrik and Norn.

Owns the existing ONT YAML experiment generator and Ommverse-backed paired-end fixture materializer. The latter rehydrates VDJ reads from a supplied BAM; it does not yet synthesize rearranged receptors. Existing experiment restrictions and expected results are preserved.

```sh
cargo run -p sc-simulate -- --config tests/data/nelrune_test_data_generation/experiment.yaml --out /tmp/lumrik-fixture
cargo run -p sc-simulate -- --config /tmp/lumrik-fixture/experiment.yaml --out /tmp/lumrik-fixture --verify
cargo test -p sc-simulate
```

Nelrune integration tests use this crate as a development dependency; external callers use the `sc-simulate` binary. Future generic experiment and synthetic VDJ support belong here, independently of production reconstruction.
