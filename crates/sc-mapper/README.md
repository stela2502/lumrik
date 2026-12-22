# sc-mapper

> **Lumrik crate.** This crate is part of [Lumrik](../../README.md) and is distributed as part of the Lumrik workspace. See the [Lumrik README](../../README.md#license) and root `LICENSE` for the workspace licensing terms.

## What this crate does

Streaming integration layer for external aligners such as STAR, minimap2 and BWA.

## Binaries

`mapper-wrapper`

## Library use

Use `StreamingMapper`/`StreamingMapperCli` and the mapper implementations (`Star`, `Minimap2`, `Bwa`) to feed reads to an external mapper and consume mapping clusters without materializing an intermediate FASTQ.

## Example

```sh
cargo build -r -p sc-mapper
./target/release/mapper-wrapper --mapper minimap2 --mapper-index genome.mmi --r1 reads.fastq.gz --out-bam mapped.bam
cargo test -r -p sc-mapper
```

Requires an installed external mapper and matching reference index. Output is mapper BAM; it is not quantified expression.

## Build and executable inventory

From the Lumrik workspace root:

```sh
cargo build -r -p sc-mapper
cargo test -r -p sc-mapper
```

Executables built by this package: `mapper-wrapper`.

Inspect the current command-line options with `cargo run -r -p sc-mapper --bin mapper-wrapper -- --help`.
