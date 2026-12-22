# lumrik-status

> **Lumrik crate.** This crate is part of [Lumrik](../../README.md) and is distributed as part of the Lumrik workspace. See the [Lumrik README](../../README.md#license) and root `LICENSE` for the workspace licensing terms.

## What this crate does

Reusable lightweight live HTTP status/dashboard server for long-running Lumrik commands.

## Binaries

Library only.

## Library use

Implement `ServerContent` for your run state and start a `StatusServer` with `StatusServer::spawn`.

The requested port is a starting port: if it is already in use, the server binds the first available port at or above it (up to 1000 ports higher). `StatusServer::addr()` reports the actual bound port. Port `0` retains the operating system's ephemeral-port behavior.

## Integration and example

From a neighbouring application, add a Cargo dependency with `path = "../lumrik/crates/lumrik-status"` and package name `lumrik-status` (adjust the relative path). The following Rust fragment belongs in a function returning a compatible Result.

```rust
use lumrik_status::MemoryStatus;
let memory = MemoryStatus::read();
println!("RSS: {} MiB", memory.process_rss_mib);
```

Memory readings depend on operating-system support. StatusServer::spawn accepts shared Arc<RwLock<C>> state implementing ServerContent. Bind to loopback for local monitoring; do not expose sensitive sample information.

## Tests

From the Lumrik workspace: `cargo test -r -p lumrik-status`.

## Build and executable inventory

From the Lumrik workspace root:

```sh
cargo build -r -p lumrik-status
cargo test -r -p lumrik-status
```

This package is library-only; it does not install a standalone executable.
