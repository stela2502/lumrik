# Lumrik + STAR runtime image

This image is the runtime environment intended for Norn. It contains a pinned
STAR installation plus the static x86_64-musl Lumrik command-line programs defined
by the workspace. It deliberately does not contain Rust, Cargo, the Lumrik source
tree, or build dependencies.

The Docker build context is the Lumrik repository root. The Dockerfile copies
all staged executables from `containers/lumrik-star/runtime-bin/`.

Build and stage all workspace binaries first:

    rustup target add x86_64-unknown-linux-musl
    CMAKE_CROSSCOMPILING_EMULATOR=/usr/bin/env cargo build --locked --release \
      --workspace --bins --target x86_64-unknown-linux-musl \
      --message-format=json-render-diagnostics > /tmp/lumrik-artifacts.jsonl
    python3 containers/lumrik-star/stage-runtime-binaries.py \
      /tmp/lumrik-artifacts.jsonl containers/lumrik-star/runtime-bin

Then build locally from the repository root:

    docker build \
      -f containers/lumrik-star/Dockerfile \
      -t ghcr.io/stela2502/lumrik:dev .

The image redistributes STAR as part of the selected BioContainers base image.
STAR remains governed by its own license. See the project third-party notices
and the upstream image/package metadata.

### Runtime executable selection

Cargo's workspace binary targets are the source of truth. Every executable
reported by the successful workspace build is staged, including new binaries
and cached build artifacts. No manually maintained allowlist is required.
The staging script rejects missing executables, duplicate names and empty
artifact sets, and replaces the previous staging directory.
