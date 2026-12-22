# lumrik-audit

Static Rust workspace architecture diagnostics. The binary parses Rust source and reports structural patterns for review, not compiler errors or proof of semantic duplication.

```bash
cargo build --release -p lumrik-audit
target/release/lumrik-audit . all
target/release/lumrik-audit . nested-data
target/release/lumrik-audit . duplicate-signatures
```

Other modes include `library-functions`, `ownership`, `wrappers`, `forwarding`, `low-reference`, `behavior-only`, `local-structs`, `membership` and `metrics`. Nested-data reports compare data depth with implementation depth and include syntactic consumer references. Inferred receiver types may not be resolved. Duplicate signatures identify candidates for manual review, not identical implementations.

See [Lumrik](../../README.md) for workspace licensing and context.
