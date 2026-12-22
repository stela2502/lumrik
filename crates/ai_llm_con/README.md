# ai_llm_con

Shared chat transport for Ollama and OpenAI-compatible endpoints, with request and response audit logs.

## Binaries

Library only.

## Library use

`AiConnection::new(out, url)` binds the audit output directory and endpoint. Use `connection.chat(&payload)` to submit a JSON request and obtain the response and response text.

## Integration and example

From a neighbouring application, add a Cargo dependency with `path = "../lumrik/crates/ai_llm_con"` and package name `ai_llm_con` (adjust the relative path). The following Rust fragment belongs in a function returning a compatible Result.

```rust
use ai_llm_con::AiConnection;
use std::path::Path;
let connection = AiConnection::new(Path::new("audit"), "http://localhost:11434/api/chat");
let payload = serde_json::json!({"model":"your-model", "messages":[{"role":"user","content":"Hello"}], "stream":false});
let (response, text) = connection.chat(&payload)?;
```

Requires a running compatible endpoint, installed model and writable audit directory. Requests and responses may contain sensitive data; do not send confidential biological information to unapproved endpoints. The caller also needs serde_json.

## Tests

From the Lumrik workspace: `cargo test -r -p ai_llm_con`.

## Build and executable inventory

From the Lumrik workspace root:

```sh
cargo build -r -p ai_llm_con
cargo test -r -p ai_llm_con
```

This package is library-only; it does not install a standalone executable.
