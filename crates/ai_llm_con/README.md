# ai_llm_con

Shared chat transport for Ollama and OpenAI-compatible endpoints, with request and response audit logs.

## Binaries

Library only.

See [Lumrik](../../README.md) for the workspace overview.

## Library use

`AiConnection::new(out, url)` binds the audit output directory and endpoint. Use `connection.chat(&payload)` to submit a JSON request and obtain the response and response text.
