---
applyTo: "crates/salas-ui/src/services/**"
---

# Instructions for `crates/salas-ui/src/services`

## Responsibility

This module contains external or auxiliary services.

It currently includes:

- `blast.rs`: BLAST integration or preparation.
- `mod.rs`: shared types, errors, and utilities.

It must not contain UI logic, session serialization, or core scientific algorithms.

## Architecture

Services are adapters between `Salas` and external resources.

```text
crates/salas-ui/src/ui or crates/salas-core/src/analysis
        │
        ▼
crates/salas-ui/src/services
        │
        ▼
External resource
```

A service may:

- Prepare a request.
- Send a query.
- Validate and normalize a response.
- Return a typed result.

A service must not:

- Modify `DocumentData` directly.
- Save or load `.grsx` sessions.
- Render UI.
- Store global mutable state.
- Treat an external response as the source of truth for the document.

## Rules

- Keep services independent from `crates/salas-ui/src/ui`, `eframe`, and `egui`.
- Use types from `crates/salas-core/src/model` as input or output where appropriate.
- Return structured results, not unprocessed strings.
- Return explicit errors with context: URL, operation, HTTP status, and cause.
- Do not use `unwrap()` or `expect()` in network, I/O, JSON, or parsing code.
- Validate every external response before using it.
- Do not introduce secrets, API keys, tokens, or private URLs in code.
- Use configuration, environment variables, or a user configuration file for credentials.
- Do not block the UI with long-running operations; use tasks, channels, or async execution when necessary.

## BLAST

Treat BLAST as an external service.

Separate:

- User input: sequence, database, parameters, and result limits.
- Request: URL or command, headers, body or parameters, and timeout.
- Validated response: status, identifiers, alignments, scores, and metadata.

Do not automatically convert a BLAST response into `DocumentData` annotations.

If an annotation should be created from a result, it must be an explicit user action and must follow the normal document-editing flow.

## Reports and versioned copies

- Do not use external services for local report generation or versioned copies.
- Keep report generation and versioned-copy creation local and deterministic.
- Do not send document contents to an external service without explicit user consent and a clear privacy policy.

## Errors and limits

- Set timeouts for network requests.
- Limit accepted response sizes.
- Reject empty, malformed, or unexpectedly structured responses.
- Provide useful user-facing messages without exposing internal details or credentials.
- Log errors with enough context to debug, but do not include secrets.

## Tests

Cover at least:

- Correct request construction.
- A valid response.
- An empty response.
- A malformed response.
- A network or timeout error.
- Rejection of invalid results.
- No secret leakage in error messages.

For network tests, use a local test server, an injectable transport trait, or response fixtures. Do not depend on real external services in `cargo test`.