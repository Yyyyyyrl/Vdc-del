# ADR 0004: Failure and diagnostic policy

- Status: Accepted
- Date: 2026-07-15

## Context

Library code previously mixed algorithm work with console output, process termination, and silent
fallbacks. Callers need machine-readable failures and run-local diagnostics, while the command line
must preserve established presentation where it is part of the compatibility surface.

Some geometry outcomes are recoverable quality conditions rather than structural corruption. In
particular, the current resolver can retain a compatibility position after bounded self-intersection
resolution is exhausted.

## Decision

- Expected operation failures return `Result<T>` carrying `ErrorCode`, message, and ordered context.
- Public extraction and I/O boundaries catch allocation, standard, and unknown exceptions and convert
  them to structured errors. Value constructors may throw for impossible invariants; callers at the
  boundary translate those exceptions.
- Nonfatal ordered events use a caller-owned `DiagnosticSink`; successful results also retain emitted
  diagnostics. Metrics, sinks, trace observers, and debug configuration are run-local.
- Lower layers do not call `exit()` and do not own stdout/stderr presentation. The application renders
  results and returns process status 0 or 1.
- Invalid arguments/inputs, conflicting duplicates, invalid topology, missing cycle positions or
  facet assignments, incomplete meshes, invalid output meshes, and write/replace failures are fatal.
- Mesh writers validate before creating the destination and write to a temporary sibling before
  atomic replacement. Failure must not leave a partial new output.
- Missing NRRD spacing, coordinate-collapsed triangles with distinct indices, and unresolved bounded
  geometric resolution are diagnostics/statistics under the current compatibility contract.
- Silent promotion of an unresolved repair/resolution budget to success is not generalized: changing
  one of these compatibility conditions to a fatal error requires an intended-change entry and tests.

## Consequences

Reusable callers can choose presentation and collect deterministic context. Tests can assert exact
error categories without intercepting process exits. A structurally incomplete mesh can never be
written, while recoverable quality limitations remain visible without changing established mesh
behavior.

The CLI may suppress or reformat selected compatibility diagnostics, but it cannot change the
underlying result or maintain a separate validation path.
