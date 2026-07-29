# ADR 0005: Accept the current source layout

- Status: Accepted
- Date: 2026-07-29

## Context

The restructure plan specified a target physical file layout alongside its behavioral goals. The
executed refactor met every behavioral goal — dependency-neutral public headers, one scalar buffer,
one triangle predicate, explicit cycle topology, structured results with application-owned exits, no
mutable global debug state — but reached roughly 70% of the intended file layout.

The remaining differences are file placement, not structure or dependency direction. Module
boundaries, include direction, and target composition already match the plan; what differs is which
directory a translation unit lives in and how large a few of them are. Finishing the moves is pure
code motion with no behavioral content, and the regression protocol would gate it at ε = 0. That
work would churn history and invalidate line references across the research notes and the review
record for no testable gain.

## Decision

Accept the current layout as the reference layout. Documentation describes the tree as it is, not as
the plan proposed it.

The accepted deviations:

- `src/processing/` remains as a 19-file layer holding grid access, site selection, separation,
  refinement, cells, Delaunay construction, and the extraction driver. The planned split of
  `vdc_del_cycles.cpp` (1,397 lines) into `src/cycles/modify_cycles.cpp` did not happen.
- `src/vdc_debug.{cpp,h}` (2,796 lines) stays at the `src/` root rather than becoming
  `src/debug/{trace_events.h, trace_recorder.cpp, trace_writer.cpp}`. Structured pieces of the
  tracing surface do live in their modules — `cycles/cycle_resolution_observer.h` and
  `processing/vdc_cycle_position_adapter.cpp`.
- `src/cycles/cycle_resolution.cpp` is 3,236 lines. Its siblings `cycle_positioning.cpp` (1,081),
  `cycle_topology.cpp`, and `cycle_validation.cpp` are proportionate.
- The `vdc-meshdist` entry point is `src/tools/mesh_distance.cpp`, not `src/app/vdc_meshdist_main.cpp`.
- `src/core/` still hosts the legacy `vdc_type.h` and `vdc_utilities.*` next to diagnostics and
  run-owned metrics.

Layout is not a gate. No package, review, or acceptance check may fail on file placement alone.

## Consequences

`docs/architecture.md`, `AGENTS.md`, and `CLAUDE.md` describe the actual tree and are authoritative
for navigation; the plan's Section 2 is superseded on layout and remains authoritative on everything
else.

Any later move is scheduled deliberately as its own change, is pure code motion, and requires
byte-identical mesh output — the ε = 0 bitwise gate — because reordering translation units must not
be able to hide a behavioral difference. Splitting a large file is not license to edit it in the same
change.

Revisit when the deviation starts costing something measurable: if `src/processing/` accumulates
cross-module dependencies that the public boundary was meant to prevent, if `cycle_resolution.cpp` or
`vdc_debug.cpp` become merge-contention points, or if a new contributor cannot locate the owner of a
behavior from the documented map. Size alone is not a trigger.
