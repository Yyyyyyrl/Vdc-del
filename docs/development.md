# Development

## First build

Install a C++17 compiler, CMake 3.20+, CGAL Core, Teem, and Python 3. Configure with a preset and pass
the Teem prefix only when discovery needs a hint:

```sh
cmake --preset dev -DTEEM_ROOT=/path/to/teem
cmake --build --preset dev --parallel
ctest --preset dev
```

Presets use separate `build-dev`, `build-release`, and `build-asan` trees. Do not use tracked or
machine-local dataset directories as build destinations. To work without Teem, configure a separate
tree with `VDC_BUILD_EXTRACTOR=OFF`; this intentionally omits the extractor and Teem-backed tests.

## Change workflow

1. Read [architecture.md](architecture.md), the relevant [algorithm](algorithm/overview.md) section,
   and applicable [ADR](decisions/README.md).
2. Check `git status` before editing. Preserve unrelated tracked changes and ignored research/data
   material.
3. Keep one responsibility per change and maintain public/internal include boundaries.
4. Add or update a production-facing unit test. Geometry, ordering, CLI, output, or diagnostics changes
   also need characterization coverage.
5. Register intentional behavioral differences in [intended_changes.md](intended_changes.md) before
   changing the implementation.
6. Format only touched C/C++ files and run strict warnings plus the applicable test matrix.
7. Report exact reproduction commands and whether mesh bytes, invariants, diagnostics, and performance
   changed.

Do not delete or overwrite historical paper drafts, root research notes, local datasets, external
tools, or the preserved standalone triangle-intersection suite. Generated meshes, traces, and
benchmark results belong under ignored build or `artifacts/` paths.

## Style

The project uses C++17 and the root `.clang-format` policy: LLVM-derived, four spaces, attached
braces, 100 columns, sorted includes, and no tabs.

```sh
clang-format -i path/to/touched_file.cpp path/to/touched_header.h
```

The `.clang-tidy` file enables bug-prone, analyzer, selected modernization, performance, portability,
and naming checks. Run it against a compile-command database when the executable is available:

```sh
cmake --preset dev
clang-tidy -p build-dev path/to/touched_file.cpp
```

Use `PascalCase` for types and enums, `snake_case` for functions and variables, `kCamelCase` for
constants, and a trailing underscore for private fields. Prefer strong IDs and `using` aliases. Keep
everything in `namespace vdc`; avoid raw coordinate arrays, C numeric parsing, mutable global state,
lower-layer console output, and lower-layer `exit()`.

Headers include what they use. Public headers under `include/vdc/` may not expose CGAL or Teem.
Doxygen belongs on public contracts and non-obvious algorithm interfaces; internal comments should
explain invariants, coordinate units, tolerances, failure policy, or rationale.

## Warnings and sanitizers

Project targets build with `-Wall -Wextra -Wpedantic -Wconversion -Wshadow` on Clang/GNU and `/W4`
on MSVC. Before review, enable `VDC_ENABLE_WARNINGS_AS_ERRORS=ON` in a fresh build. Do not suppress a
warning globally to avoid fixing one call site.

Use the `asan` preset for AddressSanitizer and UndefinedBehaviorSanitizer on Clang/GNU. See
[testing.md](testing.md) for strict, sanitizer, no-Teem, install, regression, and performance commands.
The preferred pre-review entry point is `python3 scripts/run_ci_checks.py`; by default it runs the
strict `ci-debug`, `ci-release`, `ci-core`, `ci-asan`, and optional `ci-cgal` profiles. Use repeatable
`--profile` flags to select rows and `--catch2-source` for an offline pinned Catch2 checkout.

## Extending interfaces

### Extraction API

Keep reusable algorithm settings in the focused option groups composed by `ExtractionOptions`.
Paths, output formats, console verbosity, and compatibility dumps belong at the application boundary,
not in the reusable public contract. Return `Result<T>` for expected failures and emit nonfatal
ordered diagnostics through a caller-provided sink.

### Command line

Add an option once in the registry in `src/cli/command_line.cpp`, with aliases, value syntax, default,
validation, conflicts, category, and help. Parser behavior and help are generated from that registry.
Add table-driven parser/help tests; do not paste the complete option list into README or other docs.

### Algorithm state

Do not recover Delaunay identity from approximate coordinates. Extend explicit metadata and strong IDs.
Do not store cycle ownership only in CGAL handles: `CycleTopology` and its facet assignments are the
source of truth. Mesh generation must continue to prove complete marked-facet coverage.

### I/O

Keep Teem in `src/io/nrrd_reader.cpp`. A transform not representable as positive diagonal spacing plus
origin must fail rather than be silently approximated. Writers validate before creating output and
use temporary-file replacement so failures do not leave partial results.

## Review checklist

- Fresh configure works with explicit dependency hints.
- Strict build is warning-free.
- Unit, integration, and characterization labels pass.
- No-Teem build/test/install passes when the change is Teem-independent.
- Sanitizers pass for memory-sensitive or algorithm changes.
- The regression driver reports zero unregistered deviations.
- Repeated output is deterministic.
- Runtime regression is at most 10%, or is explained and approved.
- README/help/defaults and relevant docs agree without duplicating the option registry.
- No generated artifact or machine-local data is staged.

See [CONTRIBUTING.md](../CONTRIBUTING.md) for the contributor-facing summary.
