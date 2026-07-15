# Contributing to VDC-del

Thank you for improving VDC-del. Correctness and reproducibility take priority over mechanical
cleanup: the extractor's topology, ordering, CLI text, and debug artifacts are all observable.

## Before changing code

1. Read [docs/architecture.md](docs/architecture.md), the relevant
   [algorithm documentation](docs/algorithm/overview.md), and the
   [decision records](docs/decisions/README.md).
2. Search existing issues and open a focused issue for a major design or behavior change.
3. Check the working tree and preserve unrelated changes, local datasets, research notes, and
   generated artifacts.
4. If behavior should change, add a proposed entry to
   [docs/intended_changes.md](docs/intended_changes.md) before implementation.

## Build and verify

Use a separate build directory. A normal development run is:

```sh
cmake --preset dev -DTEEM_ROOT=/path/to/teem
cmake --build --preset dev --parallel
ctest --preset dev
```

Format only touched C/C++ files with the committed `.clang-format`. Before review, run the strict
warning build and relevant sanitizer, no-Teem, install, characterization, and performance checks from
[docs/testing.md](docs/testing.md).

Tests should exercise production implementations rather than copies. Add a focused unit test for a
local invariant and an integration/characterization case for externally visible behavior. Do not
replace a golden until the difference is understood and approved.

## Pull requests

Keep commits focused and use short capitalized subjects. A pull request should state:

- what changed and why;
- interfaces added or removed;
- behavior changes, each linked to the intended-change register;
- exact configure/build/test commands and results;
- mesh byte/invariant and runtime comparisons when geometry is involved;
- output artifacts or screenshots when they materially help review.

Do not commit build products, generated meshes, trace dumps, benchmark output, large datasets, absolute
symlinks, or machine-local `AGENTS.md`/`CLAUDE.md` files. Do not reformat unrelated code.

## Design rules

- Keep public types free of CGAL and Teem.
- Keep algorithm geometry in index space until the single final physical transform.
- Preserve explicit strong identity and cycle assignments; never infer identity from approximate
  coordinates.
- Return structured errors and diagnostics from lower layers; console and exit policy belongs to the
  application.
- A marked facet must emit exactly one triangle or extraction must fail.
- Add CLI options to the single registry so parsing and help cannot drift.

By contributing, you agree that your contribution is licensed under the repository's
[MIT License](LICENSE).
