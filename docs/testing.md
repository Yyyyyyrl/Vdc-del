# Testing

VDC-del uses Catch2-based C++ unit tests, Python integration checks, a generated characterization
matrix, and optional local benchmark/data tiers. CTest is the entry point for correctness checks.

## Configure once

Tests require Python 3. The first test-enabled configure fetches pinned Catch2 3.8.1 unless its source
is already cached or supplied with `FETCHCONTENT_SOURCE_DIR_CATCH2`.

```sh
cmake --preset dev -DTEEM_ROOT=/path/to/teem
cmake --build --preset dev --parallel
ctest --preset dev
```

CTest's `--output-on-failure` behavior is part of each test preset. To list tests and labels:

```sh
ctest --test-dir build-dev --show-only=json-v1
```

## Test layers

`unit` covers scalar grids, CLI parsing/help generation, diagnostics and metrics, Delaunay identity,
cycle topology/positioning types, the production triangle predicate, mesh completeness and writers,
NRRD validation, and `vdc-meshdist` known answers.

```sh
ctest --test-dir build-dev -L unit --output-on-failure
```

`integration` covers cycle-topology snapshots, per-pass isovertex-position snapshots, OFF/PLY
snapshots, and timing-report compatibility. These tests require `vdc-del`, so they are absent from a
no-Teem build.

```sh
ctest --test-dir build-dev -L integration --output-on-failure
```

`characterization` includes the integration parity tests and the deterministic generated matrix. It
captures CLI status/text, mesh bytes and invariants, dump/trace artifacts, and repeated-run
determinism.

```sh
ctest --test-dir build-dev -L characterization --output-on-failure
```

Small `float`, gzip, `uchar`, and `ushort` fixtures under `tests/fixtures/` are tracked. Generated
outputs belong under ignored build or `artifacts/` directories. Machine-local corpora under `data/`
and external IJK tools under `tool/` are optional and must not become prerequisites for the default
CTest suite.

## Frozen-baseline regression

The frozen pre-refactor oracle and captures are local ignored artifacts. The matrix definition is
tracked in `tests/characterization/matrix.json`; approved behavioral differences are tracked in
`docs/intended_changes.md`.

```sh
python3 scripts/run_regression.py characterize \
  --binary artifacts/baseline-bin/vdc-del \
  --fixture-dir tests/fixtures \
  --output-dir artifacts/baseline-characterization

python3 scripts/run_regression.py characterize \
  --binary build-release/vdc-del \
  --fixture-dir tests/fixtures \
  --output-dir artifacts/candidate-characterization

python3 scripts/run_regression.py compare \
  --baseline artifacts/baseline-characterization/manifest.json \
  --candidate artifacts/candidate-characterization/manifest.json
```

The comparison command returns nonzero for unregistered differences. Pure code motion requires
byte-identical meshes. A registered numerical change must retain the invariants and tolerance stated
in the behavior-change table. Never update a golden merely to make a failure disappear: establish
whether it is a defect, an intended registered change, or nondeterminism first.

## Benchmark runner

`scripts/run_benchmarks.py` is the standard-library-only entry point for reproducible local dataset,
exhaustive, random, and baseline/candidate comparisons. It executes subprocess argument arrays,
records exact commands, revision and tool versions, writes `report.json` and `results.csv` beneath
`artifacts/` by default, and returns nonzero when a run or required comparison fails.

Run its generated help for the authoritative arguments:

```sh
python3 scripts/run_benchmarks.py --help
python3 scripts/run_benchmarks.py datasets --help
python3 scripts/run_benchmarks.py exhaustive --help
python3 scripts/run_benchmarks.py random --help
python3 scripts/run_benchmarks.py compare --help
```

A small dataset run without optional IJK quality analysis and a subsequent comparison look like:

```sh
python3 scripts/run_benchmarks.py datasets \
  --binary build-release/vdc-del \
  --data-dir data/volvis \
  --dataset fuel \
  --skip-ijk \
  --output-dir artifacts/benchmarks/baseline

python3 scripts/run_benchmarks.py compare \
  --baseline artifacts/benchmarks/baseline \
  --candidate artifacts/benchmarks/candidate \
  --max-regression-percent 10
```

External IJK executables are optional benchmark dependencies, not correctness dependencies. Pass
their paths explicitly when a selected benchmark mode needs them. Results and generated meshes stay
under `artifacts/`; do not commit them.

## Local CI-equivalent matrix

Hosted CI is intentionally deferred until Teem provisioning and caching are defined. Before merging,
the standard entry point is the local CI driver:

```sh
python3 scripts/run_ci_checks.py \
  --teem-root /path/to/teem \
  --catch2-source /path/to/Catch2-3.8.1
```

With no `--profile`, it runs all five strict profiles. `--profile` is repeatable when only selected
rows are needed:

```sh
python3 scripts/run_ci_checks.py \
  --profile ci-release \
  --profile ci-core \
  --teem-root /path/to/teem
```

The driver configures, builds, and tests each profile. Release, core, and the optional CGAL row also
install to fresh staging prefixes and smoke-test the installed programs. It accepts `--build-root`,
`--generator`, `--jobs`, and `--cxx-compiler` overrides; `--catch2-source` supplies the pinned
FetchContent source for an offline run. Run `python3 scripts/run_ci_checks.py --help` for the
authoritative arguments.

The presets cover:

| Preset | Check |
|---|---|
| `ci-debug` | Debug extractor build, warnings as errors, all available CTest labels |
| `ci-release` | Release extractor build, warnings as errors, tests, install, and installed-program smoke |
| `ci-core` | Release no-Teem build, warnings as errors, tests, install, and `vdc-meshdist` smoke |
| `ci-asan` | Debug extractor build with ASan/UBSan, warnings as errors, and unit/integration tests |
| `ci-cgal` | Release opt-in CGAL mesher build, experimental smoke tests, install, and installed-program smoke |

The behavior and performance gates complement that compile/test/install matrix:

- characterize twice, compare with the approved baseline, and require zero unregistered deviations;
- run interleaved baseline/candidate measurements and require the candidate median to be no more than
  10% slower;
- run optional machine-local dataset/IJK benchmark profiles when a change touches their scope.

The strict presets can also be invoked directly. For example:

```sh
cmake --preset ci-release -DTEEM_ROOT=/path/to/teem
cmake --build --preset ci-release --parallel
ctest --preset ci-release
```

The sanitizer option is supported with Clang-family and GNU compilers. Platform matrix coverage is
Ubuntu/GCC Debug and Release, Ubuntu/Clang strict warnings, macOS/AppleClang, and ASan/UBSan. The
experimental CGAL mesher remains isolated in `ci-cgal` and does not affect the default build.

## Failure triage

1. Re-run the single CTest with `--output-on-failure -R <name>`.
2. Inspect the failing run's ignored artifact directory; do not edit the frozen baseline.
3. Re-run twice to distinguish deterministic failure from ordering/state leakage.
4. Use `vdc-meshdist` and mesh invariants to separate byte-order changes from geometric changes.
5. If behavior was intentionally changed, add its rationale and affected cells to
   `docs/intended_changes.md` before accepting new artifacts.
