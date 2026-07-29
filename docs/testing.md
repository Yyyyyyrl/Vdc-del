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
  --candidate artifacts/candidate-characterization/manifest.json \
  --meshdist build-release/vdc-meshdist \
  --require-mesh-distance \
  --output artifacts/characterization-comparison.json
```

The comparison consumes `tests/characterization/intended_changes.json` and returns nonzero for
matrix or fixture-fingerprint mismatches, nondeterminism, unregistered differences, or failed
mesh-distance bounds. Pure code motion still requires byte-identical meshes; the sampled distance
adds an independently calibrated `1e-12` fraction of the baseline bounding-box diagonal when both
captures contain a nonempty OFF mesh. A registered numerical change must retain the invariants and
tolerance stated in the behavior-change table. Never update a golden merely to make a failure
disappear: establish whether
it is a defect, an intended registered change, or nondeterminism first.

The generated tier contains 78 deterministic cells. It includes the plane, sphere, saddle,
boundary-crossing, checkerboard/multi-cycle, minimal-grid, empty-surface, nonuniform-origin,
anisotropic, and thin-slab fields; nominal, lattice-tie, zero, negative, and near-range isovalues;
supersampling factors 2 and 3; and every self-intersection trace environment toggle. The six toggles
are cleared from the inherited process environment before each case and then set only as declared by
the matrix. The active cases use `randomint_seed23_ascii.nrrd` at isovalue 5 with known unresolved
multi-cycle vertices 111 and 163. Each toggle cell removes only its targeted variable while keeping
required companion variables in a control run. Vertex, vertex-list, dump-directory, and unresolved-A
controls must produce evidence. `VDC_LOG_SELFI_WITHIN=1` remains legacy-inert, and the intersection
detail toggle is conditionally inert because this fixture produces no detail events; both must
remain behaviorally identical to their targeted controls.

The random differential gate remains optional because `ijkgenscalar` is external. When available,
it generates each fresh field once, runs both binaries twice on that exact field, checks
determinism, verifies the field hash before and after every extraction, and measures the
baseline/candidate outputs:

```sh
python3 scripts/run_regression.py spot-check \
  --baseline-binary artifacts/baseline-bin/vdc-del \
  --candidate-binary build-release/vdc-del \
  --ijkgenscalar tool/ijkgenscalar \
  --meshdist build-release/vdc-meshdist \
  --output-dir artifacts/random-spot-check
```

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

Comparison enforces the selected total metric and every comparable, positive-baseline per-phase
median at the same 10% bound by default. A positive baseline phase missing from the candidate is a
failure; new candidate phases and zero-duration baseline medians are recorded as not comparable
while the total bound still applies. Use `--max-phase-regression-percent` only when a separately
justified phase bound is needed. If both reports were run with `--keep-meshes`, pass `--meshdist` to
record and enforce the sampled baseline/candidate distance. `--require-mesh-distance` requires that
tool and turns a missing retained OFF mesh into a failure. Input and emitted JSON reports reject
`NaN` and infinities at every nesting level.

A random benchmark A/B uses the same seed/settings and retained outputs on both sides:

```sh
python3 scripts/run_benchmarks.py random \
  --binary artifacts/baseline-bin/vdc-del \
  --ijkgenscalar tool/ijkgenscalar --skip-ijk --keep-fields --keep-meshes \
  --seed 23 --output-dir artifacts/benchmarks/random-baseline
python3 scripts/run_benchmarks.py random \
  --binary build-release/vdc-del \
  --ijkgenscalar tool/ijkgenscalar --skip-ijk --keep-fields --keep-meshes \
  --seed 23 --output-dir artifacts/benchmarks/random-candidate
python3 scripts/run_benchmarks.py compare \
  --baseline artifacts/benchmarks/random-baseline \
  --candidate artifacts/benchmarks/random-candidate \
  --meshdist build-release/vdc-meshdist --require-mesh-distance
```

## Opt-in local-data characterization

The manual local-corpus gate uses benchmark reports for timing, retained meshes, input fingerprints,
and every `ijkmeshinfo` invariant. It records existing non-manifold or intersection counts rather
than assuming every legacy output is clean; comparison requires candidate metrics to equal the
frozen baseline. Capture both sides on the same host with identical settings:

```sh
python3 scripts/run_benchmarks.py datasets \
  --binary artifacts/baseline-bin/vdc-del \
  --data-dir data/volvis --ijkmeshinfo tool/ijkmeshinfo \
  --case fuel:70.5 --case aneurysm:30.5 \
  --case engine:100.5 --case silicium:120.5 \
  --configuration default \
  --jobs 1 --repetitions 3 --quality-policy record --keep-meshes \
  --output-dir artifacts/local-data/baseline

python3 scripts/run_benchmarks.py datasets \
  --binary build-release/vdc-del \
  --data-dir data/volvis --ijkmeshinfo tool/ijkmeshinfo \
  --case fuel:70.5 --case aneurysm:30.5 \
  --case engine:100.5 --case silicium:120.5 \
  --configuration default \
  --jobs 1 --repetitions 3 --quality-policy record --keep-meshes \
  --output-dir artifacts/local-data/candidate

python3 scripts/run_benchmarks.py compare \
  --baseline artifacts/local-data/baseline \
  --candidate artifacts/local-data/candidate \
  --max-regression-percent 10 \
  --ignore-phase-regressions \
  --meshdist build-release/vdc-meshdist \
  --require-mesh-distance \
  --output-dir artifacts/local-data/comparison
```

This cross-revision gate treats the reported total median as authoritative. The modular pipeline
moves validation and data preparation between named phases, so its individual phase medians are
retained as telemetry but are not compared to the pre-refactor phase boundaries. Comparisons
between builds with the same stage layout keep the runner's default per-phase enforcement.

Expose the same A/B gate through CTest by opting in at configure time. Configuration fails if the
corpus, IJK executable, or frozen report is missing; default builds remain independent of them:

```sh
cmake --preset dev \
  -DVDC_ENABLE_LOCAL_DATA_TESTS=ON \
  -DVDC_LOCAL_DATA_DIR="$PWD/data/volvis" \
  -DVDC_LOCAL_IJKMESHINFO="$PWD/tool/ijkmeshinfo" \
  -DVDC_LOCAL_BASELINE_REPORT="$PWD/artifacts/local-data/baseline" \
  -DVDC_LOCAL_DATA_CASES='fuel:70.5;aneurysm:30.5;engine:100.5;silicium:120.5'
ctest --preset dev -L local-data
```

Comparison rejects changes in mode, job count, timing mode, repetitions, host
platform/machine/processor/CPU count, input bytes, or IJK metrics. Retained OFF files are rehashed
before `vdc-meshdist`; its threshold is a fraction of the baseline bounding-box diagonal.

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

## Paper-experiment suite (`scripts/run_experiments.py`)

Package 13 (E4/E5) replaces the ad hoc workflows behind `analysis/*.csv` with a
reproducible driver. Every subcommand records `provenance.json` (git revision,
exact command, tool paths) beside `results.csv`, uses `vdc-del -stats_json` for
counters/timings and the `run_benchmarks.py` ijkmeshinfo parser for quality,
and exits nonzero on any failure. Outputs default to
`artifacts/experiments/<UTC stamp>-<kind>/`.

```sh
# Quality/quantity sweeps (pair_decider_sweep / sliver_flip_ablation schemas):
python3 scripts/run_experiments.py pair-sweep \
  --binary build-release/vdc-del --case aneurysm:30.5 \
  --base-flags "-sep_dist 2 -sep_split 2"
python3 scripts/run_experiments.py dihedral-ablation \
  --binary build-release/vdc-del --case aneurysm:30.5 \
  --base-flags "-sep_dist 2 -sep_split 2" --threshold 10

# Hausdorff vs analytic level sets (torus_hausdorff schema):
python3 scripts/run_experiments.py hausdorff-synthetic \
  --binary build-release/vdc-del --meshdist build-release/vdc-meshdist

# Hausdorff vs the trilinear interpolant via supersampled Marching Cubes
# (realdata_hausdorff schema); requires `unu` (Teem) and tool/ijkmcube:
python3 scripts/run_experiments.py trilinear-ref \
  --binary build-release/vdc-del --meshdist build-release/vdc-meshdist \
  --dataset data/volvis/fuel.nhdr --isovalue 70.5 --factor 3
```

Reproduction notes established while un-orphaning the committed `analysis/`
tables:

- The 2026-07 paper tables (`paper_regression`, `pair_decider_sweep`,
  `sliver_flip_ablation`) were generated with the legacy separation
  configuration **`-sep_dist 2 -sep_split 2`**; with it, the current binary
  reproduces the `aneurysm,30.5,flip` ablation row byte-for-byte
  (108990/215228 vertices/triangles, min/max angles 12.8366/141.119).
- In `trilinear-ref`, ijkmcube honors NRRD spacing and `unu resample` is
  cell-centered, so the correct reference mapping is identity scale with a
  **-(f-1)/(2f) per-axis offset** (`identity_cell_neg`); the script
  auto-calibrates among candidate conventions per run and records the choice
  in provenance. With it, the orphaned `fuel,vdc_old,full` Hausdorff row
  (3.2235 / 0.058 / 0.063) regenerates as 3.2218 / 0.053 / 0.062.
- `vdc-meshdist -implicit sphere|torus|plane ...` measures distance to exact
  analytic level sets (both directions: sampled mesh -> surface via closed-form
  distance, parametric surface -> mesh via the AABB tree); calibration cases
  live in `tests/integration/test_meshdist.py`.
