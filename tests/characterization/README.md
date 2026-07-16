# Characterization Baseline

Package 1 freezes the pre-refactor behavior at commit `10573c6` (`Preserve pre-refactor working
state`). The local oracle binaries and their captured outputs live under the ignored `artifacts/`
tree so generated binaries and meshes are never committed.

Baseline binary checksums on the initial AppleClang machine:

```text
ad2b56aff5e16bdb21937ad0e8ae0ad6e4b7bbb11b5c229212ee8266f8f8cbf2  vdc-del
f5ab29eb704064d6245cc4009d53472b01c57ead92e9aaa59fac3bbcc917bef9  vdc-meshdist
```

Capture a baseline:

```bash
python3 scripts/run_regression.py characterize \
  --binary artifacts/baseline-bin/vdc-del \
  --fixture-dir tests/fixtures \
  --output-dir artifacts/baseline-characterization
```

Capture a candidate and compare it:

```bash
python3 scripts/run_regression.py characterize \
  --binary build-local/vdc-del \
  --fixture-dir tests/fixtures \
  --output-dir artifacts/candidate-characterization
python3 scripts/run_regression.py compare \
  --baseline artifacts/baseline-characterization/manifest.json \
  --candidate artifacts/candidate-characterization/manifest.json \
  --meshdist build-local/vdc-meshdist \
  --require-mesh-distance \
  --output artifacts/characterization-comparison.json
```

The comparison automatically reads `intended_changes.json`; there is no ad hoc deviation allowlist.
Each registration constrains the exact manifest paths it permits. The command returns nonzero for a
matrix/fixture fingerprint mismatch, nondeterminism, an unregistered field deviation, a failed
distance measurement, or a sampled Hausdorff distance above the calibrated `1e-12` fraction of the
baseline bounding-box diagonal.
Registered coordinate-space changes can explicitly make the distance record-only while retaining
their invariant/bounds policy.

The 78-cell matrix exercises every parser spelling, the nominal/lattice-tie/zero/negative/near-range
isovalue tiers, supersampling factors 2 and 3, deterministic repeated output, float/uchar/ushort and
gzip storage, all generated-grid tiers, mesh invariants, debug/dump artifacts, and all six preserved
self-intersection environment toggles. The `local-data` tier described in `docs/testing.md` remains
separate because it depends on the ignored `data/` and `tool/` trees.

The environment cells use the tracked seed-23 random-integer fixture and known unresolved vertices
111 and 163. Each control removes only `observation_target` and retains any companion toggles. The
runner enforces `expected_observable`: vertex, vertex-list, dump-directory, and unresolved-A targets
must leave evidence; `VDC_LOG_SELFI_WITHIN` is legacy-inert, and intersection details are
conditionally inert for this fixture. Manifests and comparison reports use strict finite-number JSON
(`NaN` and infinities are rejected).

When the optional IJK generator is available, run a fresh differential spot check through both
binaries. Each output is generated twice and then measured with the calibrated mesh-distance tool:

```bash
python3 scripts/run_regression.py spot-check \
  --baseline-binary artifacts/baseline-bin/vdc-del \
  --candidate-binary build-local/vdc-del \
  --ijkgenscalar tool/ijkgenscalar \
  --meshdist build-local/vdc-meshdist \
  --output-dir artifacts/random-spot-check
```
