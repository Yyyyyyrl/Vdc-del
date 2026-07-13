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
  --candidate artifacts/candidate-characterization/manifest.json
```

The matrix exercises all parser spellings, numeric/error behavior, deterministic repeated output,
generated float/uchar/ushort inputs, gzip decoding, mesh invariants, and debug/dump artifacts. The
`local-data` tier described in `docs/testing.md` is intentionally separate because it depends on
the ignored `data/` and `tool/` trees.
