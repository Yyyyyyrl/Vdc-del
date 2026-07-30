# Performance Ledger

Longitudinal record of performance-affecting changes. Protocol: Part V.3.1 of the
post-refactor review (median of 3 runs, idle machine, phase timers via
`-timing_stats`; gates G1 correctness / G2 bitwise / G3 sanitizer / G4 performance /
G5 memory). Raw timing logs are retained under `artifacts/perf/<date>-<change>/`
(untracked) from OPT-2 onward; OPT-1's raw logs were not kept, so the medians in its
rows below are the only surviving record of that measurement.

Machine reference: Apple Silicon, macOS (Darwin 27), AppleClang, Release `-O3`,
single-threaded. Re-baseline all comparisons when the machine or toolchain changes.

| Date | Base rev | Change | Corpus cell | Total before → after | Target phase before → after | Gates | Verdict |
|---|---|---|---|---|---|---|---|
| 2026-07-19 | e0ec5c0 | OPT-1: scratch reuse in cycle build/repair (`vdc_del_cycles.cpp`: `EdgeMatchingScratch`, `RepairCycleScratch`, linear-scan group test) | engine 100.5 default | 7.03 s → 5.58 s (−21 %) | CycleDetection 3.67 s → 2.54 s (−31 %) | G1 22/22 · G2 bitwise 7/7 configs · G3 ASan/UBSan clean + identical outputs · G4 pass | **ACCEPTED** |
| 2026-07-19 | e0ec5c0 | OPT-1 (same change) | aneurysm 30.5 default | 4.63 s → 3.67 s (−21 %) | CycleDetection 2.00 s → 1.31 s (−35 %) | same | **ACCEPTED** |

Notes:

- **G5 is always-on as of 2026-07-19**: every change must show max RSS within +3 %
  on engine + aneurysm, measured with `/usr/bin/time -l` against the pre-change binary.
- OPT-1 G5 result: engine 1.318 GB → 1.328 GB (+0.75 %), aneurysm 845 MB → 851 MB
  (+0.7 %) — PASS (within run noise).
- OPT-1 vs the frozen **pre-refactor oracle** (`artifacts/baseline-bin/vdc-del`):
  engine −24 %, aneurysm −15 % — the refactored binary now beats the pre-refactor
  baseline on every measured cell.
- Post-OPT-1 fine profile (macOS `sample`, 1 ms) and the extended catalog
  OPT-8…OPT-12 with per-item acceptance metrics live in Part V-B/V-C of the
  post-refactor review document; measured memory budget: cells 128 B × 2.56 M
  = 328 MB dominate engine's 1.33 GB peak; OPT-4 saves a hard 61 MB.
- Aneurysm IsovertexComputation after OPT-1: 0.34 s (pre-patch 0.40 s, oracle
  0.20 s). The remaining gap is the always-on final self-intersection validation
  scan — tracked as OPT-2, still open.
- G2 corpus for OPT-1: fuel/engine/aneurysm defaults, `engine -max_sep 1.5`,
  `fuel -max_sep 1.5 -pair_decider`, `engine -no_modcyc`, `aneurysm -no_modcyc`
  — all byte-identical to the pre-change binary.
