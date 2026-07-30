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
| 2026-07-29 | 985ed38 | OPT-2 (partial): flat reusable `SelfIntersectionScratch` in `check_self_intersection`, cross-cycle `Bbox_3` prefilter, pointer-based shared-vertex search in the triangle predicate | aneurysm 30.5 default | 3.629 s → 3.617 s (−0.33 %) | Cycle positioning 0.3421 s → 0.3314 s (**−3.12 %**) | G1 25/25 · G2 bitwise 7/7 configs + stats-JSON counters equal · G3 ASan/UBSan clean incl. real-data aneurysm, sanitized mesh byte-identical · G4 pass · G5 −0.02 % | **ACCEPTED (partial)** — target missed |
| 2026-07-29 | 985ed38 | OPT-2 (same change) | engine 100.5 default | 5.530 s → 5.531 s (+0.01 %) | Cycle positioning 0.1883 s → 0.1894 s (+0.56 %, within noise) | same | **ACCEPTED (partial)** — no effect expected |
| 2026-07-29 | 4217219 | OPT-8+9: dense visit-once flag replaces the `processed_edges` hash set; marked-facet CSR candidate filter skips the ring walk (`vdc_del_cycles.cpp`) | engine 100.5 default | 5.951 s → 5.399 s (**−9.28 %**) | Cycle topology 2.058 s → 1.663 s (**−19.22 %**) | G1 25/25 · G2 bitwise 7/7 configs · G3 ASan/UBSan clean incl. real-data engine, sanitized mesh byte-identical · G4 5/5 pairwise separated · G5 **−7.45 %** | **ACCEPTED** |
| 2026-07-29 | 4217219 | OPT-8+9 (same change) | aneurysm 30.5 default | 3.846 s → 3.709 s (−3.56 %) | Cycle topology 1.001 s → 0.854 s (**−14.72 %**) | same · G5 **−6.89 %** | **ACCEPTED** |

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

OPT-2 findings (2026-07-29), recorded because they correct the cost model the
review's OPT-2 entry was written against:

- **The escalation is not a latent cliff; it fires on aneurysm at default
  settings.** `unresolved_geometry_cases` is 368 there, so `had_unresolved` is
  true and the final scan runs over every active owner (~292 K) instead of the
  3 460 multi-cycle owners — 85× the intended surface. engine reports 0, which is
  why engine shows neither the regression nor any benefit.
- **A bounding-box prefilter cannot help within a cycle.** Every triangle of one
  cycle carries the owner's cycle isovertex as its apex, so any two of them share
  a vertex, their boxes always overlap, and the predicate never reaches the
  expensive disjoint-triangle branch. The prefilter is therefore applied to
  cross-cycle pairs only.
- **Most predicate time was neither geometry nor allocation.** In a 1 ms `sample`
  of aneurysm, `triangles_have_nontrivial_intersection` held 64 samples while the
  geometry it dispatches to held 16 and `do_intersect` held 1; the remainder was
  the per-pair shared-vertex search materializing six points. `vertex()` returns a
  const reference, so that search now runs on pointers.
- **Measure interleaved.** Running all baseline repetitions and then all candidate
  repetitions produced two false readings here — a −20 % "win" on Cycle repair and
  a −5.9 % "win" on aneurysm total, the latter with every untouched phase
  improving 5-9 %. Interleaving pre/post within each repetition removed both.
  Judge a delta by pairwise wins and distribution separation, not the medians
  alone: the accepted −3.12 % is 5/5 pairwise with max(post) < min(pre).
- **What remains in OPT-2 is not order-preserving.** Bounding the escalation to
  the owners that were actually attempted would drop diagnostics for any
  never-attempted single-cycle owner that self-intersects, so it changes the
  diagnostic surface and needs a registered intended change plus a re-bless. The
  ceiling it would recover is the rest of `check_self_intersection`, roughly
  88 ms of the aneurysm run.
- Raw interleaved timings and the pre-change binaries are under
  `artifacts/perf/20260729-opt2/`.

| 2026-07-29 | 790cde6 | OPT-12: rolling two-slab sample-sign precompute in `find_active_cubes` (`vdc_grid.cpp`) | engine 100.5 default | 5.204 s → 5.111 s (−1.80 %) | Active cubes 0.1468 s → 0.0532 s (**−63.76 %**) | G1 25/25 · G2 bitwise 7/7 configs · G3 ASan/UBSan clean incl. real-data aneurysm, sanitized mesh byte-identical · G4 5/5 pairwise · G5 flat | **ACCEPTED** |
| 2026-07-29 | 790cde6 | OPT-12 (same change) | aneurysm 30.5 default | 3.469 s → 3.252 s (**−6.26 %**) | Active cubes 0.2337 s → 0.0445 s (**−80.96 %**) | same | **ACCEPTED** |

Cumulative effect of OPT-2, OPT-8+9 and OPT-12 (interleaved, median of 5, both
sides measured through `-stats_json`): engine **5.765 s → 5.182 s (−10.1 %)**,
aneurysm **3.811 s → 3.298 s (−13.5 %)**, against `985ed38`. Comparing to the frozen
pre-refactor oracle gives roughly −22 % and −20 %, but treat those as approximate:
the oracle reports `[TIMING] Total` (6.6 s on engine) separately from
`Total Processing Time` (8.6 s), and neither is defined identically to the
`total_seconds` used here.

OPT-12 finding (2026-07-29) — **a transient allocation can cost more than the phase
it speeds up:**

The first implementation precomputed sample signs for the whole volume, a 16.7 MB
transient `vector<unsigned char>` freed before the next phase. It hit its target
(Active cubes −64 % engine, −81 % aneurysm) and still **failed G4**: Cycle repair
regressed **+26 % on engine and +25 % on aneurysm, 0/5 pairwise**, and engine total
came out +1.10 % — worse overall despite a phase getting three times faster. The
regression was not noise and not in the touched code. It cancelled exactly the
incidental ~20 % Cycle repair gain that OPT-8+9 had produced: engine repair went
0.668 s back to 0.845 s, which is the pre-OPT-8+9 value of 0.851 s. Allocating and
freeing 16.7 MB was enough to undo it, which also confirms that the OPT-8+9 repair
gain really was the allocator effect it was recorded as, and that it is fragile.

Rewriting it to roll two slabs (131 KB on a 256³ grid — a cube spans only k and
k+1) kept the full target gain and removed the regression: Cycle repair +0.31 % and
−0.07 %, totals −1.80 % and −6.26 %, both 5/5 pairwise. **Size the scratch to the
stencil, not to the volume**, and read total alongside the target phase — a target
measured alone would have shipped the slower binary.

OPT-8+9 findings (2026-07-29):

- **OPT-8 as specified in the review is not order-preserving.** The slot written by
  `build_directed_facet_matching` is
  `facet_matching[facet].cycleMatchingFacet[slot of first_owner]`, and `first_owner`
  is the vertex the outer loop is standing on. Visiting edge AB from A and from B
  writes *different* slots, so which endpoint wins — decided today by `processed_edges`
  plus finite-vertex order — is part of the map's content. A single sweep over
  `dt.finite_edges()` would change it. What was implemented instead keeps the loop
  structure and only replaces the dedup mechanism: edge AB is a repeat exactly when
  B already had its turn as an owner, so a dense per-vertex flag answers the same
  question with no hashing and the same winner.
- **OPT-9 holds as specified**, because `facet_is_valid_for_cycle_matching` requires
  `isosurface_facets[facet_index]`. The candidate set is built from the edges of every
  marked facet, which is a superset of the edges that can produce a pair, so skipped
  edges are exactly the ones that would have returned empty. It is applied as a filter
  inside the existing loop rather than as a new iteration order, again to keep the
  winner selection intact. Storage is CSR with duplicate neighbours and a linear scan;
  a per-vertex vector would have reintroduced the allocation storm OPT-1 removed, and
  sorting ~3.8 M entries would have cost more than the ring walks it saves.
- **The Cycle repair phase also improved ~20 %, and that is not a direct attribution.**
  Repair (`modify_cycles_pass`) does not call `build_directed_facet_matching`; the only
  call is in `compute_facet_cycles` under the CycleTopology phase. The most plausible
  cause is allocator pressure: removing a ~3.3 M-node hash set is also what produced
  the −7 % RSS. Recorded as an observation, not a claim.
- G5 improved rather than regressing: engine 1.328 GB → 1.229 GB, aneurysm 847 MB →
  789 MB. Raw timings under `artifacts/perf/20260729-opt89/`.

## Deferred: OPT-2b, bounding the validation escalation

Status: **deferred 2026-07-29, awaiting a decision.** Not scheduled; recorded here
so the analysis is not repeated.

`make_resolution_result` scans every active owner whenever `statistics.had_unresolved`
is set, instead of the multi-cycle owners it scans otherwise
([cycle_positioning.cpp](../src/cycles/cycle_positioning.cpp), the
`sorted_active_owners(dt)` branch). The comment explains the intent: a recorded
unresolved attempt may have come from a targeted single-cycle boundary fan, so the
scan widens to be safe. It is a blunt stand-in for "scan the owners that were
actually attempted", because only a bool and a count are kept, not the owner set.

Why it matters: on `aneurysm 30.5` at default settings the flag is set
(`unresolved_geometry_cases` = 368), so the scan covers ~292 K owners rather than
3 460 — 85× the intended surface. `engine 100.5` reports 0 and never escalates.

Why it was not done under OPT-2: narrowing the scan to
`multi_cycle_vertices ∪ attempted_owners` is **not** behavior-preserving. A
single-cycle owner that self-intersects but was never attempted is reported today
and would not be reported after the change. Whether such an owner can exist is not
proven either way; the corpus is evidence, not a proof.

What it would take: record the attempted-owner set during the resolution passes;
register the narrowed diagnostic surface in `docs/intended_changes.md`; re-bless the
characterization goldens; and gate on quality invariants rather than bitwise output.
The recoverable ceiling is the remainder of `check_self_intersection`, roughly 88 ms
of the aneurysm run — worth having, but it trades a quality diagnostic for runtime,
and diagnostics were deliberately kept as diagnostics.
