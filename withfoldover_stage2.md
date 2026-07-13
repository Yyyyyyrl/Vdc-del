# Stage 2 Self-Intersection Resolver (latest)
Date: 2026-01-31

This document describes the **current Stage 2 algorithm** used by `vdc-del` to resolve *local* self-intersections by repositioning per-cycle isovertices around Delaunay vertices.

Stage 2 lives in:
- `src/processing/vdc_del_cycles.cpp:2876` (`resolve_multicycle_self_intersections`)
- `src/processing/vdc_del_cycles.cpp:2529` (`resolve_multicycle_self_intersection_at_vertex`)

It is enabled whenever multi-cycle positioning is enabled (i.e., not `-position_multi_isov_on_delv`), and is additionally extended by `-foldover` to handle targeted single-cycle triangle-fan foldovers *during* Stage 2 (no separate “Stage 3 at the end”).

---

## 0. Terminology / context

### Delaunay vertex vs “isovertex”
- A **Delaunay vertex** (a CGAL `Vertex_handle`) corresponds to a site in the Delaunay triangulation.
- Around a Delaunay vertex, the isosurface facets incident to it are grouped into one or more **facet cycles** (`v->info().facet_cycles`).
- Each cycle has its own **cycle isovertex position** (`v->info().cycle_isovertices[cycle]`).

When the isosurface triangles are generated, each incident isosurface facet contributes a triangle whose vertices are:
1) the *cycle isovertex* at the central Delaunay vertex, and
2) the isovertices of the two other Delaunay vertices of that facet (in their appropriate cycles).

### What “self-intersection” means here
Stage 2 is about **local self-intersections in the triangles incident to a single Delaunay vertex**:
- **Between-cycle** intersections: triangles belonging to different cycles around the same Delaunay vertex intersect.
- **Within-cycle** intersections (“fan foldovers”): triangles within a single cycle’s triangle fan intersect in a non-trivial way.

The core predicate is:
- `src/processing/vdc_del_cycles.cpp:1267` (`check_self_intersection`)

It constructs the local triangles for each cycle (`collect_cycle_triangles`) and checks triangle-triangle intersections using `triangles_have_nontrivial_intersection(...)`.

---

## 1. Inputs/outputs of Stage 2

### Inputs
Stage 2 gets:
- The Delaunay triangulation `dt` (with computed cycles and initialized isovertices).
- A direct cell lookup `cell_by_index` for fast access (`Cell_handle` by `cell->info().index`).
- A list of **multi-cycle** vertices (`multi_cycle_vertices`), produced by Stage 1 initialization.
- `CycleIsovertexOptions options`, mainly:
  - `options.use_sep_dir` (use separation-direction candidates for 2-cycle cases),
  - `options.foldover` (enable within-cycle foldover correction during Stage 2),
  - `options.multi_isov_trace` and `options.multi_isov_trace_dir` (dump traces).
- `foldover_sphere_radius` (a global scale computed from grid spacing, `sep_split`, `supersample_r`) used as a fallback movement scale.

### Outputs / side effects
Stage 2:
- Mutates `v->info().cycle_isovertices` for some vertices (both multi-cycle, and (when `-foldover`) a targeted set of single-cycle boundary vertices).
- Updates `IsovertexComputationStats` counters.
- Optionally emits trace dumps and logs (see “Debugging hooks” below).

---

## 2. High-level structure: stabilization passes

Stage 2 is implemented as a small number of **stabilization passes**:
- `MAX_MULTI_CYCLE_PASSES = 3`
- Early exit when a pass makes **no changes**.

Why passes?
- Repositioning isovertices near one multi-cycle vertex can change local triangles adjacent to another multi-cycle vertex.
- Therefore Stage 2 iterates to settle cascaded conflicts.

### Per-pass work
Each Stage 2 pass does two things:
1) Processes all multi-cycle vertices with the multi-cycle resolver.
2) If `-foldover` is enabled, also processes a targeted set of single-cycle boundary vertices with the foldover resolver.

Both steps may move isovertices. If *any* isovertices moved, Stage 2 runs another pass.

---

## 3. Stage 2 core loop (overall pseudocode)

This is a direct, structured restatement of `resolve_multicycle_self_intersections()`:

```text
foldover_boundary_vertices =
  if options.foldover:
    collect boundary vertices around ALL multi-cycle cycles
  else:
    empty

for pass in 1..MAX_MULTI_CYCLE_PASSES:
  any_changed = false
  pass_detected/resolved/unresolved = 0

  # (A) Multi-cycle vertices
  for v in multi_cycle_vertices:
    if v inactive/dummy or cycles<2: continue
    before = v.cycle_isovertices
    result = resolve_multicycle_self_intersection_at_vertex(v, ...)
    update stats + pass counters
    if v.cycle_isovertices moved relative to before:
      any_changed = true
    record v as modified if result != NOT_NEEDED

  # (B) Targeted single-cycle boundary vertices (foldover-only)
  if options.foldover:
    for v in foldover_boundary_vertices:
      if v inactive/dummy: continue
      if v is not single-cycle: continue
      if v fan size < 4: continue
      before = v.cycle_isovertices
      result = try_resolve_cycle_fan_foldover_at_vertex_cycle(v, cycle=0, ...)
      update stats + pass counters
      if v.cycle_isovertices moved relative to before:
        any_changed = true

  stats.self_intersection_detected += pass_detected
  stats.self_intersection_resolved += pass_resolved
  log pass summary (if pass_detected>0)

  if !any_changed:
    break

finalize tracing (if enabled)
return modified_multi_cycle_vertices
```

Important nuance:
- A resolver may return `UNRESOLVED` **but still move isovertices** (a partial improvement).
- Stage 2 explicitly detects movement and continues passes even on unresolved results.

---

## 4. Multi-cycle per-vertex resolver (detailed)

The per-vertex resolver is `resolve_multicycle_self_intersection_at_vertex()` and is only called for vertices with `num_cycles >= 2`.

### Step 4.1: cheap sufficient-condition skip
Stage 2 first tries to avoid expensive triangle-triangle tests:

`multicycle_is_definitely_separated_by_bisecting_planes(v, positions, ...)` returns “definitely separated” if:
- every cycle fan has `< 4` facets (so within-cycle foldover is impossible), and
- every pair of cycles is separated by the bisecting-plane test using the cycle boundary geometry.

If this sufficient condition holds, Stage 2 returns `NOT_NEEDED`.

### Step 4.2: detect actual local self-intersection
If the sufficient condition fails, Stage 2 computes:
- `baseline_positions = cycle_isovertices`
- `check_self_intersection(v, baseline_positions, ...)`

If no self-intersection is found, return `NOT_NEEDED`.

If a self-intersection is found, Stage 2 also computes a *witness*:
- `find_self_intersection_witness(v, baseline_positions, ...)`

The witness identifies:
- which two cycles intersected (`cycle0`, `cycle1`),
- and which two local triangles were the first detected intersecting pair.

### Step 4.3: handle within-cycle witness first (foldover-aware)
If `options.foldover` is enabled and the witness is within the same cycle (`cycle0 == cycle1`), Stage 2 attempts a **within-cycle fan-foldover correction** *before* attempting between-cycle separation.

Rationale:
- Between-cycle separation candidates are often irrelevant when the intersection is entirely inside one cycle’s fan.
- If we can un-fold the fan first, later between-cycle separation can work on a cleaner baseline.

Mechanism:
- Calls `try_resolve_cycle_fan_foldover_at_vertex_cycle(v, witness.cycle0, ...)`.
- If that returns `RESOLVED`, Stage 2 returns immediately.
- If it returns `UNRESOLVED`, Stage 2 keeps the updated positions (if any) and continues into between-cycle resolution.

### Step 4.4: resolve between-cycle conflicts by deterministic geometric separation
Stage 2 then calls:
- `try_resolve_multicycle_by_cycle_separation_tests(v, cycle_isovertices, ..., use_sep_dir=options.use_sep_dir)`

This routine is the “between-cycle” resolver (and also the fallback for multi-cycle cases that remain intersecting).

Key behaviors:

#### (a) 2-cycle vertices
For `num_cycles == 2`, Stage 2:
- Generates a small deterministic candidate set.
  - If `-use_sep_dir` is enabled:
    - tries “sep-dir” candidates for cycle0 and/or cycle1 (if a separating direction exists),
    - then falls back to reflection candidates if nothing resolves.
  - If `-use_sep_dir` is disabled:
    - uses reflection-based candidates only (diametric reflections through the Delaunay site).
- Evaluates each candidate by:
  - counting local self-intersection pairs (`count_self_intersection_pairs`),
  - tracking the best `RESOLVED` candidate,
  - otherwise the best “IMPROVED” candidate (strictly fewer intersections),
  - tie-breaking by minimal total movement (`move2`).

Return:
- `RESOLVED` if any candidate yields zero local intersections.
- `UNRESOLVED` if only an “improved” candidate exists (and Stage 2 keeps that candidate).
- `UNRESOLVED` with positions reset to baseline if nothing improves.

#### (b) 3+ cycle vertices
For `num_cycles >= 3`, Stage 2 does:
1) A **pairwise pass loop** (`MAX_PAIRWISE_PASSES = 6`):
   - iterates over each cycle pair (a,b),
   - uses `try_separate_cycle_pair_positions_A(...)` to produce updated positions,
   - applies changes if above a small movement threshold (`change_eps2`),
   - repeats while changes occur.
2) Validates:
   - if `check_self_intersection(...)` passes after the pairwise passes:
     - returns `RESOLVED` if anything changed, else `NOT_NEEDED`.
3) If still intersecting:
   - evaluates a deterministic candidate set including:
     - the pairwise attempt result,
     - “move cycle to center”,
     - “shrink cycle halfway to center”,
     - self-reflection per cycle,
     - “reflect cycle a from cycle b” (cross reflections),
   - selects best resolved / improved / best-any similarly to the 2-cycle case.

Return:
- `RESOLVED` if any candidate yields zero local intersections.
- else `UNRESOLVED` (may still move to the best improved candidate).

---

## 5. Targeted boundary single-cycle processing (foldover-only)

The aneurysm failures motivating this change were **single-cycle fan foldovers** adjacent to multi-cycle regions. Stage 2 previously never visited those vertices.

When `-foldover` is enabled, Stage 2 now:
1) Builds `foldover_boundary_vertices` once at the start of Stage 2:
   - for each multi-cycle vertex and each of its cycles,
   - gathers boundary vertices of that cycle fan (`gather_cycle_boundary_info`),
   - deduplicates by vertex index.
2) In every Stage 2 pass, iterates those boundary vertices and, for each vertex:
   - only processes it if it is **single-cycle** and its fan has `>= 4` facets,
   - calls the deterministic foldover resolver on cycle 0.

This preserves “minimal overhead” by:
- not scanning all single-cycle vertices in the triangulation, and
- only running foldover logic where multi-cycle geometry makes foldovers likely.

---

## 6. Deterministic foldover resolver (within-cycle fan unfolding)

This resolver is `try_resolve_cycle_fan_foldover_at_vertex_cycle()`.

### Preconditions
The foldover resolver returns `NOT_NEEDED` unless:
- the chosen cycle has at least 4 facets (so a within-cycle intersection is possible), and
- the fan triangles at the *current* isovertex actually contain a non-trivial within-cycle intersection.

### Geometry it uses
For the cycle `cycle_idx` at vertex `v`, it collects the local fan triangles:
- `tris = collect_cycle_triangles(dt, v, cycle_idx, baseline_p, cell_by_index)`

From these triangles it computes:
1) `fan_normal_dir`: normalized sum of triangle normals (`sum_n`).
2) `boundary_centroid_dir`: direction from the Delaunay site to the centroid of the fan’s boundary vertices.
3) A local movement scale:
   - `min_boundary_radius = min ||boundary_vertex - center||`
   - used to generate a small deterministic radius schedule.

### Candidate schedule (deterministic)
The resolver tries candidates in this exact order:
1) direction = `fan_normal_dir` (if available), else falls back
2) direction = `boundary_centroid_dir` (if available and not redundant)
3) (fallback) direction = fixed axis (degenerate case)

For each direction:
- choose a deterministic preferred sign (if baseline is already off-center, prefer sign aligning with baseline radial direction),
- try signs in order `+` then `-`,
- for each sign, try radii in increasing order:
  - if baseline radius > 0: use baseline radius only (mostly direction change)
  - else: try `r ∈ {0.10, 0.20, 0.35, 0.50} * min_boundary_radius`
  - if boundary scale unavailable: fall back to the global `foldover_sphere_radius`

Candidate point:
`p_new = center + sign * r * dir`

### Acceptance
For each candidate:
1) First check that the **within-cycle foldover is gone**:
   - `!cycle_fan_has_within_cycle_intersection(dt, v, cycle_idx, p_new, cell_by_index)`
2) If that passes, update that cycle isovertex and run the full local check:
   - if `!check_self_intersection(...)`, return `RESOLVED`
   - else return `UNRESOLVED` (the move fixed the within-cycle foldover but there is still some other local intersection)

If no candidate removes the within-cycle foldover, revert and return `UNRESOLVED`.

---

## 7. Debugging hooks (useful when validating Stage 2)

Stage 2 includes several debugging features:

### Vertex-level trace (stderr)
- `VDC_TRACE_SELFI_VERTEX=<id>`
- `VDC_TRACE_SELFI_VERTICES=<id0,id1,...>`

These enable extra prints and also gate stage dumps.

### Dump local triangles/points as VTK
- `VDC_TRACE_SELFI_DUMP_DIR=/path/to/outdir`

When combined with the trace vertex env vars above, Stage 2 dumps:
- baseline stage: `selfi_v<id>_baseline.vtk` and `_points.vtk`
- post-foldover stage: `selfi_v<id>_fan.vtk` and `_points.vtk` (when within-cycle handled)
- post-geometric stage: `selfi_v<id>_A.vtk` and `_points.vtk`
- cycle metadata: `selfi_v<id>_cycles.txt`

### Extra intersection detail logs
- `VDC_TRACE_SELFI_INTERSECTION_DETAILS=1`

---

## 8. Flowchart

The following flowchart captures the Stage 2 control flow at the level that matches the implementation.

```mermaid
flowchart TD
  A[Stage 2: resolve_multicycle_self_intersections] --> B{options.foldover?}
  B -- yes --> C[Collect foldover_boundary_vertices around multi-cycle cycles]
  B -- no --> C0[foldover_boundary_vertices = empty]
  C --> D
  C0 --> D

  D[for pass=1..MAX_MULTI_CYCLE_PASSES] --> E[any_changed=false; pass counters=0]

  E --> F[Process multi-cycle vertices]
  F --> G{v active & non-dummy & cycles>=2?}
  G -- no --> F
  G -- yes --> H[resolve_multicycle_self_intersection_at_vertex(v)]

  H --> I{status != NOT_NEEDED?}
  I -- yes --> J[Update stats + pass counters]
  I -- no --> J0[pass_detected unchanged]
  J --> K{isovertices moved?}
  J0 --> K
  K -- yes --> L[any_changed=true]
  K -- no --> F
  L --> F

  F --> M{options.foldover?}
  M -- no --> Q[Accumulate pass stats; maybe log]
  M -- yes --> N[Process foldover_boundary_vertices]

  N --> O{v is single-cycle & fan>=4 & active?}
  O -- no --> N
  O -- yes --> P[try_resolve_cycle_fan_foldover_at_vertex_cycle(v, cycle=0)]
  P --> P2[Update stats + pass counters; if moved -> any_changed=true]
  P2 --> N

  Q --> R{any_changed?}
  R -- yes --> D
  R -- no --> S[Break passes]

  S --> T[Finalize trace (if enabled)]
  T --> U[Return modified multi-cycle vertices]
```

And the key per-vertex flow inside `resolve_multicycle_self_intersection_at_vertex(v)`:

```mermaid
flowchart TD
  V0[resolve_multicycle_self_intersection_at_vertex(v)] --> V1{definitely separated by bisecting planes AND no within-cycle possible?}
  V1 -- yes --> V2[Return NOT_NEEDED]
  V1 -- no --> V3{check_self_intersection(baseline)?}
  V3 -- no --> V2
  V3 -- yes --> V4[Compute witness = find_self_intersection_witness]

  V4 --> V5{options.foldover AND witness is within-cycle?}
  V5 -- yes --> V6[try_resolve_cycle_fan_foldover_at_vertex_cycle(v, witness.cycle)]
  V6 --> V7{RESOLVED?}
  V7 -- yes --> V8[Return RESOLVED]
  V7 -- no --> V9[Continue (positions may be updated)]
  V5 -- no --> V9

  V9 --> V10[try_resolve_multicycle_by_cycle_separation_tests(v, use_sep_dir)]
  V10 --> V11{RESOLVED?}
  V11 -- yes --> V8
  V11 -- no --> V12[Return UNRESOLVED]
```

---

## 9. Practical usage knobs

Typical configuration relevant to Stage 2:

```bash
./vdc-del -sep_split 2 -sep_dist 2 -use_sep_dir -dihedral_angle_threshold 5 -foldover <isovalue> data/volvis/aneurysm.nhdr
```

To validate global output, use:

```bash
./tool/ijkmeshinfo -selfI out.off
```

