# Move-Cap configurations: strict vs. relax

This document records what we currently know (from the existing sweep logs + targeted re-tests) about the two move-cap variants:

- `-move_cap_relax` (**default**, and `-move_cap` alias): compute the move-cap bound using *any* opposite face `t'` (as long as the acute-dihedral test passes).
- `-move_cap_strict`: compute the move-cap bound using only opposite faces `t'` which **cross the isovalue** (i.e., `Delta.flag_positive != Delta.neighbor(t'_fi).flag_positive`).
- `-no_move_cap`: disables move-cap completely (restores the pre-cap multi-cycle projection radius).

The common configuration used in all tests below is:

`./vdc-del -sep_split 2 -sep_dist 2 -use_sep_dir <move-cap-flag> <isovalue> <dataset.nhdr>`

## Test sources used

### Full sweeps (relax)

Directory: `latest_results_sepdir-movecap/` (config: `-use_sep_dir -move_cap` = relax)

- Aneurysm, Fuel, Marschnerlobb, Neghip: **0** self-intersections for all 1901 isovalues (see `latest_results_sepdir-movecap/summary/*.txt`).
- Lobster, Silicium: have non-zero self-intersections at specific isovalues (see below).

### Targeted re-tests (strict)

Directory: `dir_test/artifacts/movecap_strict_eval_2026-02-05/` (config: `-use_sep_dir -move_cap_strict`)

We re-tested **only**:
- all lobster isovalues that were non-zero in the relax sweep,
- all silicium isovalues that were non-zero in the relax sweep,
- the 21 “known aneurysm cases” from `dir_test/artifacts/aneurysm_movecap_eval_2026-02-04/movecap_summary.csv` (these include `-dihedral_angle_threshold {5|10}`).

Results CSV: `dir_test/artifacts/movecap_strict_eval_2026-02-05/strict_summary.csv`

## Where each configuration causes issues (from tests so far)

### `-move_cap_relax` (default)

From `latest_results_sepdir-movecap/csv/*.csv`:

**lobster**

Isovalues with global self-intersections (isosurface triangle-pair count from `ijkmeshinfo -selfI`):

- `10` → 28
- `11.0` → 16
- `12.6` → 16
- `12.8` → 16
- `12.9` → 20
- `13.0` → 3
- `13.4` → 20
- `13.5` → 42
- `14.0` → 39
- `14.1` → 45
- `14.4` → 16
- `14.9` → 6
- `15.0` → 3
- `15.6` → 20
- `15.7` → 36
- `16.0` → 20
- `16.8` → 16
- `17.1` → 16
- `17.4` → 20
- `17.5` → 20
- `17.9` → 36

**silicium**

- `116.6` → 108
- `116.7` → 90
- `117.8` → 80
- `118.2` → 108
- `118.3` → 45
- `119.1` → 140
- `119.6` → 70
- `119.7` → 50

All other datasets in this sweep are 0/1901 (see `latest_results_sepdir-movecap/summary/*.txt`).

### `-move_cap_strict`

From `dir_test/artifacts/movecap_strict_eval_2026-02-05/strict_summary.csv`:

**lobster** (re-tested on the 21 relax-failing isovalues)

Non-zero:

- `10.0` → 14
- `11.0` → 8
- `12.9` → 2
- `13.0` → 14
- `14.0` → 14
- `14.1` → 2
- `14.4` → 3
- `14.9` → 2
- `15.0` → 20
- `16.0` → 16

Zero (strict fixed these, within the tested set):

- `12.6`, `12.8`, `13.4`, `13.5`, `15.6`, `15.7`, `16.8`, `17.1`, `17.4`, `17.5`, `17.9`

**silicium** (re-tested on the 8 relax-failing isovalues)

- All 8 are **0** under strict.

**aneurysm** (re-tested on the 21 “known cases”; dihedral threshold noted)

Non-zero (all at `-dihedral_angle_threshold 5`):

- `111.0` → 2
- `111.1` → 2
- `111.2` → 2
- `111.3` → 2
- `111.4` → 2
- `111.5` → 2
- `111.6` → 2
- `111.7` → 2
- `111.8` → 2
- `111.9` → 2
- `112.0` → 2

All other tested aneurysm cases were 0 under strict (including `12.8`, `25.5–25.7`, `187.4–187.6`, and the three `threshold=10` cases).

## Why the failures differ

### Relax failure mode: “cap collapse” from non-isosurface `t'` constraints

In relax mode we accept constraints from opposite faces `t'` even when `t'` **does not** cross the isovalue.

In some datasets/isos (notably lobster + silicium), the minimizing constraint has an *extremely* small `dist(v, plane(t'))`, producing:

- `maxdist ~ 1e-9`
- `cap_r = 0.5*maxdist ~ 1e-9`

That effectively projects the multi-cycle isovertices *back onto the Delaunay site* and destroys cycle separation. The resulting mesh then contains many between-cycle triangle intersections reported by `ijkmeshinfo` at one or a few repeated points (the “many pairs at a single vertex” pattern).

Concrete examples (current code, traced with `VDC_TRACE_SELFI_VERTICES` + `-debug`):

- Lobster `iso=14.1`, multi-cycle delv `687760`:
  - relax: `cap_r≈3e-9` (`dir_test/artifacts/movecap_strict_eval_2026-02-05/traces/lobster_relax_14.1_v687760.stderr`)
  - strict: `maxdist=inf` (no strict constraints) (`dir_test/artifacts/movecap_strict_eval_2026-02-05/traces/lobster_strict_14.1_v687760.stderr`)

- Silicium `iso=119.1`, multi-cycle delv `8905`:
  - relax: `cap_r≈1e-9..2e-9` (`dir_test/artifacts/movecap_strict_eval_2026-02-05/traces/silicium_relax_119.1_v8905.stderr`)
  - strict: `maxdist=inf` (`dir_test/artifacts/movecap_strict_eval_2026-02-05/traces/silicium_strict_119.1_v8905.stderr`)

### Strict failure mode: missing constraints (maxdist = inf) on aneurysm 111–112 @ dih=5

Strict mode discards any constraint where `t'` does not cross the isovalue. On the aneurysm 111–112 block, that often means:

- no valid `t'` constraints are found,
- `maxdist = inf`,
- `cap_r = r1` (no effective cap),

and the known foldover/self-intersection cases reappear.

Concrete example (current code, traced):

- Aneurysm `iso=111.0`, delv `60755`:
  - strict: `maxdist=inf`, `cap_r=r1` (`dir_test/artifacts/movecap_strict_eval_2026-02-05/traces/aneurysm_strict_111.stderr`)
  - relax: `maxdist=0.15155/0.111122` → `cap_r=0.0758/0.0556` (`dir_test/artifacts/movecap_strict_eval_2026-02-05/traces/aneurysm_relax_111.stderr`)

### Why strict still has some lobster self-intersections (even when it avoids collapse)

On lobster, strict removes the extreme near-zero caps (so it avoids the collapse-driven explosions), but it can still:

- leave many multi-cycle isovertices essentially unconstrained (`maxdist=inf`), allowing full-radius movement, and/or
- apply moderate caps on some cycles that reduce separation in ways that create a smaller number of “ordinary” triangle-triangle intersections.

Evidence that the strict lobster failures are *not* the collapse pattern:

- `iso=14.1` strict has only 2 pairs at a single point, and that point is **not** an existing mesh vertex (see the selfI log `dir_test/artifacts/movecap_strict_eval_2026-02-05/traces/lobster_14.1_strict_selfi.txt`).
- `iso=15.0` strict has 20 pairs distributed across 10 distinct points (each point reported twice due to adjacent triangles) (`dir_test/artifacts/movecap_strict_eval_2026-02-05/traces/lobster_15.0_strict_selfi.txt`).

## Notes / next step

The strict-vs-relax results strongly suggest we need a *balanced* gate:

- relaxed enough to cap the aneurysm 111–112 foldover cases,
- but guarded against “sliver” constraints that drive `cap_r` to ~0 (cycle collapse).

We have not implemented such a hybrid gate here; this file only records the observed behavior of the two pure variants.

