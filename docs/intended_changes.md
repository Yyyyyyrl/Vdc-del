# Intended Behavior Changes

Every behavioral deviation from the frozen `10573c6` baseline must be registered here before the
package that introduces it. A package gate fails when the regression driver observes a deviation
that is not covered by this table.

| ID | Package | Intended change | Affected characterization cells | Comparison policy |
|---|---:|---|---|---|
| IC-001 | 3/8 | Apply supported nonzero NRRD origins once when converting the completed mesh to physical coordinates. | `nonuniform_origin_float` | Topology/invariants equal; translated bounds expected. |
| IC-002 | 8 | Validate NRRD dimension, sizes, supported storage, and metadata before loading sample data; reject non-finite scalar samples and invalid explicit spacing; warn when spacing is absent. | `invalid_dimension`, `nonfinite_scalar`, `missing_spacing`, `invalid_spacing`, `invalid_origin` | Invalid inputs exit 1 with structured context; absent spacing remains unit spacing and adds a warning. |
| IC-003 | 8 | Use atomic OFF/PLY replacement and leave no partial output after a write failure. | Writer failure cases | Exit remains 1; partial file must be absent. |
| IC-004 | 9 | Strictly reject numeric tokens with trailing garbage and option values that are missing or out of range. | `invalid_numeric`; CLI unit error catalogue | Exit becomes 1 with option-specific text. |
| IC-005 | 9 | Accept positional isovalue zero and negative numeric tokens, including quoted negative bounding-box coordinates; support `--` as the option terminator. | `saddle_zero_tie`, `negative_isovalue`, `double_dash_negative_isovalue`, `delaunay_negative_bbox` | Previously rejected negative cells become successful. |
| IC-006 | 9 | Add `-h`/`--help`, generate help and usage text from the option registry, correct the strict move-cap default in help, and warn on output extension/format disagreement. | `help`, `help_short`, `help_long`, `missing_arguments`, `unknown_option`, `output_extension_mismatch` | Golden text changes only. |
| IC-007 | 9 | Reject `-pair_decider -no_modcyc`, reversed output bounds, and invalid separation combinations. | `pair_decider_no_modify`, `delaunay_reversed_bbox`, `separation_conflict` | Exit becomes 1 with validation context. |
| IC-008 | 5 | Deterministically merge equal initial sites with compatible metadata, prefer real sites over dummy sites, and reject conflicting initial real sites. Refinement candidates that hit an existing real site retain the current no-op behavior; dummy hits upgrade to refined metadata. | Duplicate-site fixtures | Registered ordering/diagnostic changes; invariant equality required. |
| IC-009 | 8 | Promote missing facet assignments or isovertex mappings from partial output to fatal errors. | Incomplete-mapping fixtures | Exit becomes 1 and no mesh is written. |
| IC-010 | 8 | Report collapsed triangles as quality diagnostics while preserving mesh generation. | Degenerate-output fixtures | Mesh remains allowed; diagnostic count may increase. |
| IC-011 | 8 | Preserve positive axis-aligned NRRD space directions as physical spacing and reject rotated, sheared, permuted, or reflected directions that the diagonal `GridTransform` cannot represent. | `axis_aligned_directions`, `rotated_direction`, `reflected_direction` | Representable metadata keeps topology and applies the diagonal transform once; unsupported orientation exits 1. |

The extraction isovalue remains cast to `float` before scalar classification. A true-double
classification change is explicitly deferred and is not registered by this implementation.

Package 5 pin-down: the frozen implementation recovered metadata after CGAL insertion through a
`Point -> index` map whose later equal candidate replaced the earlier index. Equal initial sites
therefore used last-index metadata; a refinement insertion that found an existing vertex was a
no-op. IC-008 changes only initial-site canonicalization and dummy-to-refined metadata upgrades.

Package 6 compatibility decision: the frozen `-single_isov` behavior contains legitimate one- and
two-facet cycle components. Explicit topology therefore records `Closed`, `Open`, or `Branched`
closure state and validates complete, one-to-one assignments without rejecting those existing
components during construction. Strict closed-topology validation remains available for callers
that can prove the stronger precondition. This is intentionally not an intended behavior change;
the Package 6 snapshot gate requires byte-identical cycle order, membership, and mesh output.
Repair also reports final-state convergence and unresolved owners accurately, while the CLI keeps
the frozen success/output policy when a repair budget is exhausted. Promoting that condition to a
fatal `CycleRepairDidNotConverge` error requires a separately registered behavior change.
