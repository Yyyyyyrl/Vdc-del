# HGen experiment adapter

This opt-in tool generates scalar grids directly from the external HGen template library, supplies
HGen normals to VDC-del through `HermiteNormalSource`, and writes paired centroid/Hermite meshes.
It is excluded from default builds and installation.

Configure an existing HGen checkout without copying it into this repository:

```sh
cmake --preset dev \
  -DTEEM_ROOT=/path/to/teem \
  -DVDC_BUILD_HGEN_EXPERIMENTS=ON \
  -DHGEN_ROOT=/path/to/hermite
cmake --build --preset dev --target vdc-hgen-experiment --parallel
```

Run one of the fixed experimental fields:

```sh
./build-dev/tools/hgen_experiment/vdc-hgen-experiment \
  --field cube --size 17 --output-dir artifacts/hgen-cube
```

Supported fields are `sphere`, `cube`, `two-cubes`, `three-cubes-dir111`, and
`three-cubes-dir124`. At size 60 the oriented presets reproduce the supplied centers and facet
directions. Larger sizes scale the centers proportionally; scale the isovalue by the same factor to
refine the same normalized geometry, for example `60/4`, `90/6`, and `120/8`. Each run writes
centroid/Hermite OFF and ParaView-readable PLY meshes,
paired statistics, `field_metrics.json`, and `config.json`. Field metrics include exact HGen scalar
residuals and whether the isovalue crosses the grid boundary.

Pass `--sep-dist D --sep-split K` together to run both placement modes through the legacy cube
separation configuration used by the paper experiments.

## Licensing boundary

The referenced HGen headers declare GNU LGPL version 3.0 or later. This repository does not vendor,
modify, or install HGen, and the adapter target is disabled by default. Enabling the target compiles
the external templates into the experimental binary. Anyone distributing that binary must review
and satisfy the applicable LGPL requirements and provide the corresponding HGen source or other
required materials. VDC-del's normal default binaries remain under the repository MIT license and
do not include HGen code.
