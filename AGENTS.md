# Agent instructions for HGCM.jl

## Project and workspace

HGCM.jl finds electron flash centers in a single frame or a sequence of frames.
Keep the package focused on centroiding and the helpers for reading frames,
preparing them for centroiding, and writing detections.

Keep experiment inputs read-only. Store local datasets, analysis scripts,
and generated outputs under the ignored `results/` directory or outside this
checkout. Use a new output path for each run.

## Development

Read the [README](README.md) for the Julia API, CLI, and HDF5 output schema.
The centroiding code is in `src/HGCM.jl` and `src/labeling.jl`. The Andor file
adapter is in `src/andor.jl`, and the CLI is in `bin/hgcm.jl`.

Run commands from the checkout root. `Project.toml` defines the supported Julia
and HDF5 versions.

```shell
julia --project=. -e "using Pkg; Pkg.instantiate()"
julia --project=. -e "using Pkg; Pkg.test()"
julia --project=. bin/hgcm.jl --help
```

Use the synthetic tests in `test/runtests.jl` for routine verification.

## Input and output rules

- Keep the Julia image index order `image[x, y]` and zero-based output positions.
- Keep filename order, source rows, timestamps, and frames with no detections.
- Reuse the existing Julia API from the command line. Keep its settings and HDF5 schema compatible with saved results.
- Keep the output checks that prevent overwrites and the safe write behavior if a run fails.
