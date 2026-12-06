# Agent instructions for HGCM.jl

## Project and workspace

HGCM.jl is a standalone Julia package and command-line tool for finding
electron flash centers in Andor camera frames. Its main task is to turn
frames into subpixel positions and per-frame counts.

Work in this checkout. Use `D:/work/vmi-analysis-gui` only as a read-only
reference for the historical PicassoSR and PyAbel workflows. Keep edits,
test outputs, caches, and dependency installs out of that checkout.
Do not add a runtime or test dependency on its source tree.

Keep experiment inputs read-only. Put generated spectra, histograms, event
files, and timing reports under the ignored `results/` directory. Keep a
new output path for each run so previous results remain available.
Keep user data and files from local runs out of Git.

## Start here

- Read [Project context](docs/PROJECT_CONTEXT.md) for the current baseline, data layout, and file map.
- Read [README](README.md) for the public Julia API, command-line options, and output schema.
- Read the [Andor benchmark](benchmark/ANDOR.md) and [spectrum tests](benchmark/ANDOR_PES.md) before changing detection or tuning.

## Development

Use the Julia project in this repository. `Project.toml` defines the
supported Julia and HDF5 versions. Run commands from the checkout root.

```shell
julia --project=. -e "using Pkg; Pkg.instantiate()"
julia --project=. -e "using Pkg; Pkg.test()"
julia --project=. bin/hgcm.jl --help
```

Use the synthetic tests in `test/runtests.jl` for routine work. Run the
full Andor dataset when the task needs that comparison. The Julia package
and tests run on their own. The Python comparison scripts describe
how to reproduce the historical reference results.

## Input and output rules

- Keep the Julia image index order `image[x, y]` and the zero-based output positions.
- Keep filename order, source rows, timestamps, and frames with no detections.
- Reuse the existing Julia API from the command line. Keep its settings and HDF5 schema compatible with saved results.
- Preserve output checks that stop the command from overwriting a file. Keep output writes safe if a run fails midway.

## Benchmark rules

Use the same source frames and preprocessing to compare centroid methods.
For spectrum changes, also reuse the same detector center, rotation, axis,
and peak-width measurement. Record the settings with the results.
Report detection counts, peak widths, and background or off-peak signal
separately. The existing tests use PicassoSR as a reference for those measurements. The acquisition lacks independent labels for individual electrons.

For speed comparisons, record the worker count and use a warm run.
Separate frame reads from background correction and centroiding.
Use the measured frame interval to judge throughput on saved data.
