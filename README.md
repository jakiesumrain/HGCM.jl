# HGCM.jl

Find electron flash centers in a detector frame using intensity moments,
gradient splitting, or measured flash profiles. The gradient method follows
the [hybrid gradient–center-of-mass method of DeWitt et al.](https://doi.org/10.1021/acs.jpca.2c06214)

## Quick start

Use Julia 1.12 or newer. From the repository root, install dependencies
and build the startup cache once, then start Julia.

```shell
julia --project=. -e "using Pkg; Pkg.instantiate(); Pkg.precompile()"
julia --project=.
```

If this checkout has a manifest from an earlier HGCM release, run
`julia --project=. -e "using Pkg; Pkg.resolve()"` before setup.

```julia
using HGCM

frame = zeros(UInt16, 7, 5)
frame[3:5, 3] .= (12, 20, 12)
settings = Settings(threshold=5, overlap_area=length(frame) + 1)
workspace = Workspace()
hits = Detection[]

centroid!(hits, workspace, frame, settings)
only(hits)  # center (4.0, 3.0), area 3 pixels
```

Pass one `frame[x, y]` matrix per call. Each call replaces `hits` with
one-based subpixel positions and their weights, methods, and connected-group
areas. Reuse the workspace and detection vector across frames.

The example uses intensity moments only. When groups can reach `overlap_area`,
the default `:profile` method requires a measured `FlashFit`. For parallel
live processing, `ParallelWorkspace()` uses `scheduling=:spatial` by default.

## Documentation

| Guide | What it covers |
| --- | --- |
| [Centroiding reference](docs/centroiding.md) | Input and output, background correction, overlap options, labeling, and recorded frames |
| [Parameter selection](docs/parameter-selection.md) | Threshold and overlap-area tuning with experimental spectra |
| [Flash-fit calibration](docs/flash-fit-calibration.md) | Measure a template and choose fit cutoffs |
| [Profile-fitting methods](docs/joint-flash-profile-fitting.md) | Fit equations, gradient seeds, and the one-versus-two test |
| [Experimental options](docs/experimental-centroiding.md) | Adaptive widths, central recovery, and their limitations |
| [Live processing](docs/live-processing.md) | Callbacks, pBASEX integration, spatial scheduling, and latency benchmarks |
| [Interactive undergraduate guide](docs/undergraduate-guide.html) | Explore centroiding, follow a [joint fit](docs/undergraduate-guide.html#joint) and compare [Xe scores](docs/undergraduate-guide.html#xeLab) offline |
| [Xe model experiment](docs/model-experiment.html) | Download the HTML file to compare five methods, explore artificial rings and repeat the Julia checks offline |
