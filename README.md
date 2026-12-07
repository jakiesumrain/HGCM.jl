# HGCM.jl

HGCM finds electron flash centers in detector frames and returns one-based subpixel
positions. It implements the hybrid gradient–center-of-mass method described by
DeWitt et al. [Paper and method](https://doi.org/10.1021/acs.jpca.2c06214)

## Start

Use Julia 1.10 or newer. From the repository root, start Julia with this project.

```shell
julia --project=.
```

## Centroid a frame in Julia

```julia
using HGCM

frame = zeros(UInt16, 7, 5)
frame[3:5, 3] .= (12, 20, 12)
settings = Settings(threshold=5, overlap_area=9)
workspace = Workspace()
hits = Detection[]
centroid!(hits, workspace, frame, settings)
only(hits).area  # 3
```

Pass a one-based matrix indexed as `frame[x, y]`. Each detection has one-based
subpixel `x` and `y` positions, a peak `weight`, and a `method` of `:moment` or
`:gradient`. The center of `frame[1, 1]` is `(1.0, 1.0)`. The `area` field
counts the above-threshold pixels in the connected spot. If gradient splitting
returns several centers from the same group, each center carries the full
group area.
Use `clipped_background!(workspace, frame)` to estimate a scalar background for
a `UInt16` frame and pass it as `background` to `centroid!`. For a per-pixel dark
map, subtract it in floating point before centroiding with `background=0`.

## Centroid a sequence of frames

For a collection of matrices, reuse the workspace and detection vector. A stack
indexed as `stack[x, y, frame]` can supply frames with `eachslice(stack; dims=3)`.
`centroid!` replaces the contents of `hits` on each call. Copy the vector if
you need to keep the detections for that frame.

```julia
hits_by_frame = map(frames) do frame
    copy(centroid!(hits, workspace, frame, settings))
end
```

## Centroiding options

| `Settings` keyword | Meaning |
| --- | --- |
| `threshold` (required) | A pixel joins a spot when its intensity is strictly above background plus this value. |
| `min_area` (default 3 pixels) | Minimum number of above-threshold pixels in a spot. Pixels connect along an edge or a corner. |
| `overlap_area` (required) | Minimum spot area for a gradient peak search. Smaller spots and spots with no usable gradient peak yield one intensity-weighted center. Must be at least the minimum area. |
| `merge_radius` (default 1.5 pixels) | Merge gradient candidates within a spot when their distance is below this radius. A radius of zero disables merging. |

Set the overlap area above the number of pixels in a frame to disable gradient
splitting. With `centroid!`, this can be `length(frame) + 1`.

Choose the labeling backend with `Workspace(labeling=...)`.

| Backend | How it finds connected groups |
| --- | --- |
| `:runs` (default) | Scans rows and joins adjacent runs of above-threshold pixels. |
| `:tiled` | Labels horizontal strips on Julia threads and joins groups across strip boundaries. |
| `:stock` | Uses the original pixel-by-pixel flood fill. |

In tiled mode, `Workspace(labeling=:tiled, tiles=N)` limits the strips per
frame. The limit defaults to the Julia compute thread count. Start Julia with
`--threads=N` to supply multiple compute threads. The tiled backend uses a
serial scan for non-strided matrices.

## Develop

Run the synthetic tests with `julia --project=. -e "using Pkg; Pkg.test()"`.
See the [agent instructions](AGENTS.md) for repository conventions.
