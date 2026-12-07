# HGCM.jl

HGCM finds electron flash centers in detector frames and returns zero-based subpixel
positions. It implements the hybrid gradient–center-of-mass method described by
DeWitt et al. [Paper and method](https://doi.org/10.1021/acs.jpca.2c06214)

## Install

Install Julia 1.10 or newer. From the repository root, run

```shell
julia --project=. -e "using Pkg; Pkg.instantiate()"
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
```

Pass a one-based matrix indexed as `frame[x, y]`. Each detection has zero-based
`x` and `y` positions, a peak `weight`, and a `method` of `:moment` or `:gradient`.
Use `clipped_background!(workspace, frame)` to estimate a scalar background for
a `UInt16` frame and pass it as `background` to `centroid!`. For a per-pixel dark
map, subtract it in floating point before centroiding with `background=0`.

## Centroid a sequence of frames

For a collection of matrices, reuse the workspace and detection vector.
`centroid!` replaces the contents of `hits` on each call. Copy the vector if
you need to keep the detections for that frame.

```julia
hits_by_frame = map(frames) do frame
    copy(centroid!(hits, workspace, frame, settings))
end
```

For Andor HDF5, pass one file or a directory of `.h5` files to the CLI. The
directory is processed in filename order. Use a new output filename in an
existing directory.

```shell
julia --project=. bin/hgcm.jl INPUT OUTPUT.h5 --threshold ADU --overlap-area PX [options]
julia --project=. bin/hgcm.jl --help
```

The CLI reads a `UInt16` stack at `raw/data`. The dimensions are `(x, y, frames)`
in Julia and `(frames, y, x)` in Python. It reads seconds and nanoseconds from
columns 4 and 5 of `raw/meta`, numbered from 1 in the frame metadata.
Call `run_andor(input, output, settings; ...)` for the same file workflow in Julia.

## Centroiding options

| CLI flag | Julia setting | Meaning |
| --- | --- | --- |
| `--threshold ADU` | `threshold` (required) | A pixel joins a spot when its signal is strictly above background plus this value. |
| `--min-area PX` | `min_area` (default 3) | Minimum number of above-threshold pixels in a spot. Pixels connect along an edge or a corner. |
| `--overlap-area PX` | `overlap_area` (required) | Minimum spot area for a gradient peak search. Smaller spots and spots with no usable gradient peak yield one intensity-weighted center. Must be at least the minimum area. |
| `--merge-radius PX` | `merge_radius` (default 1.5) | Merge gradient candidates within a spot when their distance is below this radius. A radius of zero disables merging. |

Set the overlap area above the number of pixels in a frame to disable gradient
splitting. With `centroid!`, this can be `length(frame) + 1`.

Choose the labeling backend with `Workspace(labeling=...)`, the `labeling`
keyword to `run_andor`, or the CLI flag `--labeling`.

| Backend | How it finds connected groups |
| --- | --- |
| `runs` (default) | Scans rows and joins adjacent runs of above-threshold pixels. |
| `tiled` | Labels horizontal strips on Julia threads and joins groups across strip boundaries. |
| `stock` | Uses the original pixel-by-pixel flood fill. |

Set `tiles` (CLI `--tiles`) to limit the number of strips per frame. It defaults
to the Julia compute thread count. Start Julia with `--threads=N` for parallel
strip labeling. The tiled backend uses a serial scan for non-strided matrices.

The Andor CLI supports `--background sigma-clip` (default) and `--background none`
for an estimated scalar background or zero. Use `--batch-size N` to set the maximum
number of frames per read (default 32) and `--warmup` for a separate warm-up pass.

## Andor HDF5 output

| Dataset | Contents |
| --- | --- |
| `files` | Input file names |
| `frames/file_index`, `frames/source_row` | Zero-based index into `files` and zero-based row in the source file |
| `frames/timestamp_ns`, `frames/count` | Timestamp in nanoseconds and detection count, including frames with zero detections |
| `frames/background` | Scalar background in ADU |
| `events/frame`, `events/x`, `events/y` | Zero-based output frame index and subpixel detector coordinates |
| `events/method` | 0 for an intensity-weighted center, 1 for a gradient center |
| `frames/background_s`, `frames/detect_s` | Per-frame processing time in seconds |
| `batches/first_frame`, `batches/count`, `batches/read_s` | Start frame, frame count, and read time in seconds for each batch |

The root attributes `labeling` and `tiles` record the backend and configured strip
limit. Older files may omit these attributes.

## Develop

Run the synthetic tests with `julia --project=. -e "using Pkg; Pkg.test()"`.
See the [agent instructions](AGENTS.md) for repository conventions.
