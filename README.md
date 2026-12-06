# HGCM.jl

HGCM finds electron flashes in camera frames and returns subpixel positions. It
implements the hybrid gradient–center-of-mass method described by DeWitt et al.
[Paper and method](https://doi.org/10.1021/acs.jpca.2c06214)

## Run on Andor HDF5

Install Julia 1.10 or newer. Run these commands from this repository.
This example uses the tuned configuration for the tested 1024 × 1024 Andor frames.

```shell
julia --project=. -e "using Pkg; Pkg.instantiate()"
julia --project=. bin/hgcm.jl INPUT OUTPUT.h5 --threshold 28 --min-area 2 --overlap-area 1048577
```

The command accepts one HDF5 file or a folder of `.h5` files. It reads
`raw/data` in the Andor layout `(frames, y, x)` as seen from Python and uses
timestamp columns 4 and 5 of `raw/meta`, numbered from 1. Files are processed in
filename order. Keep the output outside the input folder for easier repeat runs.
The command creates a new file and refuses to overwrite an existing file.
`--help` lists all options.

By default, HGCM estimates the background for each UInt16 frame. It takes the
median after five passes or convergence, clipping at three standard deviations
around the median on each pass. Use `--background none` if the frames already
have zero background.

- `--threshold` sets how far above background a pixel must be, in camera
  intensity units (ADU).
- `--min-area` rejects small connected groups. A group can connect through a
  side or corner.
- `--overlap-area` sets the smallest group for which HGCM searches for
  multiple peaks. Smaller groups use an intensity-weighted center. For larger
  groups, HGCM finds peaks along both axes and interpolates the zero of the
  gradient to estimate each center. If there is no usable peak, it uses the
  intensity-weighted center.
- `--merge-radius` combines nearby gradient candidates **within the same
  group** using their peak intensities. The default is 1.5 pixels.

The example turns off gradient splitting. Its overlap area exceeds the total
number of pixels in a 1024 × 1024 frame, so each retained group gets one center.
For a different detector or gain, estimate the background noise and measure
the areas of isolated flashes before choosing a configuration.

## Use from Julia

```julia
using HGCM

settings = Settings(threshold=28, min_area=2, overlap_area=length(frame) + 1)
workspace = Workspace()
hits = Detection[]
background = clipped_background!(workspace, frame)
centroid!(hits, workspace, frame, settings; background)
```

Pass a Julia matrix indexed as `frame[x, y]`. For example, reading one frame
from an Andor HDF5 stack with HDF5.jl already gives this order. Reuse the
workspace and result vector for each frame on a single worker. Each call
replaces `hits` with the detections in that frame.

## Output HDF5

| Dataset | Contents |
| --- | --- |
| `files` | Input file names |
| `frames/file_index`, `frames/source_row` | Zero-based index into `files` and zero-based row in the source file |
| `frames/timestamp_ns`, `frames/count` | Nanosecond timestamp and detection count, including frames with zero detections |
| `frames/background` | Background subtracted in ADU |
| `events/frame`, `events/x`, `events/y` | Zero-based output frame index and zero-based subpixel coordinates |
| `events/method` | 0 for intensity-weighted center, 1 for gradient |
| `frames/background_s`, `frames/detect_s` | Per-frame processing time in seconds |
| `batches/first_frame`, `batches/count`, `batches/read_s` | HDF5 read start, number of frames, and time in seconds |

Run the Julia tests with `julia --project=. -e "using Pkg; Pkg.test()"`.
Julia and HDF5.jl are sufficient to run HGCM. The comparison scripts use the
VMI Analysis Python environment for PicassoSR and PyAbel.
See the original speed and count tests. [Andor benchmark](benchmark/ANDOR.md)
See how the photoelectron spectra changed across 17 configurations.
[Andor spectrum and tuning tests](benchmark/ANDOR_PES.md)

## Develop in this repository

Read the project instructions and context before starting a change.
[Agent instructions](AGENTS.md) · [Project context](docs/PROJECT_CONTEXT.md)
