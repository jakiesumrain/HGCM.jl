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
settings = Settings(threshold=5, overlap_area=length(frame) + 1)
workspace = Workspace()
hits = Detection[]
centroid!(hits, workspace, frame, settings)
only(hits).area  # 3
```

Pass one 2D frame matrix indexed as `frame[x, y]`. Each call replaces the
contents of `hits` with that frame’s detections and returns the same vector.
When you finish reading the detections, reuse `workspace` and `hits` for the
next frame.

Each detection has one-based subpixel `x` and `y` positions. Its `method` is
`:moment`, `:gradient`, or `:profile`. The center of `frame[1, 1]` is
`(1.0, 1.0)`. `weight` is the peak signal, the sum of merged peak signals,
or the fitted peak amplitude. `area` counts above-threshold pixels in the
connected group. When a group yields several detections, each detection
carries the full group area.

Use `clipped_background!(workspace, frame)` to estimate a scalar background for
a `UInt16` frame and pass it as `background` to either centroiding function.
With multiple Julia threads, `Workspace(labeling=:tiled)` and `ParallelWorkspace`
can count pixels in parallel on large strided frames. HGCM sums the private
histograms before clipping, so the estimate is identical to the serial result.

For a fixed dark image, pass the same one-based `dark[x, y]` matrix on each call
to `centroid!`, `foreach_detection!` or `foreach_detection_parallel!`.

```julia
centroid!(hits, workspace, frame, settings; background=dark)
```

Use finite values in the same units and pixel order as the raw frame.
HGCM subtracts each dark pixel in Float64 as it reads the frame, preserving
negative residuals without allocating a corrected frame. Thresholds, weights,
gradients and profile fits use corrected values. The saturation limit applies
to the original camera values. Keep both matrices unchanged during the call.

### Recover flashes near the detector center

Use `CentralRecovery` to enable a second centroiding pass with a smooth local
background. Set the one-based detector center and a replacement radius in pixels.

```julia
recovery = CentralRecovery(; center=(477, 474), radius=26)
background = clipped_background!(workspace, frame)
centroid!(hits, workspace, frame, settings; background, central_recovery=recovery)
```

HGCM estimates the smooth slope from annular medians near the center. The
background correction tapers from 23 to 38 pixels around the estimated slope
center. A fixed circle around the supplied detector center determines which
detections are replaced. HGCM retains the original detection records at or
beyond that radius in their original order and appends corrected detections
strictly inside the circle. Near the boundary, HGCM matches detections within
one pixel between the two passes, starting with the closest pairs. A matched
flash whose fitted position crosses the radius keeps its original record.
This mode uses up to two passes per frame.

## Consume detections as they are finalized

Use `foreach_detection!` to pass each detection directly to a consumer
without collecting a frame-wide vector.

```julia
spot_count = Ref(0)
foreach_detection!(workspace, frame, settings) do hit
    spot_count[] += 1
end
spot_count[]  # 1
```

The callback runs synchronously and serially, in the same order as
`centroid!`, including with `labeling=:tiled`. A frame with no detections
makes no callback calls. `foreach_detection!` returns `nothing`.

See [live frame processing](docs/live-processing.md) for workspace reuse and
a direct callback into a pBASEX spectrum accumulator. To finalize independent
groups in parallel, use `foreach_detection_parallel!` with a
`ParallelWorkspace` and one callback per worker.

## Centroiding options

| `Settings` keyword | Meaning |
| --- | --- |
| `threshold` (required) | A pixel joins a spot when its intensity is strictly above background plus this value. |
| `min_area` (default 3 pixels) | Minimum number of above-threshold pixels in a spot. Pixels connect along an edge or a corner. |
| `overlap_area` (required) | Minimum spot area for overlap handling. Smaller retained spots yield one intensity-weighted center. Must be at least the minimum area. |
| `overlap_method` (default `:profile`) | Chooses how HGCM handles overlap groups. Select `:gradient` for gradient splitting, `:joint_profile` for a shared fit seeded by the full gradient scan, or `:adaptive_profile` for experimental width fitting. |
| `merge_radius` (default 1.5 pixels) | Merge gradient candidates within a spot in `:gradient` and `:joint_profile`. A radius of zero disables merging. |
| `flash_fit` | Supply a prepared `FlashFit` for `:profile` or `:joint_profile`, or an `AdaptiveFlashFit` for `:adaptive_profile`, whenever `overlap_area` is at most the number of pixels in the frame. |

Set `overlap_area=length(frame) + 1` for intensity-weighted centroids only.
To reproduce an earlier gradient run, add `overlap_method=:gradient` to its
settings. In gradient mode, HGCM uses a spatial grid to find nearby candidates
when needed. A group with no usable gradient peak yields one intensity-weighted
center.

See the [parameter selection guide](docs/parameter-selection.md) for a worked
example with experimental spectra.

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

## Fit overlapping flash profiles

Supply a `FlashFit` for the default profile fitter. Build an odd-sized
`profile[x, y]` matrix from aligned, background-corrected
isolated flashes. Center the profile on its middle pixel and include the
flash tails. Use the same detector settings as in the frames to be processed.

### Process recorded frames

Pass an iterable of recorded `UInt16` matrices indexed as `frame[x, y]` and
the calibrated `profile`. For a recording already loaded as an array indexed
by `[x, y, shot]`, use `eachslice(recording; dims=3)` as the frame iterable.
This example uses HGCM directly and returns one detection vector per shot.

```julia
using HGCM

function centroid_recording(frames, profile;
                            gradient_warm_start=false, early_seed_cutoff=true)
    flash_fit = FlashFit(profile; min_amplitude=50.0, min_separation=2.0,
                         gradient_warm_start, early_seed_cutoff)
    settings = Settings(; threshold=28, min_area=2, overlap_area=200, flash_fit)
    workspace = Workspace()
    hits = Detection[]
    detections_by_frame = Vector{Detection}[]

    for frame in frames
        background = clipped_background!(workspace, frame)
        centroid!(hits, workspace, frame, settings; background)
        push!(detections_by_frame, copy(hits))
    end
    return detections_by_frame
end

detections = centroid_recording(frames, profile;
                               gradient_warm_start=true, early_seed_cutoff=true)
```

The example reuses the fitted profile, workspace, and detection buffer across
frames. Each call to `centroid!` replaces the contents of `hits`, so the loop
copies the detections it keeps. To write detections as you go, consume `hits`
inside the loop before the next call. Use threshold and fit settings from your
detector calibration.

### Configure the residual-peak search

These options apply to the `:profile` initial fit.

- `gradient_warm_start=true` tests an additional starting position for each
  eligible unmasked seed. HGCM estimates the position from
  the gradient of the current residual and rounds it to the subpixel grid.
  The profile fitter starts there if the proposal improves the fit and meets
  the minimum-separation rule. The default is `false`.
- `early_seed_cutoff=true` applies `min_amplitude` at the initial integer
  position of each unmasked seed and again after refinement. This is the
  default. Set `early_seed_cutoff=false` to apply the amplitude cutoff only
  after refinement. Seeds from saturated regions always use the final cutoff.

`min_amplitude` is the minimum fitted peak signal in the frame's intensity
units. Calibrate it with known overlaps and backgrounds using the seed options
you plan to run.

For each eligible group, HGCM fits shifted
copies of the profile to residual peaks and refits their positions and
amplitudes together through repeated updates. It estimates a local constant
background in each fit window. `subpixels=4` gives the default quarter-pixel
grid. Use `subpixels=8` for eighth-pixel steps. Check the fit on known overlaps
when you change the grid.

Groups smaller than `overlap_area` use intensity moments. A fitted group
can yield zero or more detections. Use `FlashFit(...; saturation=level)`
to mask pixels at or above a known saturation value in the supplied frame.
The fit can use the visible wings of a clipped flash. Near a detector edge,
the fit uses only pixels inside the image. Match the profile and fit options
to the detector before using fitted counts in a quantitative spectrum.

See [estimate a calibration from measured frames](docs/flash-fit-calibration.md)
to build the profile and choose the fit cutoffs. See [joint flash-profile
fitting](docs/joint-flash-profile-fitting.md) for the fit equations and search
procedure.

### Choose the initial fit and optional pair test

The `overlap_method` keyword in `Settings` chooses how to find and fit the
initial candidates in each eligible group. The `split_min_rms_gain` keyword
in `FlashFit` independently controls whether to test a fitted spot for a
hidden second flash.

| Initial fit | Split cutoff | What runs |
| --- | --- | --- |
| `:profile` | `Inf` | Fit and subtract residual peaks in successive passes. This is the default. |
| `:profile` | Finite, such as `4.0` | Fit residual peaks, then test one profile against two at each fitted spot. |
| `:joint_profile` | `Inf` | Seed from the full gradient scan and fit the candidates on the same pixels with a shared background. |
| `:joint_profile` | Finite, such as `4.0` | Fit from gradient seeds, test for hidden pairs, then refit the group amplitudes if a split is accepted. |

The following example adds the pair test to the default residual-peak fitter.

```julia
flash_fit = FlashFit(profile; min_amplitude=60.0, min_separation=2.0,
                     early_seed_cutoff=true, split_min_rms_gain=4.0)
settings = Settings(; threshold=28, min_area=2, overlap_area=200,
                     overlap_method=:profile, flash_fit)
```

Use a finite cutoff in the frame's intensity units to enable the pair test.
The cutoff applies to the square root of the decrease in squared error per
visible pixel. Both fitted flashes must also pass `min_amplitude` and meet
`min_separation`. Calibrate all three cutoffs on known overlaps before using
the results for quantitative spectra.
[Fitting procedure and split score](docs/joint-flash-profile-fitting.md#test-one-flash-versus-two).

### Experimental adaptive-width fit

```julia
flash_fit = AdaptiveFlashFit(profile; min_amplitude=60.0, min_separation=2.0,
                             scales=0.85:0.05:1.25, bright_amplitude=200.0,
                             radius=6, split_gain=4.0, gradient_warm_start=true)
settings = Settings(; threshold=28, min_area=2, overlap_area=40,
                     overlap_method=:adaptive_profile, flash_fit)
```

The adaptive fitter chooses a width from scaled versions of the measured
profile before subtracting a fitted flash. Near a bright flash it compares
one adjustable-width profile with two jointly fitted profiles. Set
`split_gain=Inf` to use adaptive widths with the pair test disabled.
As with the other profile modes, fitted hits have `method=:profile`.

Use this mode to evaluate template mismatch. The example cutoffs are
experimental values in ADU for a particular detector. Subtracting a wide
profile can also absorb a real nearby flash. Validate the width range and
pair threshold with measured singles, known overlaps, and crowded
injection tests before interpreting quantitative yields.

## Develop

Run the synthetic tests with `julia --project=. -e "using Pkg; Pkg.test()"`.
See the [agent instructions](AGENTS.md) for repository conventions.
