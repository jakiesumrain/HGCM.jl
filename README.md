# HGCM.jl

HGCM finds electron flash centers in detector frames and returns one-based subpixel
positions. It implements the hybrid gradient–center-of-mass method described by
DeWitt et al. [Paper and method](https://doi.org/10.1021/acs.jpca.2c06214)

**Experimental options from [PR #16](https://github.com/jakiesumrain/HGCM.jl/pull/16).**
Both options are off by default. Keep the fixed `:profile` fit as a reference
and test each option separately on the same frames.

| Option | When to try it | Main risk |
| --- | --- | --- |
| [Adaptive widths](#experimental-adaptive-width-fit) | Isolated flashes vary in width and the fixed fit splits broad ones. | A wide fit can absorb a neighbor. The adaptive pair test can miss a third flash. |
| [Central recovery](#recover-flashes-near-the-detector-center) | A smooth central background may hide flashes. | Subtraction can erase real low-energy events or shift them outward. |

See [how to validate these options](docs/parameter-selection.md#evaluate-the-experimental-options)
and [which modes support live processing](docs/live-processing.md#experimental-options-during-acquisition).

## Interactive undergraduate guide

Download the [HTML guide](docs/undergraduate-guide.html) and open it in a
browser. If you have a local checkout, open `docs/undergraduate-guide.html`
directly. The figures work offline without Julia.

Start by moving two simulated flashes closer together. Compare the centers
that five HGCM configurations return. Then explore the measured Xe 4d
spectrum and see how the overlap threshold affects the result.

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

**Experimental.** Use `CentralRecovery` to test how sensitive a central peak
or hole is to smooth background subtraction. Start with `central_recovery=nothing`
(the default). Repeat with the same fitter and a one-based detector center.
The replacement radius is in pixels. A change in counts alone cannot establish
which detections are real.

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
This mode uses up to two passes per frame. It works with fixed and adaptive
profiles. Use `centroid!` to collect the merged detections before sending
them to a spectrum accumulator. The streaming callbacks do not perform recovery.

**Scope of the guarantee.** With the same frame, background and fitter
settings, switching recovery on preserves every original centroid at
or beyond the radius, including its position, weight, area, method and
relative order. Switching from fixed to adaptive fitting can change
detections anywhere in the frame. Recovery preserves any false detections
the first pass made outside the circle.

The radius controls which detections can change. It does not resize the
background model. A wider radius still uses the same 23–38 pixel taper.
If the frame has no reference annulus at 28 pixels or more, or the estimated
excess is zero, HGCM returns the first pass.

#### Check for missing or displaced flashes

**Experimental limitation.** A compact flash close to the detector center
can dominate the annular medians. The background estimate then follows
the flash and subtracts its signal. This can create a central deficit
and shift detections outward.

In a 109 × 109 UInt16 test frame with a 60 ADU background, we injected
one measured flash with a 200 ADU peak above background. We used the
settings below, a center of (55, 55) and offsets along positive x.
With recovery off, both fits detected the flash at offsets of 0, 1 and
2 pixels. With recovery on, neither fit detected it at those offsets.
At 3 pixels, recovery moved the centroid to a radius of 4.71 pixels.
For the centered flash, subtraction left a maximum of 5.6 ADU, below
the 28 ADU detection threshold. At 3 pixels the inner side lost more
signal than the outer side, shifting the centroid outward.

We also tested a smooth Gaussian background alone (150 ADU above the
baseline, σ = 12 pixels). We zero-padded the 11 × 11 measured template
to 17 × 17 for these tests. With recovery off, the fixed fit returned
zero detections and the adaptive fit returned one. With recovery on,
both returned zero.

Check the background alone and inject isolated flashes at several radii
on both flat and sloping backgrounds. Compare counts and fitted radii
before using recovery to interpret a central hole or a ring.

#### How much can the spectrum change?

The guarantee on outer detections applies to the centroid list. With the
same center for recovery and inversion, the energy scale of the boundary
is `α × radius²` when α is in eV per camera pixel squared. The inverse Abel
integral at a given radius uses the projection from that radius outward.
Binning and interpolation can blur the boundary. A regularized pBASEX fit
uses shared coefficients, so its effects can extend to higher energies.

For example, we compared recovery off and on for 100 evenly spaced frames at
each of two ODLele4 positions (185.835 and 202.000 mm). Both fits used a
measured profile, a 28 ADU threshold, a 40-pixel overlap threshold, a 60 ADU
amplitude cutoff and 2-pixel separation. The fixed fit skipped the pair test.
The adaptive fit used scales 0.85–1.25 and a 4 ADU split cutoff. All 222,614
fixed-fit and 239,655 adaptive-fit outer records were unchanged within
their respective comparisons.

We fixed the one-based center at (477, 474), rotated 90° counterclockwise
and used the upper-right and lower-right quadrants after rotation. The
26-pixel radius corresponds to 0.484 eV at α = 0.00071605727 eV/px².
Treat peak positions and yields below this energy as sensitive to
centroiding in this setup. Spectral changes can extend above this energy.

The pBASEX fit used a 512-pixel Gaussian basis (512 radial functions,
maximum order 4, σ = 0.6 px) and regularization 10.

| Energy (eV) | Hansen–Law | pBASEX |
| --- | ---: | ---: |
| 0–0.1 | 43–92% lower | 57–95% lower |
| 0–0.5 | 42–71% lower | 45–71% lower |
| 0.5–1 | −0.02% to +0.96% | −0.73% to +1.21% |
| 1–5 | under 0.000001% change | 0.22–0.73% lower |
| 5–80 | unchanged | 0.012–0.031% lower |
| 0–80 | 1.2–3.1% lower | 1.1–2.9% lower |

Each entry summarizes the net change in signed per-shot spectral area
relative to recovery off across the two positions and two fits. We weighted
each bin by its energy width inside the band. Individual bins near the
boundary can change much more than the band total. These ranges describe
this sample only. They cannot establish whether a near-zero peak is physical.

For your own comparison, hold the inversion center, rotation, quadrants
and calibration fixed. Automatic centering can move when the brightest
pixel changes. Compare per-shot spectra before normalizing to total area,
since that normalization rescales the entire curve.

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
For fixed profile fitting, `ParallelWorkspace(workers=4, tiles=8)` uses
`scheduling=:spatial` by default. Workers can share seed scoring and refine
independent flashes in large groups. HGCM buffers fitted hits to preserve
each callback's detection order. Set `scheduling=:static` to send hits
directly as each worker finds them. See the [scheduling options and
measured latency](docs/live-processing.md#schedule-fixed-profile-fits).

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

**Neighboring-group masking is on by default.** All profile fitters
automatically exclude above-threshold pixels from other connected groups
in the fitting window, with or without the pair test. Pixels at or below
the threshold remain available unless saturated. Faint tails can still
bias a fit. See the
[paired replay and latency measurements](docs/live-processing.md#neighboring-group-masking).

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

Try this option if the fixed template splits broad, isolated flashes. Start
with widths alone, then repeat with `split_gain=4.0` to test nearby pairs.
The example explicitly disables the pair test for the first comparison.

```julia
flash_fit = AdaptiveFlashFit(profile; min_amplitude=60.0, min_separation=2.0,
                             scales=0.85:0.05:1.25, bright_amplitude=200.0,
                             radius=6, split_gain=Inf, gradient_warm_start=true)
settings = Settings(; threshold=28, min_area=2, overlap_area=40,
                     overlap_method=:adaptive_profile, flash_fit)
```

The adaptive fitter chooses a width from scaled versions of the measured
profile before subtracting a fitted flash. Once you select `AdaptiveFlashFit`,
its default `split_gain=4.0` enables a comparison of one adjustable-width
profile with two jointly fitted profiles near a bright flash. The fixed
`FlashFit` uses a separate option, `split_min_rms_gain`, which defaults to
`Inf` (off). Both fitters report `method=:profile`, so save the fitter and
its settings alongside the detections.

**Missed neighbors.** With the adaptive pair test enabled, HGCM skips
ordinary seeds within `radius` of a fitted flash at or above
`bright_amplitude`. The pair test can add only one neighbor to that flash.
In a [three-flash example](docs/parameter-selection.md#three-flashes-in-one-group),
widths alone recovered all three flashes and the pair test returned two.
This search radius is independent of the central recovery radius.

**False detections on curved backgrounds.** Adaptive fitting applies to
eligible groups across the detector, even when central recovery is off.
The fit estimates a constant background within each window. A broad,
curved background can fit better with a flash added, especially when
the window includes dimmer pixels far from the peak. The adaptive fitter
uses a common window large enough for its widest profile. Zero padding
the input template also enlarges that window.

In the [background-only test](#check-for-missing-or-displaced-flashes),
the original 11 × 11 template gave a 17 × 17 adaptive fitting window and
zero detections. Padding the same template to 17 × 17 enlarged the window
to 23 × 23. The widest profile (1.25×) gave a fitted amplitude of 65.65 ADU,
above the 60 ADU cutoff. Disabling the pair test or gradient warm start
still produced the false detection. Repeat background-only checks when
changing the template size, width range or amplitude threshold.

Use this mode to evaluate template mismatch. The example cutoffs are
experimental values in ADU for a particular detector. Subtracting a wide
profile can also absorb a real nearby flash. Validate the width range and
pair threshold with measured singles, known overlaps, and crowded
injection tests before interpreting quantitative yields.

## Develop

Run the synthetic tests with `julia --project=. -e "using Pkg; Pkg.test()"`.
See the [agent instructions](AGENTS.md) for repository conventions.
