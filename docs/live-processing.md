# Process frames during acquisition

Reuse one `Workspace` for successive frames handled by the same caller. Pass
one frame matrix per call. Use `centroid!` when you need to save the detections
or pass the full list to another function. Use `foreach_detection!` when a
histogram or spectrum accumulator can consume each detection as it arrives.

HGCM joins connected groups across tile boundaries before emitting detections.
HGCM finishes each overlap group, including any enabled pair test, before
it emits a detection. Callback
calls run in serial detection order. Keep the frame and workspace unchanged
inside the callback. If the callback throws, the call stops and the consumer
may already contain earlier detections from that frame.

## Accumulate a pBASEX spectrum per frame

Use a PBASEX revision with `CentroidSpectrumAccumulator`.
[PBASEX PR #20](https://github.com/jakiesumrain/PBASEX-Julia/pull/20)

Load an unweighted quadrant basis as a `BASISData{Float64}` and use a square
detector frame. Prepare the fit once for a fixed frame shape, detector center,
and fit settings. HGCM indexes the frame as `frame[x, y]`. PBASEX takes the
shape in `(rows, columns)` order and the center as a one-based `(x, y)` pair.

Prepare a `FlashFit` from isolated flashes for the default profile fitter.
Choose the threshold, group areas, and minimum amplitude for the detector.
[Estimate a profile calibration from measured frames](flash-fit-calibration.md)

```julia
using HGCM, PBASEX

# Supply a loaded basis, a sample frame, and the experimental calibration.
frame_shape = (size(frame, 2), size(frame, 1))
fit = PrecomputedCentroidSpectrum(basis, frame_shape;
    center=detector_center, rotation=rotation, alpha=alpha, reg=reg)
workspace = Workspace(labeling=:tiled)
accumulator = CentroidSpectrumAccumulator(fit)
flash_fit = FlashFit(profile; min_amplitude)
settings = Settings(; threshold, min_area, overlap_area, overlap_method=:profile, flash_fit)
```

The example uses the default residual-peak fit and skips the one-versus-two
test. To run the pair test, set a finite `split_min_rms_gain` in `FlashFit`.
To start the fit from a full gradient scan, set `overlap_method=:joint_profile`
in `Settings`. These options can be enabled independently. The callback and
accumulator calls are the same for either initial fit and pair-test setting.
Include the selected fitting mode in live latency measurements.
[Profile-fitting options](../README.md#choose-the-initial-fit-and-optional-pair-test)

Run the following for every frame using the same geometry and your chosen
HGCM `settings`. For fixed correction, load a dark image once before acquisition
and reuse it as `dark`. Its dimensions and one-based `[x, y]` order must match
the raw camera frame. Both inputs can be shared across workers when they are
strided matrices. Keep both unchanged until the call returns.

```julia
PBASEX.reset!(accumulator)
foreach_detection!(accumulator, workspace, frame, settings; background=dark)
result = PBASEX.spectrum(accumulator)
```

Each accepted detection contributes one count at its pixel.
The result contains the energy axis `E` and intensity `IE`. Reset the
accumulator before every frame, including after an interrupted call. Read
the spectrum after centroiding finishes successfully.

If you also need to save the detections, collect them with `centroid!` and
call `fit(hits)` on the resulting vector. For concurrent frame calls, use a
separate HGCM workspace and spectrum accumulator for each caller. The callers
can share the prepared fit. See the [PBASEX usage guide](https://github.com/jakiesumrain/PBASEX-Julia/blob/c86251e438493f27f8463fe527e1d88762c8885f/docs/usage.md#pass-each-hgcm-detection-to-the-fit-as-it-is-finalized).

## Fit flash profiles with private spectrum tallies

Use HGCM with `ParallelWorkspace` and PBASEX with `spectrum(tallies)`.
[HGCM PR #7](https://github.com/jakiesumrain/HGCM.jl/pull/7) ·
[PBASEX PR #22](https://github.com/jakiesumrain/PBASEX-Julia/pull/22)

Use a Julia process with multiple compute threads. After labeling strips and
joining their boundaries, HGCM finalizes independent groups in parallel.
Give each worker its own accumulator and share the prepared fit.

```julia
workers = Threads.nthreads()
parallel = ParallelWorkspace(; workers)
tallies = [CentroidSpectrumAccumulator(fit) for _ in 1:workers]

function profile_spectrum!(tallies, parallel, frame, settings; background=0)
    foreach(PBASEX.reset!, tallies)
    foreach_detection_parallel!(tallies, parallel, frame, settings; background)
    return PBASEX.spectrum(tallies)
end

result = profile_spectrum!(tallies, parallel, frame, settings)
```

Use the profile calibration in `settings` from the setup above. For a fixed
map, call `profile_spectrum!(tallies, parallel, frame, settings; background=dark)`.
For an automatic scalar estimate, pass `clipped_background!(parallel, frame)`
as `background` instead. A fixed map skips the histogram and clipping step.
Use `background=0` for previously corrected frames. Reuse the workspace and
tallies after the call returns.
Each tally receives a consecutive part of the serial sequence. The spectrum
can differ by floating-point roundoff because PBASEX adds the partial sums.

## Experimental options during acquisition

Both [PR #16 options](parameter-selection.md#evaluate-the-experimental-options)
are off by default. Keep the fixed profile and private tallies as a timing
baseline. Test changes on recorded frames before acquisition.

| Configuration | `centroid!` | `foreach_detection!` | `foreach_detection_parallel!` |
| --- | --- | --- | --- |
| Fixed profile | Yes | Yes | Yes |
| [Experimental adaptive profile](../README.md#experimental-adaptive-width-fit) | Yes | Yes | Yes |
| Experimental central recovery with either fitter | Yes | No | No |

For adaptive widths, pass the adaptive `settings` from the README to the
same callback or private tallies. Check the pair-test setting explicitly.
The adaptive constructor enables it by default. Measure latency on crowded
frames and check whether nearby flashes are lost.

For central recovery, HGCM must reconcile detections from up to two passes
before any counts enter the spectrum. Use the tiled `Workspace` and prepared
pBASEX `fit` from the serial example. Allocate `hits` and `recovery` once.

```julia
hits = Detection[]
recovery = CentralRecovery(; center=detector_center, radius=26)

# Repeat these three lines for each UInt16 frame.
background = clipped_background!(workspace, frame)
centroid!(hits, workspace, frame, settings; background, central_recovery=recovery)
result = fit(hits)
```

For a fixed dark map, use `background=dark` instead of estimating a scalar.
Only send the final merged list to pBASEX. Counting the first pass as well
would duplicate detections. Validate the
[central signal](../README.md#check-for-missing-or-displaced-flashes)
before using these spectra for quantitative yields.

### Example latency on recorded frames

On 60 evenly spaced `1705_1ms_ele` frames, the following times include
clipped background estimation, centroiding and pBASEX spectrum generation.
Each row summarizes the per-frame medians of three warmed runs. Frame reads,
compilation, basis preparation and display are excluded.

| HGCM configuration | Spectrum path | Median (ms) | 95th percentile (ms) |
| --- | --- | ---: | ---: |
| Fixed profile, 4 ADU split | Parallel tallies | 1.27 | 5.23 |
| Adaptive profile, 4 ADU split | Parallel tallies | 5.51 | 54.26 |
| Fixed profile, 4 ADU split and 26 px recovery | Merged list | 5.96 | 22.98 |

The comparison used HGCM `40f623d`, PBASEX `d063554`, Julia 1.12.4, four
Julia threads, one BLAS thread, eight strips and a 512-function Gaussian
basis. The 1024 × 1024 frames used a measured template, a 28 ADU threshold,
minimum area 2, overlap area 60, minimum amplitude 60 ADU and 2 px separation.
The recovery row includes the change to buffered processing. These timings
depend on hardware and frame occupancy. Compare the slow frames with your
acquisition interval before enabling either option.

### Effect of connected-group size on live latency

On a Windows PC with a Core i7-8700K, we replayed 60 evenly spaced frames
from each full recording. We preloaded the 1024 × 1024 frames, warmed each
configuration, and ran three timed passes. The table summarizes the median
of those three times for each frame. Timing includes clipped background
estimation, HGCM detection, per-hit pBASEX tallying, and spectrum reduction.
It excludes frame reads, compilation, basis preparation, transport, and
plotting.

Both recordings used HGCM `3ee44cc`, PBASEX `d063554`, Julia 1.12.4, four
Julia workers, eight labeling strips, and one BLAS thread. To isolate the
effect of the input frames, both runs used the same measured `187p75_ele`
template and `matched_r512_k256_l2_sigma1p6.h5` pBASEX basis. Fixed profile
fitting used a 28 ADU threshold, a minimum area of 2 pixels, a 40-pixel
overlap area, a 60 ADU minimum fitted amplitude, a 2-pixel minimum
separation, three fit passes, and four subpixel subdivisions.
`early_seed_cutoff` and `gradient_warm_start` were enabled. Pair splitting
and central recovery were disabled.

| Recording | Median (ms) | 95th percentile (ms) | Slowest sampled frame (ms) | Median largest connected group (pixels) | Median groups sent to profile fitting |
| --- | ---: | ---: | ---: | ---: | ---: |
| `1705_1ms_ele` | 0.90 | 2.41 | 2.70 | 117 | 36 |
| `187p75_ele` | 8.43 | 12.43 | 14.12 | 21,862 | 108 |

The dense `187p75_ele` recording took 9.4 times as long at the median. Its
largest connected group was about 188 times larger on a typical frame.
HGCM gives independent groups to different workers. A single connected
group stays with one worker so that overlapping flashes can share the fit
residual. Median detection and per-hit tallying rose from 0.54 to 8.02 ms.
The final pBASEX spectrum reduction took about 0.1 ms for either recording.

With the measured `1705_1ms_ele` template, a 60-pixel overlap area, a 4 ADU
split, gradient warm start disabled, and a 512-function Gaussian basis,
the `1705_1ms_ele` replay took 1.21 ms at the median and 5.04 ms at the 95th
percentile, close to the benchmark above.

At 50 frames/s, the 20 ms frame interval exceeded all 60 per-frame medians
for `187p75_ele`, with at least 5.88 ms of headroom in this sample. At 100
frames/s, 17 of the 60 per-frame medians exceeded the 10 ms interval.
The 50 frames/s result measures the processing budget. Establishing the
end-to-end drop rate at a 4 Hz plot refresh also requires timing the live
transport and plotting path.

## Measure latency across frame transitions

The gradient merge grid is workspace scratch space. It clears the whole table
after a dense group and clears only touched cells after a sparse group in a
large table. This lets the same workspace handle a dense frame followed by
sparse frames without a large reset cost.

In a synthetic tiled benchmark with four Julia threads and eight strips, a
65,025-detection frame was followed by 40 repeats of a 1,024-detection frame.
The grid reset change reduced median sparse-frame centroiding time from
206.71 ms to 6.25 ms, with identical detections and order. [Grid benchmark](https://github.com/jakiesumrain/HGCM.jl/pull/4)

Include dense-to-sparse transitions when timing a representative acquisition.
Measure decoding, background correction, centroiding, and spectrum fitting
together when comparing processing time with the frame interval.

### Neighboring-group masking

Neighboring-group masking is on by default for `centroid!`,
`foreach_detection!` and `foreach_detection_parallel!`. All profile
fitters exclude above-threshold pixels from other connected groups.
No change to the live settings or pBASEX accumulators is needed.
The area test still runs first. In the guide, two groups of 21 pixels each
enter the fit because the example sets the overlap threshold to 2. At 8 px
separation, the 100 ADU flash moved from 8.50 to 8.00 px with the mask.
With a 40 px cutoff, both groups use moments and already give exact centers.

We compared the original fitter at `cee755f` and the masked fitter at `1ded3ca`
on the same 60 frames per dataset as the occupancy benchmark. We kept
its settings and alternated the two versions for six warmed passes.
The table summarizes the median time per frame across those passes.
The earlier occupancy measurements above predate the mask.

| Recording | Median before → masked (ms) | P95 before → masked (ms) | Frames over 10 ms before → masked |
| --- | ---: | ---: | ---: |
| 1705_1ms_ele | 0.84 → 0.97 | 2.36 → 3.35 | 0 → 0 |
| 187p75_ele | 8.26 → 10.08 | 12.13 → 14.92 | 14 → 31 |

For the full recordings, the relative L2 change in the mean live pBASEX
spectrum was 0.58% for 1705 and 0.85% for 187p75. These results describe
this hardware and these frames. The mask can increase latency because
each masked trial must recompute template statistics on its usable pixels.

A separate all-quadrant Hansen–Law replay used each recording’s own template,
a 4 ADU pair cutoff and no gradient warm start. With 60 px overlap on 1705
(2,763 frames), counts rose from 1,266,246 to 1,269,518. With 200 px on
187p75 (500 frames), counts rose from 516,047 to 516,912. The Xe 4d dip
rose from 5.17% to 5.40% and from 20.72% to 20.77%, respectively, relative
to each spectrum’s taller peak. These changes do not establish better
resolution or a more accurate electron count.

### Faster scoring with the same mask

The fixed fitter caches the running sums of the template weights and their
squares. At the first masked pixel it can reuse the sums for all earlier
pixels. The time saved depends on where that pixel occurs. Subtracting
excluded weights from the full totals would change floating-point rounding.
In a check of 2,704 single-pixel masks on the measured template, subtraction
changed 390 fitted amplitudes by up to 8.53 × 10⁻¹⁴ ADU.

With four subpixel subdivisions, the fitter evaluates eight trial centers
together. If any trial encounters a mask, all eight resume at the start of
that row. Each trial keeps its own valid-pixel count and sums of signal,
weight, squared weight and signal times weight. Each sum follows the
original pixel order. Detector edges still use scalar scoring.

We compared the masked baseline at `e986f75` with this optimization on the
same 60 frames per recording and with the occupancy benchmark settings.
For each frame we alternated which version ran first over 12 warmed passes
and took the median for each version. The table summarizes those 60 medians.
Timing includes background estimation, parallel HGCM callbacks and pBASEX
spectrum calculation. It excludes file reads, transfer and display.

| Recording | Median before → after (ms) | P95 before → after (ms) | Frames over 10 ms before → after |
| --- | ---: | ---: | ---: |
| `1705_1ms_ele` | 1.056 → 1.007 | 3.691 → 3.344 | 0 → 0 |
| `187p75_ele` | 10.198 → 9.495 | 15.154 → 14.097 | 31 → 26 |

The optimized version was faster on 52 of 60 sparse frames and all 60
dense frames. The dense median fell below 10 ms, but 26 sampled frames
still exceeded the 100 Hz processing budget.

We also replayed both complete recordings with each version. All positions,
weights, methods, pixel counts and detection orders matched exactly, including
the order within each live worker. Every bin of every live pBASEX spectrum
matched bit for bit. The offline comparison checked the detections produced
with the 4 ADU pair test settings described above.

| Recording | Frames | Live detections per version | Offline detections per version |
| --- | ---: | ---: | ---: |
| `1705_1ms_ele` | 2,763 | 1,238,083 | 1,269,518 |
| `187p75_ele` | 500 | 459,229 | 516,912 |
