# Process frames during acquisition

Use Julia 1.12 or newer for both setup and acquisition. Follow the
[quick start](../README.md#quick-start) in the HGCM checkout before
launching a worker. For a managed worker that uses
`--compiled-modules=existing`, build the cache with the worker's Julia
installation and depot.

HGCM uses PrecompileTools to exercise background estimation, intensity
moments and fixed-profile fitting on synthetic UInt16 frames during package
precompilation. Run one representative frame through the complete live
workflow before acquisition. The worker still needs to prepare the pBASEX
response table and can compile methods for its own callback types.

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

## Consume detections as they are finalized

Use `foreach_detection!` to pass each detection directly to a consumer
without collecting a frame-wide vector. This example uses the frame,
workspace, and settings from the [quick start](../README.md#quick-start).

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
[Profile-fitting options](centroiding.md#choose-the-initial-fit-and-optional-pair-test)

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

### Schedule fixed profile fits

For `overlap_method=:profile`, the parallel workspace uses `:spatial` by
default. You can change the schedule when you create the workspace.
Keep the same settings, callbacks and pBASEX tallies.

```julia
parallel = ParallelWorkspace(; workers, tiles=8)
```

| Schedule | How work is assigned |
| --- | --- |
| `:static` | Each worker processes a contiguous range of labels and emits hits directly. |
| `:balanced` | Assign each overlap group, largest first, to the worker with the lowest assigned pixel count. |
| `:dynamic` | Free workers claim the next largest unprocessed group from a shared queue. |
| `:cooperative` | Use the dynamic queue and share read-only peak searches and initial scores within large groups. |
| `:spatial` (default) | Add parallel position refinement and refitting for spatially independent flashes. |

All schedules except `:static` buffer fitted hits until all overlap groups finish.
HGCM then emits the original label ranges to their original callbacks.
This uses extra memory and delays the first callback, while keeping each
worker's detection order and spectrum accumulation order unchanged.
Set `scheduling=:static` for direct callbacks without this buffer.
One worker and non-strided frames retain the original processing path.
For joint fits, only the experimental combination below uses this queue.

Cooperative scans use at least 4,096 group pixels per chunk and at most
the smaller of the worker and Julia thread counts. A group needs at least
8,192 pixels for two chunks. Each task reads the same residual and stores
its own scores. HGCM joins the tasks before sorting candidates. With
`:cooperative`, refinement and subtraction still run serially within a group.

#### Spatial refinement

The default `:spatial` schedule also shares refinement across workers.
A pass needs at least two scan chunks and 32 seed or
refit jobs. Smaller passes keep the serial refinement loop. The optional
one-versus-two test remains serial within each group in every mode.

Before each pass, HGCM marks the 4 × 4 pixel tiles that each job might
access. This includes the padded template, the search for nearby centers,
and possible shifts of one pixel during refinement plus one more for a
gradient start. These tiles track dependencies separately from the strips
used for labeling. Two jobs that share a tile run in the original order,
even if they only read that tile. For example, if A must precede B and B
must precede C, C still waits for B even when A and C are far apart.

Workers take ready jobs from a queue. Each seed has its own result slot.
After the tasks finish, HGCM removes rejected seeds in the original order
and updates the center indices. The next refit pass uses a fresh dependency
graph because centers can move. The extra bookkeeping can cost more than
it saves when nearly every fit has to wait for its neighbors.

#### Spatial scheduling for joint fits

Select the joint solver explicitly when you prepare the calibration.
Keep the same pBASEX tallies and parallel callback as in the live example.

```julia
flash_fit = FlashFit(profile; min_amplitude=60, min_separation=2,
                     split_min_rms_gain=4.0, joint_solver=:spatial)
settings = Settings(; threshold=28, min_area=2, overlap_area=40,
                    overlap_method=:joint_profile, flash_fit)
parallel = ParallelWorkspace(; workers=4, tiles=4, scheduling=:spatial)
```

These are example settings. Omit `split_min_rms_gain` to skip the pair test.
Start Julia with enough threads for the workers. The number of helpers per
group is limited by both counts. When one group dominates, helpers can
build the interaction graph and check independent split proposals. Workers
still send the same label ranges to the same callbacks. Buffering can delay
the first callback and increase memory use.

Compare with `joint_solver=:active` using the same frame sequence, geometry,
worker count and split setting. Measure the complete time to a spectrum
and the fraction of frames that miss the acquisition interval.
[How the spatial joint solver works](joint-flash-profile-fitting.md#experimental-spatial-joint-solver)

## Experimental options during acquisition

Both [PR #16 options](parameter-selection.md#evaluate-the-experimental-options)
are off by default. Keep the fixed profile and private tallies as a timing
baseline. Test changes on recorded frames before acquisition.

| Configuration | `centroid!` | `foreach_detection!` | `foreach_detection_parallel!` |
| --- | --- | --- | --- |
| Fixed profile | Yes | Yes | Yes |
| [Experimental adaptive profile](experimental-centroiding.md#experimental-adaptive-width-fit) | Yes | Yes | Yes |
| Experimental central recovery with either fitter | Yes | No | No |

For adaptive widths, use the settings in the
[adaptive-width example](experimental-centroiding.md#experimental-adaptive-width-fit)
with the same callback or private tallies. Check the pair-test setting explicitly.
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
[central signal](experimental-centroiding.md#check-for-missing-or-displaced-flashes)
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
This benchmark used static scheduling. Each worker processed whole
connected groups, so one worker had to fit the largest group alone.
Median detection and per-hit tallying rose from 0.54 to 8.02 ms.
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

### Paired scheduling benchmark before neighboring-group masking

We repeated the two-recording comparison above with the same hardware,
template, basis and fit settings. For each recording of N frames, the 60
zero-based indices were `floor(i * (N - 1) / 59)` for i from 0 through 59.
We rotated the order of five implementations across five warmed passes
per frame. Times below are the median and 95th percentile of the 60
per-frame medians, in milliseconds, from background estimation through
pBASEX spectrum reduction.

| Implementation | 1705 median | 1705 P95 | 187p75 median | 187p75 P95 | 187p75 over 10 ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original HGCM `743903e` | 0.87 | 2.35 | 8.32 | 12.39 | 15/60 |
| `:static` | 0.93 | 2.58 | 8.55 | 13.08 | 20/60 |
| `:balanced` | 0.89 | 1.83 | 7.82 | 11.70 | 13/60 |
| `:dynamic` | 0.87 | 1.78 | 7.88 | 11.80 | 13/60 |
| `:cooperative` | 0.86 | 1.78 | 5.80 | 8.62 | 1/60 |

All four schedules reproduced the original per-worker detection values
and order (24,484 hits on `1705_1ms_ele` and 56,440 on `187p75_ele`) and
all 120 spectra exactly. Groups reached 8,192 pixels in 55 dense frames
and zero sparse frames. On the sparse sample the dynamic and cooperative
modes therefore ran the same algorithm. Small timing differences can vary
between runs. The highest cooperative per-frame median was 10.29 ms.
Eight of the 300 individual dense-frame timings exceeded 10 ms, even
before transport and plotting. Measure the full acquisition path before
relying on 100 Hz operation.

### Spatial refinement benchmark before neighboring-group masking

We reran the same 60 frames per recording with the same fixed-profile
settings, rotating three implementations across six warmed passes. The
table gives the median and 95th percentile of the per-frame medians in ms.

| Implementation | 1705 median | 1705 P95 | 187p75 median | 187p75 P95 |
| --- | ---: | ---: | ---: | ---: |
| Original HGCM `743903e` | 0.85 | 2.32 | 8.22 | 12.16 |
| Cooperative `b78d8f2` | 0.83 | 1.74 | 5.70 | 8.50 |
| Spatial | 0.83 | 1.71 | 4.23 | 6.27 |

Spatial refinement ran on 55 of the 60 dense frames and none of the
sparse frames. Compared with cooperative scheduling, the dense median
fell by 26%. The longest individual spatial timing was 8.10 ms across
360 dense trials. These times exclude transport, plotting and disk reads,
so they cannot establish an end-to-end 100 Hz acquisition rate.

For a separate correctness check, we processed both complete recordings
with all three implementations. Each worker received exactly the same
detections in the same order, including coordinates, weight, method and
area. All per-frame pBASEX intensity arrays matched exactly.

| Recording | Frames | Frames using spatial refinement | Detections |
| --- | ---: | ---: | ---: |
| `1705_1ms_ele` | 2,763 | 0 | 1,235,113 |
| `187p75_ele` | 500 | 447 | 457,553 |

These counts use the shared benchmark calibration, 40-pixel overlap
threshold and disabled pair test. Counts from dataset-specific settings
can differ.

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

### Scheduling with neighboring-group masking

Use this comparison for the current fixed fitter. The earlier scheduling
benchmarks used a fitter that included pixels from nearby groups.
We repeated the same 60 frames per recording with the mask and faster
scoring enabled. We used four Julia threads, eight strips and the same
40-pixel area threshold as the occupancy test. We rotated the schedules
for eight passes and reversed the rotation for eight more.

Each table entry gives the median or 95th percentile of 60 frame medians
in milliseconds. Each frame median covers 16 runs.

| Schedule | 1705 median | 1705 P95 | 187p75 median | 187p75 P95 | Dense frame medians over 10 ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| Static | 0.96 | 3.01 | 9.71 | 14.41 | 26/60 |
| Cooperative | 0.92 | 2.22 | 7.43 | 11.08 | 9/60 |
| Spatial (default) | 0.90 | 2.21 | 5.33 | 7.69 | 0/60 |

With spatial scheduling, 34 of 960 individual dense trials exceeded 10 ms.
The slowest took 50.78 ms. The measurements exclude camera transfer,
file reads and display. Check the complete system before relying on 100 Hz.

All five schedules matched the masked reference on the 120 sampled frames.
We also compared the spatial schedule with the reference on both full
recordings. Every detection field, each worker's order and all 3,263 live
spectra matched exactly. The offline 4 ADU pair test also gave identical
detections. The counts appear in the table above. Spatial refinement ran
on 447 of 500 dense frames and none of the 2,763 sparse frames.
