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
