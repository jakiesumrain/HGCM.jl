# Choose HGCM parameters for an experiment

Use representative frames to choose the background correction, threshold, and
spot sizes. Keep the same frames and preprocessing when comparing settings.

## Check the center and the full detector separately

In the [noisy Xe model experiment](model-experiment.html#results), the best central score changed with the impact density.
Joint +4 led inside 30 pixels at moderate density. Profile +4 led there at severe density.
Both reported fewer than half the true central impacts at severe density.
The [interactive comparison](undergraduate-guide.html#xeLab) shows all five methods.

The main comparison sent groups of 60 pixels or more to the fitter.
The [inner ring test](model-experiment.html#inner) used 200 pixels.
Use these settings as examples. Check the group sizes and the background in your frames.
Inspect [blank frames](model-experiment.html#background) and [smooth light without rings](model-experiment.html#passes) before you assign a physical origin to a peak.

## Establish a baseline

1. **Correct the background.** Pass a per-pixel dark image to `centroid!` as
   `background=dark_map`. For a `UInt16` frame with a uniform background,
   use `clipped_background!` to estimate a scalar offset.
2. **Choose `threshold` and `min_area`.** Inspect dark frames and isolated
   flashes. Set `threshold` in camera intensity units (ADU) above the background.
   Use `min_area` to reject small connected groups. Changing `threshold` can
   change both the size and connectivity of a group, so recheck `min_area`
   after changing it.
3. **Disable splitting for the first pass.** Set `overlap_area=length(frame) + 1`
   to get one detection per retained group. Plot the distribution of
   `Detection.area` and inspect unusually large groups on the corrected frame.
   To compare area with integrated intensity, sum the corrected pixel values
   over each group in your analysis. `Detection.weight` records the peak signal
   or the sum of merged peak signals. Profile fits report fitted peak
   amplitude.

## Evaluate the experimental options

[PR #16](https://github.com/jakiesumrain/HGCM.jl/pull/16) added two independent
options. Both are off by default. Use the same frames, dark correction,
threshold, area cuts and measured template for each comparison.

1. **Start with the fixed profile.** Save the settings, including whether
   the fixed pair test is enabled. Record detections per frame and per radius.
2. **Test width variation.** If isolated broad flashes produce extra hits,
   try [adaptive widths](experimental-centroiding.md#experimental-adaptive-width-fit) with
   `split_gain=Inf`. Repeat with a finite gain on known pairs and triples.
   Include background-only frames to check for false hits on curved backgrounds.
   Check the entire detector because every eligible group can change.
3. **Test the central background separately.** Keep the fitter fixed and
   compare [central recovery](experimental-centroiding.md#recover-flashes-near-the-detector-center)
   off and on. Inject measured isolated flashes at the center, a few pixels
   away and on both sides of the replacement radius. Use flat and sloping
   backgrounds. Record missed flashes, extra hits and radial displacement.
4. **Check the spectrum.** Keep center, rotation, quadrants, energy calibration
   and inversion settings fixed. Compare per-shot yields before normalization
   and inspect the Xe 4d dip and widths where applicable. Even with identical
   outer detections, a regularized pBASEX fit can change higher-energy bins.

### Three flashes in one group

This noiseless example reproduces a limitation of the adaptive pair test at
HGCM revision `40f623d`. A 400 ADU flash has two 120 ADU neighbors, each
`d` pixels from its center. All amplitudes are above a flat 60 ADU background.
The three flashes use the same Gaussian template with σ = 1.5 pixels.

```julia
using HGCM

profile = [exp(-(x^2 + y^2) / (2 * 1.5^2)) for x in -5:5, y in -5:5]
workspace = Workspace()
for gain in (Inf, 4.0)
    fit = AdaptiveFlashFit(profile; min_amplitude=60, min_separation=2,
                           bright_amplitude=200, radius=6, split_gain=gain)
    settings = Settings(; threshold=28, min_area=2, overlap_area=60,
                         overlap_method=:adaptive_profile, flash_fit=fit)
    for d in (4, 5, 6)
        frame = fill(60.0, 109, 109)
        for (x, amplitude) in ((55, 400), (55-d, 120), (55+d, 120))
            frame[x-5:x+5, 50:60] .+= amplitude .* profile
        end
        hits = centroid!(Detection[], workspace, frame, settings; background=60)
        println((gain, d, length(hits)))
    end
end
```

| Distance to each neighbor (px) | Injected | Widths only | Widths + 4 ADU pair test |
| ---: | ---: | ---: | ---: |
| 4 | 3 | 3 | 2 |
| 5 | 3 | 3 | 2 |
| 6 | 3 | 3 | 2 |

Both neighbors fall within the bright flash's six-pixel search radius.
The finite gain setting suppresses their independent seeds and allows the
bright flash to add one companion. Other seeds can still produce detections
elsewhere in the same group. This example demonstrates a failure mode.
Its counts do not estimate the loss rate in measured data.

## Tune gradient splitting

Set `overlap_method=:gradient` for this sweep. For profile fitting,
see [joint flash-profile fitting](joint-flash-profile-fitting.md).

`overlap_area` is the minimum number of connected, above-threshold pixels
that triggers a gradient peak search. Lowering it makes more groups eligible
for splitting. Each resulting center carries the original group's `area`.
`merge_radius` controls how close gradient candidates within a group must be
to merge. Start with the default of 1.5 pixels and hold it fixed when sweeping
the overlap area. Use `merge_radius=0` to disable merging.

Compare the number of detections and inspect where added detections appear.
For a photoelectron spectrum (PES), compare peak widths, the dip between peaks,
and low-energy signal using the same reconstruction and normalization.

For acquisition-time processing, keep the same settings and background
correction when moving from a saved detection vector to a spectrum callback.
See [live frame processing](live-processing.md).

## Worked example on `1105_1_ele`

The acquisition used 1024 × 1024 frames. The tuning sweep held the per-pixel
dark correction, `threshold=28` ADU, `min_area=2`, and `merge_radius=1.5` fixed.
The split-off baseline used `overlap_area=1_048_577`.

To apply the full-run configuration to a single frame already loaded as a
Julia matrix, use the same dark-map orientation as the frame.

```julia
using HGCM

settings = Settings(threshold=28, min_area=2, overlap_area=200,
                    overlap_method=:gradient, merge_radius=1.5)
workspace = Workspace(labeling=:tiled, tiles=8)
hits = centroid!(Detection[], workspace, raw_frame, settings; background=dark_map)
```

The full run used eight strips on four Julia compute threads.

### Overlap sweep on 1,200 frames

| Global splitting cutoff (pixels) | Xe 4d FWHM lower / upper (eV) | Dip (% of peak) | Median low-energy signal (% of peak) |
| --- | ---: | ---: | ---: |
| Off | 0.90 / 0.98 | 6.1 | 6.9 |
| 41 | 1.19 / 1.17 | 21.6 | 81.6 |
| 100 | 0.97 / 1.00 | 10.4 | 111.3 |
| 200 | 0.94 / 0.99 | 6.7 | 111.3 |
| 500 | 0.90 / 0.98 | 6.1 | 88.4 |
| 1,600 | 0.90 / 0.98 | 6.1 | 66.4 |
| 6,400 | 0.90 / 0.98 | 6.1 | 14.9 |
| Saved PicassoSR | 0.94 / 0.89 | 13.0 | 19.1 |

FWHM means full width at half maximum above a local baseline. Each spectrum
uses its own taller Xe 4d peak as 100%. The dip is the minimum from 24.0 to
24.7 eV. The low-energy value is the median from 0.5 to 3.0 eV.

On this sample, 500 pixels and higher preserved the split-off doublet widths
and dip. The 6,400-pixel cutoff brought the low-energy signal closest to the
saved PicassoSR value among the tested global cutoffs. The split-off setting
provides a baseline for comparing those changes.

### Full acquisition at 200 pixels

![Full-run PES comparison between HGCM and saved PicassoSR, with low-energy and Xe 4d zooms](images/1105-1-ele-pes-comparison.png)

On all 120,000 frames, HGCM produced 76,358,734 detections and PicassoSR
produced 52,623,001. The Xe 4d widths were similar at 0.927 / 0.915 eV for
HGCM and 0.914 / 0.900 eV for PicassoSR. The dip was 9.7% versus 5.9%, and
the median low-energy signal was 104.3% versus 19.9%.

Both spectra used one-pixel histogram bins, the same detector center, a 90°
counterclockwise rotation, and Hansen–Law inversion with all four quadrants
and no symmetry axis. The energy scale was 0.00071650804 eV per pixel squared.

## Profile fitting on `1705_1ms_ele`

With `overlap_method=:profile`, `overlap_area` sets the minimum group size
that enters the profile fitter. Smaller retained groups yield one
intensity-weighted center. After the fitter finds a spot, a finite
`split_min_rms_gain` enables the one-versus-two flash test.

The sweep used the same 1,200 sampled frames and saved PicassoSR detections
for every comparison. Both methods used per-frame median subtraction. HGCM
used a profile measured on this dataset and held `threshold=28` ADU,
`min_area=2`, `min_amplitude=60` ADU, `min_separation=2` pixels, and
`early_seed_cutoff=true` fixed, with gradient warm start off. The sweep
tested overlap areas of 200, 100, 60, 40, 25, 15, and 8 pixels at
`split_min_rms_gain=4.0` and `Inf`.

| Overlap area | Pair test | Xe 4d dip (% of taller peak) | Lower / upper FWHM (eV) | Detections |
| --- | --- | ---: | ---: | ---: |
| 200 px | 4 ADU | 7.16 | 0.845 / 0.851 | 531,076 |
| 60 px | Off | 5.23 | 0.796 / 0.839 | 540,004 |
| 60 px | 4 ADU | 5.92 | 0.796 / 0.851 | 549,798 |
| 40 px | Off | 2.90 | 0.735 / 0.833 | 533,295 |
| 40 px | 4 ADU | 4.30 | 0.732 / 0.848 | 549,510 |
| 25 px | 4 ADU | 3.97 | 0.692 / 0.842 | 525,139 |
| Saved PicassoSR | | 3.59 | 0.776 / 0.848 | 547,339 |

Of the settings tested, 60 pixels with the 4 ADU pair test gave the lowest
root-mean-square difference from PicassoSR over 21–28 eV after normalization.
The 40-pixel setting with the pair test brought the dip closer and narrowed
the lower peak by about 0.044 eV relative to PicassoSR. The lower peak had a
width of 0.796 eV at 60 pixels with the pair test either on or off. At 15 and
8 pixels, the total fell to 418,134 and 336,038 detections with the pair test
enabled. Lowering the overlap area sends more small groups through the
60 ADU amplitude cutoff, which can reduce the total count.

The spectra used one-pixel bins, a zero-based detector center of
`(476, 473)`, a 90° counterclockwise rotation, and Hansen–Law inversion with all
four quadrants and no symmetry averaging. The energy scale was
0.00071605727 eV per pixel squared. Each spectrum used its own taller Xe 4d
peak for normalization. The dip is the minimum from 24.0 to 24.7 eV.
FWHM uses a local linear baseline.
