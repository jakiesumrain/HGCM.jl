# HGCM option tests on 1105_1_ele

## Which settings to use

- **Baseline for photoelectron spectra (PES).** Use the GUI dark correction,
  `threshold=28`, `min_area=2`, and `overlap_area=1_048_577`. This gives one
  intensity-weighted center per retained group on 1024 × 1024 frames. The
  detection total was 1.25% above the saved PicassoSR total on the sample.
- **Global splitting with a preserved Xe 4d doublet.** Keep the same threshold
  and minimum area, and use `merge_radius=1.5`. The tested overlap areas from
  500 to 6,400 pixels all preserved the doublet. Use 6,400 pixels if the goal
  also includes keeping the low-energy intensity near the PicassoSR level.
  This setting applies the same area rule across the detector.
- **Splitting small central overlaps.** The prototype lets groups with 41–55
  connected pixels split when their entire above-threshold footprint lies
  within 65 pixels of X = 475, Y = 473. All other retained groups get one
  weighted center. The CLI applies a global minimum overlap area and
  has no options for the region or the maximum splitting area.

Use the Julia API for per-pixel correction in floating point. Subtract the
dark map in the same `image[x, y]` orientation as the frame, then pass the
corrected image and `background=0.0` to
[`centroid!`](../README.md#use-from-julia). The stock CLI reads UInt16 frames
and supports sigma clipping or a zero scalar background. `--background none`
selects the zero scalar background.

## Sample and comparison

The acquisition has 120,000 frames across 953 files. The comparison uses one
random frame from each consecutive block of 100 in filename and source-row
order, with seed 110501 and NumPy's `default_rng`. The saved PicassoSR results
contain 525,394 detections on the selected 1,200 frames.

We recovered the dark map by subtracting the GUI's saved corrected tuning
image from its raw frame. The tuning snapshot and the saved localization
table contained the same 494 positions for that frame. The GUI configuration
used a five-pixel box, a minimum net gradient of 350, and dark subtraction.
Flat-field correction and the circular mask were disabled. We held the HGCM
threshold, minimum area, and merge radius fixed during the overlap sweep.

Positions were matched one-to-one within 1.5 pixels on the same frame. This is
the comparison radius. The separate `merge_radius` controls candidate merging
inside HGCM. The acquisition has no independent electron labels.

## Global and regional results

| Setting | Detections | PicassoSR positions matched | Lower / upper 4d FWHM (eV) | Dip | Low-energy signal |
| --- | ---: | ---: | ---: | ---: | ---: |
| Splitting off | 531,963 | 70.7% | 0.90 / 0.98 | 6.1% | 6.9% |
| Global, 41 px | 1,213,249 | 94.5% | 1.19 / 1.17 | 21.6% | 81.6% |
| Global, 100 px | 880,746 | 82.4% | 0.97 / 1.00 | 10.4% | 111.3% |
| Global, 200 px | 761,412 | 77.7% | 0.94 / 0.99 | 6.7% | 111.3% |
| Global, 500 px | 698,770 | 75.6% | 0.90 / 0.98 | 6.1% | 88.4% |
| Global, 1,600 px | 654,622 | 74.2% | 0.90 / 0.98 | 6.1% | 66.4% |
| Global, 6,400 px | 550,455 | 71.2% | 0.90 / 0.98 | 6.1% | 14.9% |
| Center only, 41–55 px | 553,108 | 71.2% | 0.90 / 0.98 | 6.1% | 16.8% |
| Center only, 41 px and up | 752,682 | 77.6% | 0.90 / 0.98 | 6.1% | 121.7% |
| PicassoSR | 525,394 | — | 0.94 / 0.89 | 13.0% | 19.1% |

We used one-pixel histogram bins, the saved GUI center (X = 475, Y = 473), a
90° counterclockwise rotation, and Hansen–Law inversion with all four
quadrants and no symmetry axis. The energy scale was 0.00071650804 eV per
pixel². Each spectrum was divided by its own taller Xe 4d peak. The dip is
the minimum from 24.0 to 24.7 eV. The low-energy signal is the median from
0.5 to 3.0 eV. Full width at half maximum (FWHM) uses interpolated crossings
above a baseline connecting the median energy and intensity of each
sideband (20.5–21.75 and 26.9–28.2 eV).

Across 21–28 eV, the normalized spectra at the tested cutoffs of 500 pixels
and higher coincided with the split-off spectrum. At 6,400 pixels, splitting
added 18,492 detections and increased the overall match rate by 0.5 percentage
points. The central prototype added 2,914 matches to PicassoSR positions within
65 pixels of the center, raising the match rate there from 36.7% to 39.8%.
The region rule acts on the spot footprint. Interpolation can place a
subpixel position just outside the region.

## Why the overlap area matters

With splitting off, the median connected spot covered 18 pixels and the 95th
percentile was 65 pixels. The 41-pixel rule made 12.6% of the retained groups
eligible for splitting. All 20 groups that reached 6,400 pixels included the
detector center and accounted for the added detections at that setting. The
frames show broad connected patches with many bright lobes.

The low-energy increase and the loss of doublet resolution came from
different regions. Substituting the split-on histogram counts inside 65 pixels
raised the low-energy signal, with the doublet widths and dip preserved. Using
split-on counts only from 160 to 220 pixels reproduced the broadened doublet
and elevated dip of the full 41-pixel run. This histogram test locates the
spectral changes. During centroiding, the center-only prototype checks the
footprint of each intact group before applying gradient splitting.
