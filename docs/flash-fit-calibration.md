# Estimate a flash-fit calibration from measured frames

A `FlashFit` calibration contains a two-dimensional profile of one flash and
the cutoffs that control the fit. Estimate the profile from isolated flashes.
Choose the cutoffs with known overlaps at the detector settings used for the analysis.

## Select isolated flashes

1. Use measured frames from the same camera gain, detector voltage, exposure,
   and preprocessing as the frames you will centroid.
2. Prefer a low-flux recording. If you use a crowded recording, sample sparse
   regions and several frames across the acquisition.
3. Estimate the scalar background in each frame. Identify connected groups
   above the background plus a trial threshold, in detector intensity units.
4. Extract an odd-sized square patch around each candidate. Include the
   flash tails and a border from which you can estimate the local background.
5. Reject patches that intersect the detector edge, contain saturated pixels,
   or contain a second bright group. Inspect a sample of the remaining patches
   for merged flashes, persistent bright pixels, and clipped tails.

A single above-threshold group can contain overlapping flashes. Use the group
size, the presence of nearby peaks, and the patch shape to check isolation.
Prefer measurements spread across the detector if flash shape depends on position.
If the center contains few isolated flashes, check the profile with a lower-flux
recording that includes the center.

## Estimate a unit-peak profile

For patch $j$, use the median in its outer border to estimate a local background
$b_j$. Keep the corrected pixel values $D_j(p)=I_j(p)-b_j$. Use positive
corrected intensities in the candidate group $G_j$ as weights to estimate
its subpixel center.

$$
w_j(p)=\max(D_j(p),0), \qquad
\hat{\boldsymbol c}_j =
\frac{\sum_{p\in G_j} w_j(p)\,p}{\sum_{p\in G_j} w_j(p)}.
$$

Interpolate each corrected patch so that its estimated center is at the middle
pixel of the patch. If $\boldsymbol m$ is the middle pixel and
$\widetilde D_j$ is the aligned patch, record $A_j=\widetilde D_j(\boldsymbol m)$.
Discard patches with a nonpositive $A_j$. Divide each retained patch by its own
$A_j$ so bright flashes and dim flashes contribute on the same scale.

At each pixel, take the median across the aligned, normalized patches. Clip
negative values to zero and normalize the result to unit peak.

$$
T_0(p)=\max\!\left(0,\operatorname{median}_{j}
              \frac{\widetilde D_j(p)}{A_j}\right),\qquad
T(p)=\frac{T_0(p)}{\max_q T_0(q)}.
$$

Check that the peak is near the center and that the signal approaches the
background at the patch border. Increase the patch size if the border cuts
through the flash tails. Compare horizontal and vertical profiles from
different detector regions before you use one template for the full frame.

Save $T$ and the original $A_j$ values. The amplitudes retain the detector
intensity units and give a measured range for the cutoff sweep. In Julia, pass
the template as `profile[x, y]` with its origin at the middle pixel.

## Estimate the fit cutoffs

Use the measured amplitude distribution and representative detector backgrounds
to build calibration patches. Use dark frames or patches with no visible flashes
to capture the measured noise. Inject measured flash profiles at known positions.
Vary their subpixel positions, amplitudes, and separations. Include patches with
no injected flashes, isolated flashes, pairs with unequal amplitudes, and
crowded regions. Include backgrounds that resemble the bright center.

1. Sweep `min_amplitude` across the measured range of dim flashes. This
   cutoff applies to fitted peak signal above the fitted local background.
2. Sweep `min_separation` across the pair separations you need to resolve.
   Include pairs along different directions and with different intensity ratios.
3. Match each fitted center to at most one injected center within a fixed
   distance tolerance. Count missing centers and extra detections.
4. Compare the count bias, position error, and false detections across
   background and overlap conditions. Choose cutoffs for the intended use.
5. Check the chosen settings on a held-out set of patches. Use a separate
   measured recording when one is available.

The frame `threshold` selects the pixels that belong to a group.
`overlap_area` controls which groups enter the fitter. Estimate those values
under the background correction used for the full run. Use the production
grouping settings when you validate the complete workflow.
To measure the fitter alone, set the overlap cutoff to the minimum group area
so every retained group enters the fitter. Record which test you run.

If you know the detector's saturation level, set `saturation` to that value.
Use the units of the image you pass to HGCM.
To select `passes`, check whether more rounds improve recovery of known overlaps
and record their effect on runtime. The default is three rounds.
The default `subpixels=4` gives quarter-pixel steps. Use known overlaps to check
centroid error, count bias, and runtime if you change the grid.

## Worked estimate on `187p75_ele`

The following values describe one measurement. Estimate them again when the
detector settings or flash shape change.

| Step | Values used |
| --- | --- |
| Sample frames | Every 15th frame in each raw file. |
| Select candidate groups | Pixel intensity above the frame median plus 28 ADU. Group centers between 150 and 340 pixels from the detector center. Group bounding boxes at most 7 pixels on either axis. |
| Select patches | 11 × 11 pixels, centered on the integer midpoint of the bounding box. Require one bright group in the patch and at least three positive group pixels after subtraction. Keep patches with corrected peaks from 80 to 1,200 ADU before alignment. |
| Estimate the local background | Median of the patch pixels whose squared distance from its center is at least 20 pixel². |
| Align and combine | Shift by the intensity-weighted center with cubic interpolation. Divide by the aligned center value. Take the pixelwise median over 2,294 patches, clip at zero, and normalize to unit peak. Set template values below 2.5% of the peak to zero. |

The aligned flash amplitudes had a median of about 79 ADU.
The cutoff sweep tested 20, 30, 40, 50, and 60 ADU at `min_separation=2.0` pixels.
It used 320 simulated patches with amplitudes drawn from the measured flashes.
The patches used a simulated baseline and noise, including a broad background
in the crowded and background-only cases.

The sweep held the minimum separation fixed. It matched detections to injected
flashes within 1.25 pixels. F1 is twice the matched count divided by the sum
of the injected and fitted counts. These results measure recovery under the
injection model.

| Fitter revision | Matches at 50 ADU, out of 640 | Pair matches at 50 ADU, out of 160 | Background-only detections at 50 ADU | F1 at 50 ADU | Highest tested F1 |
| --- | ---: | ---: | ---: | ---: | --- |
| `81df7a4`, before the threshold and edge changes | 361 | 56 | 0 | 0.649 | 0.649 at 50 ADU |
| `652ce1a`, after the threshold and edge changes | 367 | 61 | 12 | 0.611 | 0.628 at 60 ADU |

The same 500 measured frames at 50 ADU yielded 496,298 detections at
`81df7a4` and 539,449 at `652ce1a`. The count increased by 8.7% with the
same measured profile, frame background estimates, and grouping settings.

### Compare the cutoff on measured frames

The original PicassoSR comparison missed a batch. A replay with the
historical backgrounds reproduced the archived total, central count and
every spectral bin exactly when it omitted frames 126–251 (zero-based).
The original localization file was unavailable for direct inspection.
Use the [complete comparison](#validate-the-joint-solver) for central yields.

Keep the profile, 2-pixel separation, and grouping settings fixed. With
fitter revision `652ce1a`, the 60 ADU cutoff brought the central counts and
the low-energy spectrum closer to PicassoSR.

| Method | Total detections | Within 100 px of center | Median at 0.5–3 eV | Xe 4d dip |
| --- | ---: | ---: | ---: | ---: |
| Archived PicassoSR (374 frames inferred) | 397,104 | 124,880 | 28.3% | 20.5% |
| Profile fit, 50 ADU (500 frames) | 539,449 | 203,678 | 77.1% | 21.0% |
| Profile fit, 60 ADU (500 frames) | 496,814 | 167,396 | 54.9% | 20.6% |

All spectra use Hansen–Law inversion with all four quadrants and symmetry
averaging across both axes. The intensity percentages use each spectrum's
taller Xe 4d peak as the reference.

To reproduce the 60 ADU result above, use `early_seed_cutoff=false`.
This applies the amplitude cutoff after refinement, as in `652ce1a`.
In the current default mode, HGCM also tests the cutoff at unmasked seeds.
Repeat the cutoff sweep if you change that mode. The remaining low-energy
excess and limited recovery in the simulated pair cases leave the absolute
center yield uncertain.

```julia
using HGCM

# profile is the measured matrix in x, y order.
flash_fit = FlashFit(profile; min_amplitude=60.0, min_separation=2.0,
                     early_seed_cutoff=false)
settings = Settings(; threshold=28, min_area=2, overlap_area=200, flash_fit)
```

Prepare a new `FlashFit` if you change the template or the fit cutoffs.
Reuse the prepared settings for frames with the same detector settings.

### Compare the pair test with the early seed cutoff

The initial fit and the pair test are independent choices. To measure the
effect of splitting, keep `overlap_method` and the other fit settings fixed
while changing `split_min_rms_gain`. The earlier 60 ADU example uses
`early_seed_cutoff=false`. The comparison below uses `early_seed_cutoff=true`.

Both runs used the default `:profile` fitter on the same 500 frames, with
gradient warm start off and the same 60 ADU amplitude cutoff and 2-pixel
minimum separation. Centroiding timings use frames and scalar backgrounds
already in memory, with four Julia threads and eight labeling strips.

| Pair-test setting | Detections | Median centroiding time | Median signal at 0.5–3 eV |
| --- | ---: | ---: | ---: |
| `split_min_rms_gain=Inf` | 456,202 | 8.4 ms/frame | 36.5% |
| `split_min_rms_gain=4.0` | 516,047 | 25.2 ms/frame | 64.3% |

Both spectra use Hansen–Law inversion with all four quadrants and symmetry
averaging across both axes. Each spectrum uses its own taller Xe 4d peak as the intensity
reference. The extra detections and low-energy signal measure the effect of
the pair test on this run. Use known overlaps to assess its detection accuracy.

See the [`1705_1ms_ele` overlap-area sweep](parameter-selection.md#profile-fitting-on-1705_1ms_ele)
for how the minimum group size affected the Xe 4d doublet with the early seed cutoff.

[Fit equations and implementation](joint-flash-profile-fitting.md)

### Validate the joint solver

At `4d68731`, we compared `:profile` and `:joint_profile` on two complete
recordings. We used the frame median, a 28 ADU threshold, a 2-pixel minimum,
the measured template for each recording, a 60 ADU minimum amplitude,
2-pixel separation and `early_seed_cutoff=true`. The pair test was off
unless marked **+4** (`split_min_rms_gain=4.0`). Gradient warm start was off.

| Method | 187p75_ele hits | Within 100 px | Median at 0.5–3 eV | 1705_1ms_ele Xe 4d widths (eV) | Xe 4d dip on 1705 |
| --- | ---: | ---: | ---: | ---: | ---: |
| PicassoSR | 511,188 | 164,029 | 31.7% | 0.819 / 0.866 | 2.58% |
| Profile | 454,461 | 131,154 | 37.4% | 0.775 / 0.847 | 3.94% |
| Profile +4 | 514,618 | 185,698 | 63.3% | 0.770 / 0.854 | 5.40% |
| Joint | 566,875 | 244,888 | 175.8% | 0.787 / 0.839 | 3.84% |
| Joint +4 | 620,957 | 296,132 | 236.1% | 0.785 / 0.846 | 3.95% |

We used all 500 frames of `187p75_ele` with `overlap_area=200`. A PicassoSR
MLE replay (5-pixel box, minimum net gradient 300) skipped one candidate
that caused division by zero in frame 181. For `1705_1ms_ele` we used all
2,763 frames, `overlap_area=60` and the saved PicassoSR result. We used
four-quadrant Hansen–Law inversion with both axes averaged only for
`187p75_ele`. Widths are at half height above a local linear baseline.
The dip is the minimum from 24 to 24.7 eV. Percentages use the taller
Xe 4d peak of each spectrum.

The original 320-patch injection test used the same measured template to generate
and fit flashes. With `overlap_area=2` and `early_seed_cutoff=false`,
profile +4 matched 464 of 640 flashes (F1 0.697), joint +4 matched 435 (0.674)
and PicassoSR matched 280 (0.570). The paired 95% bootstrap interval for
joint +4 minus profile +4 was −0.062 to +0.016. At the experimental area
thresholds neither HGCM method resolved both flashes in any isolated pair
on these small patches. Test the group size distribution as well as the fit.

In larger simulations with the dense recording settings, we placed flashes
at random within a disk of radius 30 pixels on a flat, noisy background.
Across 40 scenes at 120 flashes each, joint +4 achieved F1 0.533 versus
0.504 for profile +4. At 240 flashes each the ranking reversed (0.430
versus 0.466). In a separate control, a broad Gaussian background without
flashes produced 1,612 false detections in 40 scenes for each HGCM setting.
All came from groups below 200 pixels that bypassed the fitter.

Keep `:profile` as the starting point. The additional joint detections in
the dense center have no independent truth labels. The reference and spatial
joint solvers produced identical positions, areas and per-frame pBASEX spectra
in both recordings. Small fitted weight differences remained. On four threads
the spatial solver took a median 26.6 ms per dense frame through pBASEX
(41.4 ms with +4), above a 10 ms acquisition interval.
