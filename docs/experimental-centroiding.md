# Experimental centroiding options

HGCM offers adaptive-width fitting and central background recovery as
independent opt-ins. Compare each with the fixed-profile baseline on the
same frames. See the [validation procedure](parameter-selection.md#evaluate-the-experimental-options)
and [live workflow support](live-processing.md#experimental-options-during-acquisition).

## Experimental adaptive-width fit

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
In a [three-flash example](parameter-selection.md#three-flashes-in-one-group),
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

## Recover flashes near the detector center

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

### Check for missing or displaced flashes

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

### How much can the spectrum change?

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
