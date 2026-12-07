# Andor spectrum and tuning tests

These tests use the same 2,763 Andor frames as the original benchmark.
The selected HGCM configuration uses a 28 ADU threshold and a two-pixel
minimum group size. An ADU is a camera intensity unit. This configuration
turns off gradient splitting, so each retained group of connected pixels gets one
intensity-weighted center. [Original speed and count benchmark](ANDOR.md)

The larger `1105_1_ele` acquisition has a separate comparison using a
per-pixel dark map. [1105_1_ele option tests](ANDOR_1105_1_ELE.md)

## How we made and measured the spectra

A photoelectron spectrum (PES) shows intensity by electron energy.
We placed the detected positions in 1024 × 1024 histograms with one count per
detection and one-pixel bins. We used the detector positions directly. The earlier
circularized image used adjusted positions to correct ring shapes.

PyAbel used detector center X = 476 and Y = 473. It rotated each histogram 90°
counterclockwise and ran the Hansen–Law inverse Abel transform on all four
quadrants. This transform recovers a cross section of the electron distribution
from its camera projection. The symmetry setting was `none`.
The original HGCM and PicassoSR archives also include angular terms through
order 4. The tuning sweep used the spectrum.

The spectra share 472 samples on the squared detector radius, or r², axis.
The energy calibration factor was unset, so the units are pixel².
The two strongest peaks in the doublet occurred at about 32,730 and 35,311
pixel² in both original spectra. A doublet is a pair of nearby peaks.

We divided each spectrum by its own taller peak height. This made that peak
100% in each spectrum and kept the off-peak signal visible. Full width at
half maximum (FWHM) measures how wide a peak is at half its height above
the local baseline.

We estimated the baseline from two sidebands. A sideband is a range next
to the peaks. The ranges were 24,000–29,500 and 38,000–41,500 pixel².
We drew a line through the median position and intensity in each range.
We subtracted this line and interpolated the half-height crossings between
adjacent samples.

## What changed when we turned off splitting

| Configuration | Lower peak FWHM (pixel²) | Upper peak FWHM (pixel²) | Dip between peaks | Near-center signal | Detections |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original HGCM, 30 ADU and three pixels minimum | 1,438 | 1,407 | 27.2% | 27.0% | 2,024,618 |
| Same HGCM configuration with splitting off | 1,216 | 1,177 | 4.4% | 8.8% | 1,055,934 |
| Tuned HGCM, 28 ADU and two pixels minimum, splitting off | 1,186 | 1,186 | 5.0% | 10.1% | 1,217,691 |
| PicassoSR | 1,139 | 1,204 | 2.6% | 9.8% | 1,258,772 |

The dip is the minimum between 33,400 and 34,400 pixel². Near-center signal
is the median from 500 to 4,500 pixel². Both values are percentages of the
taller peak. The dip includes signal from the tails of both peaks.

On the original spectra, PicassoSR gave narrower peaks by 20.8% and 14.5%.
Joint Gaussian and Voigt fits gave the same ordering. These fits model the
two peaks together. A Voigt peak model allows broader tails than a Gaussian.

The local sideband median was 2.8% for original HGCM, 5.4% for tuned HGCM,
and 4.4% for PicassoSR. In the far sideband from 55,000 to 80,000 pixel²,
the original HGCM and PicassoSR medians were 1.0% and 1.5%, respectively.
The background comparison depends on the range you measure.

Turning off splitting brought the widths much closer to PicassoSR and
reduced the dip. The tuned configuration recovered 161,757 detections
relative to the first split-off test. It returned 3.3% fewer detections
than PicassoSR. Its lower peak reached 63.4% of the taller peak. The
PicassoSR value was 70.8%.

## How we chose the configuration

We tested 17 configurations. The threshold is the minimum intensity above
the camera background. The overlap area is the group size at which HGCM
starts to search for multiple peaks. The merge radius is the distance within
which nearby peak estimates can combine inside one group.

| Splitting configuration | Threshold (ADU) | Minimum group (pixels) | Overlap area (pixels) | Merge radius (pixels) |
| --- | --- | ---: | --- | ---: |
| Off | 24, 26, 28, 30, 32, 35, 40 | 3 | Off | |
| Off | 24, 26 | 4 | Off | |
| Off | 28 | 2 | Off | |
| Original | 30 | 3 | 41 | 1.5 |
| On | 28 | 3 | 85 | 3.5 |
| On | 30 | 3 | 75, 100, 150, 200 | 3.5 |
| On | 30 | 3 | 100 | 4.5 |

We ranked the configurations by the mean absolute percentage difference
from the two PicassoSR widths. The first ranking used odd-positioned files
in filename order, with positions starting at 1. A 40 ADU threshold with
splitting off ranked first for width on those files. It returned 30.5%
fewer detections than PicassoSR across the full dataset.

We chose 28 ADU and a two-pixel minimum with splitting off after comparing
widths, detection counts, and near-center signal. Its mean width difference
was 3.0% on odd-positioned files and 3.5% on even-positioned files.
The original HGCM difference was 18.0% on the even files.
Both groups come from the same acquisition.

The tuned widths were 4.2% higher for the lower peak and 1.5% lower for
the upper peak than the PicassoSR widths. The experiment provides no
independent labels for the electrons. These measurements show agreement
with the PicassoSR spectrum on this acquisition.

## Speed of the tuned run

The standalone Julia command ran with one worker. It processed 48.4 frames/s
including disk reads. Centroiding finds the center of each flash.
Background subtraction and centroiding took about 4.4 ms or less for 95% of frames
and 10.4 ms or less for 99% of frames.

The median time between captured frames was 100.05 ms, or about 10 frames/s.
The benchmark used saved frames. Timing covered frame reads, background
subtraction, and centroiding after warm-up. A live camera session has its
own timing.

## Replay on the Andor frames

Make the original PicassoSR and HGCM detection files first.
[Original benchmark commands](ANDOR.md#reproduce-the-original-benchmark)

Set `INPUT` to the Andor folder and `RESULTS` to the output folder.
Run these commands from the standalone HGCM.jl repository. An overlap area
of 1,048,577 is larger than the total number of pixels in a 1024 × 1024 frame.
This turns off splitting for these frames.

```shell
julia --threads=1 --project=. bin/hgcm.jl INPUT RESULTS/hgcm_split_off.h5 --threshold 30 --min-area 3 --overlap-area 1048577 --labeling stock --warmup
julia --threads=1 --project=. bin/hgcm.jl INPUT RESULTS/hgcm_tuned.h5 --threshold 28 --min-area 2 --overlap-area 1048577 --labeling stock --warmup
```

Run the Python examples in the VMI Analysis environment used for PicassoSR.
Replace `RESULTS` in the script with your output folder. Save the histogram
with rows for detector y and columns for detector x.

```python
from pathlib import Path

import h5py
import numpy as np

root = Path("RESULTS")


def save_histogram(name, x, y):
    counts, _, _ = np.histogram2d(y, x, bins=(1024, 1024), range=((0, 1024), (0, 1024)))
    if counts.sum() != len(x):
        raise ValueError("Some detections fall outside the detector histogram.")
    np.save(root / name, counts.astype(np.uint32))


for name in ("hgcm", "hgcm_split_off", "hgcm_tuned"):
    with h5py.File(root / f"{name}.h5", "r") as f:
        save_histogram(f"{name}_histogram.npy", f["events/x"][:], f["events/y"][:])

with h5py.File(root / "picasso_events.h5", "r") as f:
    events = f["events"][:]
    save_histogram("picassosr_histogram.npy", events[:, 1], events[:, 2])
```

Run PyAbel through the VMI Analysis command. Each image takes the same
center, rotation, and resolution. Replace `RESULTS` with your output path.

```shell
python -m vmi_analysis.pes --image RESULTS/hgcm_histogram.npy 476 473 90 1 --image RESULTS/picassosr_histogram.npy 476 473 90 1 --image RESULTS/hgcm_split_off_histogram.npy 476 473 90 1 --image RESULTS/hgcm_tuned_histogram.npy 476 473 90 1 --abel-method hansenlaw --beta-order 4 --quadrants ur,ul,ll,lr --symmetry-axis none --output RESULTS/andor_pes.npz
```

Read `r2_0` and `y_0` for the first image in the archive. The suffix increases
for each image in command order. To normalize a spectrum, divide `y_i` by
its maximum in 34,500–36,500 pixel².

## Files from the local tests

The local results live under `results/`. Git ignores that directory.

| File | Contents |
| --- | --- |
| `results/pes/hgcm_pes.csv` | Original HGCM spectrum |
| `results/picassosr-pes/picassosr_pes.csv` | PicassoSR spectrum for the same comparison |
| `results/pes-resolution/resolution_comparison.md` | Original width tests and off-peak measurements |
| `results/tuning/split_off_normalized.png` | First comparison with splitting off |
| `results/tuning/sweep_results.csv` | All 17 configurations with widths, counts, and timing |
| `results/tuning/normalized_tuning_comparison.png` | Normalized spectra with the tuned configuration |
| `results/tuning/selected_preset.json` | Chosen configuration and confirmed timing |
| `results/tuning/tuned_events.h5` | Detections from the tuned run |
