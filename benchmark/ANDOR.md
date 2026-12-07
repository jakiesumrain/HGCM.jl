# Andor comparison

The input was the 1 ms Andor acquisition `1705_1ms_ele`, with 2,763 UInt16
frames of 1024 × 1024 pixels across 22 files. Both runs processed all frames,
in filename and source-row order, including frames with no detections.

The results below use the original HGCM configuration with gradient splitting.
The follow-up tests cover peak widths, background, and a 17-configuration sweep.
[Andor spectrum and tuning tests](ANDOR_PES.md)

## Original speed and count results

| Measurement | HGCM | PicassoSR |
| --- | ---: | ---: |
| Detections | 2,024,618 | 1,258,772 |
| Mean detections per frame | 732.8 | 455.6 |
| Centroiding time | 5.94 s | 268.08 s |
| Background correction time | 2.33 s | 493.72 s |
| HDF5 frame read time | 47.89 s | 38.97 s |
| Read + background + centroiding | 56.17 s | 800.77 s |
| Frames/s including reads | 49.2 | 3.5 |

HGCM centroiding was **45.1× faster**. With
background correction the speedup was **92.1×**, and
including HDF5 reads it was **14.3×**. HGCM's per-frame
background and centroiding time was 2.9 ms at the median,
4.0 ms at the 95th percentile, and 4.9 ms at the 99th
percentile. The longest measured processing time was 42.8 ms.
The median interval between captured frames was
100.05 ms, or about 10 frames/s.

HGCM returned **+60.8%** detections relative to PicassoSR. On the
same frame, 1,089,199 pairs of detections could be matched one-to-one within
1.5 pixels (86.5% of PicassoSR, 53.8% of HGCM).
We used the largest possible set of pairs on each frame, with each detection
allowed in only one pair. The correlation of per-frame counts was
0.966. The median count difference (HGCM minus PicassoSR)
was +194. The middle 90% of the differences ranged
from -4 to +854
detections per frame. For frames with at most 321 PicassoSR detections,
the median excess was 15. For frames with at least 590 PicassoSR
detections, the median excess was 606.5.

The gradient branch returned 1,094,186 locations.
With gradient splitting disabled and all other HGCM settings unchanged,
one center per connected group gave 1,055,934 detections. Enabling
the gradient branch changed that total by +968,684.
This isolates the effect of splitting in the HGCM implementation. The runs
have no independently labeled electrons, so they cannot tell whether the
additional detections are true electrons or extra peaks inside a single
flash.

Julia 1.11.3 and HDF5.jl 0.17.4 ran HGCM. PicassoSR 0.11.3 used Python
3.13.2 and Astropy 8.0.2. Outputs from the local benchmark are in
`results/`, including the matched per-frame counts and the count plot.

## Original threshold and overlap area

Two frames from each file gave 44 calibration frames. The median estimate of
the background noise was 5.93 ADU, where ADU means camera intensity units. A
30 ADU threshold is about five times that noise. A spot needed at least three
connected pixels above threshold. This helps suppress single bright pixels.

To estimate the size of an isolated flash, the calibration script looked for
components with one peak after Gaussian smoothing (0.9 pixels) and a clear
four-pixel margin around the component's bounding box. Smoothing was used only
to select calibration candidates. Of the 6,896 candidates, 95% occupied 40
pixels or fewer. HGCM used the weighted center for areas below 41 pixels and
searched for peaks from 41 pixels up. It merged gradient candidates within
1.5 pixels inside a component. The same settings were used for all files.
These are candidate flashes identified from the images. A wide single flash or
an unresolved pair can still pass the calibration selection.

## Timing method

The benchmark used one worker per method on an Intel Core i5-7300HQ and
read up to 32 frames at a time. Both methods subtracted the frame median
after 3σ clipping, with up to five passes. Dark correction, flat-field
correction, and the circular mask were off. The comparison script verifies
the source file, row, timestamp, and background for every frame.

PicassoSR used the saved VMI Analysis setup. The box was 5 pixels and the
minimum net gradient was 300. The fit used maximum likelihood with one
Gaussian width, convergence 0.1, and 50 maximum iterations. Camera baseline
was 0, sensitivity and gain were 1, and quantum efficiency was 0.9. The
application removed fits with either fitted width at or below 0.3 pixels.

Both methods warmed up on the first four frames before the timed pass.
The background timer includes any image conversion required by the method.
The centroid timer includes finding spots and computing their positions.
The total reported here adds background correction, centroiding, and HDF5
frame reads. It excludes launch and compilation, writing results, and any
subsequent VMI processing. The measurement reads saved frames and does not
exercise a live camera feed. Package verification and the split-off diagnostic
ran during parts of the PicassoSR pass. Disk cache and system load can affect
these wall-clock rates.

## Reproduce the original benchmark

Run the commands below from the HGCM.jl repository. Use the VMI Analysis
Python environment at commit `2c349fb` for the Python commands. An environment
with the same PicassoSR pipeline also works. Set `INPUT` to the Andor directory.
Set `RESULTS` to a new output directory outside `INPUT`.

```shell
python benchmark/measure_picassosr.py INPUT RESULTS
julia --threads=1 --project=. bin/hgcm.jl INPUT RESULTS/hgcm.h5 --threshold 30 --min-area 3 --overlap-area 41 --labeling stock --warmup
python benchmark/compare.py RESULTS
```

`python benchmark/spot_areas.py INPUT` reproduces the calibration statistics
and uses the threshold selected for this dataset. To repeat the split-off run,
set `--overlap-area 1048577` for these 1024 × 1024 images.
