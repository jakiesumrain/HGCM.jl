"""Reference measurement for the saved Andor/PicassoSR setup in VMI Analysis."""
import csv
import importlib
import os
from pathlib import Path
import sys
from time import perf_counter

import h5py
import numpy as np

os.environ["NUMBA_NUM_THREADS"] = "1"
module_name = "vmi_analysis.centroiding.process_andor_vmi_PICASSO_v5_h5_batch"
input_dir, output_dir = map(Path, sys.argv[1:])
sys.argv = [sys.argv[0], "--h5-dir", str(input_dir), "--output-dir", str(output_dir)]
pipeline = importlib.import_module(module_name)
pipeline.CAMERA_BASELINE = 0
pipeline.CAMERA_SENSITIVITY = 1
pipeline.CAMERA_GAIN = 1
pipeline.CAMERA_QE = 0.9
pipeline.FITTING_METHOD = "mle"
pipeline.MLE_METHOD = "sigma"
pipeline.MLE_CONVERGENCE = 0.1
pipeline.MLE_MAX_ITERATIONS = 50
paths = sorted(input_dir.glob("*.h5"))
output_dir.mkdir(parents=True, exist_ok=True)


def measure(raw):
    start = perf_counter()
    corrected = raw.astype(np.float64)
    medians = np.empty(len(corrected))
    for i, frame in enumerate(corrected):
        _, medians[i], _ = pipeline.sigma_clipped_stats(frame, sigma=3.0)
        frame -= medians[i]
    prep_s = perf_counter() - start
    start = perf_counter()
    locs = pipeline._run_picasso_batch(corrected, 5, 300, strict=True)
    detect_s = perf_counter() - start
    counts = np.zeros(len(raw), dtype=np.int64)
    if locs is not None:
        counts = np.bincount(locs["frame"], minlength=len(raw))
    return medians, counts, locs, prep_s, detect_s


warm_start = perf_counter()
with h5py.File(paths[0], "r") as f:
    measure(f["raw/data"][:4])
print(f"Warm-up {perf_counter() - warm_start:.3f} s", flush=True)
global_row = 0
events = []
with (output_dir / "picasso_frames.csv").open("w", newline="") as frame_file, (
    output_dir / "picasso_batches.csv"
).open("w", newline="") as batch_file:
    frame_writer = csv.writer(frame_file)
    batch_writer = csv.writer(batch_file)
    frame_writer.writerow(["file", "row", "timestamp_ns", "background", "count"])
    batch_writer.writerow(["file", "start", "frames", "read_s", "background_s", "detect_s"])
    for path in paths:
        with h5py.File(path, "r") as f:
            data = f["raw/data"]
            meta = f["raw/meta"][:]
            timestamps = meta[:, 3].astype(np.int64) * 1_000_000_000 + meta[:, 4].astype(np.int64)
            for begin in range(0, len(data), 32):
                start = perf_counter()
                raw = data[begin:begin + 32]
                read_s = perf_counter() - start
                medians, counts, locs, prep_s, detect_s = measure(raw)
                end = begin + len(raw)
                batch_writer.writerow([path.name, begin, len(raw), read_s, prep_s, detect_s])
                frame_writer.writerows(
                    zip([path.name] * len(raw), range(begin, end), timestamps[begin:end], medians, counts)
                )
                if locs is not None:
                    arr = locs[["frame", "x", "y"]].to_numpy(dtype=np.float64)
                    arr[:, 0] += global_row
                    events.append(arr)
                global_row += len(raw)
        frame_file.flush()
        batch_file.flush()
        print(f"{path.name}  {global_row}", flush=True)
with h5py.File(output_dir / "picasso_events.h5", "w") as f:
    f["events"] = np.concatenate(events) if events else np.empty((0, 3))
