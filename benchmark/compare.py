"""Verify matching frame identities and summarize the two centroiding runs."""
import csv
import json
from pathlib import Path
import sys

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
from scipy.sparse.csgraph import maximum_bipartite_matching
from scipy.spatial import cKDTree

folder = Path(sys.argv[1])
with (folder / "picasso_frames.csv").open(newline="") as f:
    picasso_frames = list(csv.DictReader(f))
with (folder / "picasso_batches.csv").open(newline="") as f:
    picasso_batches = list(csv.DictReader(f))

p_count = np.array([int(frame["count"]) for frame in picasso_frames])
p_bg = np.array([float(frame["background"]) for frame in picasso_frames])
p_ids = [
    (frame["file"], int(frame["row"]), int(frame["timestamp_ns"])) for frame in picasso_frames
]
with h5py.File(folder / "hgcm.h5") as f:
    files = f["files"].asstr()[:]
    h_ids = list(zip(files[f["frames/file_index"][:]], f["frames/source_row"][:], f["frames/timestamp_ns"][:]))
    h_bg = f["frames/background"][:]
    h_count = f["frames/count"][:]
    frame_times = f["frames/background_s"][:] + f["frames/detect_s"][:]
    h_timing = dict(
        read_s=float(f["batches/read_s"][:].sum()),
        background_s=float(f["frames/background_s"][:].sum()),
        detect_s=float(f["frames/detect_s"][:].sum()),
    )
    h_positions = np.column_stack([f["events/x"][:], f["events/y"][:]])
    h_rows = f["events/frame"][:]
    methods = f["events/method"][:]
assert h_ids == p_ids, "Frame identity or order differs"
assert np.array_equal(h_bg, p_bg), f"Background differs on {np.count_nonzero(h_bg != p_bg)} frames"

with h5py.File(folder / "picasso_events.h5") as f:
    p_events = f["events"][:]
p_rows = p_events[:, 0].astype(np.int64)
assert np.array_equal(h_count, np.bincount(h_rows, minlength=len(h_ids)))
assert np.array_equal(p_count, np.bincount(p_rows, minlength=len(h_ids)))
p_order = np.argsort(p_rows, kind="stable")
p_positions = p_events[p_order, 1:]
assert np.all(np.diff(h_rows) >= 0)

radius = 1.5
h_end, p_end = np.cumsum(h_count), np.cumsum(p_count)
h_start, p_start = np.r_[0, h_end[:-1]], np.r_[0, p_end[:-1]]
matched = np.zeros(len(h_ids), dtype=int)
for i, (hs, he, ps, pe) in enumerate(zip(h_start, h_end, p_start, p_end)):
    if he == hs or pe == ps:
        continue
    first, second = cKDTree(h_positions[hs:he]), cKDTree(p_positions[ps:pe])
    pairs = first.sparse_distance_matrix(second, radius, output_type="coo_matrix").tocsr()
    matched[i] = np.count_nonzero(maximum_bipartite_matching(pairs) >= 0)

delta = h_count - p_count
with (folder / "andor_counts.csv").open("w", newline="") as f:
    rows = csv.writer(f)
    rows.writerow(["file", "row", "timestamp_ns", "background_adu", "hgcm", "picassosr", "matched_at_1_5_px"])
    rows.writerows((*ids, bg, hgcm, picasso, shared) for ids, bg, hgcm, picasso, shared
                   in zip(h_ids, h_bg, h_count, p_count, matched))

p_timing = {
    field: sum(float(row[field]) for row in picasso_batches)
    for field in ("read_s", "background_s", "detect_s")
}
timestamps = np.array([item[2] for item in h_ids], dtype=np.int64)
results = dict(
    frames=len(h_ids),
    files=len(set(files)),
    matched_backgrounds=len(h_ids),
    median_frame_interval_ms=float(np.median(np.diff(timestamps)) / 1e6),
    average_acquisition_fps=float((len(h_ids) - 1) * 1e9 / (timestamps[-1] - timestamps[0])),
    moment_detections=int(np.count_nonzero(methods == 0)),
    gradient_detections=int(np.count_nonzero(methods == 1)),
    hgcm_total=int(h_count.sum()),
    picassosr_total=int(p_count.sum()),
    matched_within_1_5_px=int(matched.sum()),
    mean_delta=float(delta.mean()),
    median_delta=float(np.median(delta)),
    delta_percentiles=np.percentile(delta, [5, 95]).tolist(),
    correlation=float(np.corrcoef(h_count, p_count)[0, 1]),
    hgcm_frame_processing_ms=np.percentile(frame_times * 1e3, [50, 95, 99, 100]).tolist(),
    hgcm_timing=h_timing,
    picassosr_timing=p_timing,
)
(folder / "summary.json").write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
print(json.dumps(results, indent=2))

fig, (ax, hist) = plt.subplots(1, 2, figsize=(9.5, 4.4), layout="constrained")
p_max, h_max = int(p_count.max()), int(h_count.max())
density = ax.hist2d(
    p_count, h_count, bins=64, range=((-0.5, p_max + 0.5), (-0.5, h_max + 0.5)),
    norm=LogNorm(), cmap="viridis", cmin=1,
)
last_equal = min(p_max, h_max)
ax.plot([0, last_equal], [0, last_equal], color="#747474", linestyle="--", linewidth=1,
        label="Equal counts")
ax.legend(loc="upper left")
ax.set(xlabel="PicassoSR detections per frame", ylabel="HGCM detections per frame",
       title="Counts on the same Andor frames")
fig.colorbar(density[3], ax=ax, label="Frames per bin", shrink=0.85)
hist.hist(delta, bins=65, color="#246c90")
hist.axvline(0, color="#747474", linestyle="--", linewidth=1)
hist.set(xlabel="HGCM minus PicassoSR detections per frame", ylabel="Frames",
         title="Count difference")
fig.savefig(folder / "andor_counts.png", dpi=170)
