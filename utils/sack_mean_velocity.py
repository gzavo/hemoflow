#!/usr/bin/env python
"""Volume-averaged velocity magnitude inside an aneurysm sac (pyvista).

For every vtkNNNNNN.vti in the output directory:
  1. crop the grid to the bounding box of the sac surface,
  2. convert the point velocity to cell data (mean of the 8 corners),
  3. keep the cells whose centre is inside the sac surface (computed once: the
     grid does not change between files),
  4. keep the cells with |u| > threshold,
  5. volume-weighted mean of |u| over the remaining cells.

Selecting the sac first and thresholding afterwards is the cheaper order: the
inside test is geometric and time independent, so it is done once and only the
threshold is evaluated per file. Both orders give the same cells.

Usage:
  python sack_mean_velocity.py OUTPUT_DIR SAC.stl [-t 1e-4] [-o sack_velocity.csv] [-s static_data.csv]
Environment: hemoflow.
"""
import argparse
import csv
import glob
import os
import re

import numpy as np
import pyvista as pv


def crop_to_surface(grid, surface):
    """Smallest sub-grid (point extent) that contains the surface bounds."""
    b = np.array(surface.bounds).reshape(3, 2)
    org = np.array(grid.origin)
    sp = np.array(grid.spacing)
    dims = np.array(grid.dimensions)
    lo = np.floor((b[:, 0] - org) / sp).astype(int) - 1
    hi = np.ceil((b[:, 1] - org) / sp).astype(int) + 1
    lo = np.clip(lo, 0, dims - 1)
    hi = np.clip(hi, 0, dims - 1)
    return grid.extract_subset((lo[0], hi[0], lo[1], hi[1], lo[2], hi[2]))


def velocity_name(grid, name):
    if name in grid.point_data:
        return name
    for key in grid.point_data.keys():
        if grid.point_data[key].ndim == 2 and grid.point_data[key].shape[1] == 3:
            return key
    raise KeyError("no 3-component point array in " + str(grid.point_data.keys()))


def inside_mask(cells, surface):
    """Boolean mask of cells whose centre lies inside the closed surface."""
    if surface.n_open_edges:
        raise ValueError(f"sac surface is not closed ({surface.n_open_edges} open edges)")
    centres = pv.PolyData(cells.cell_centers().points)
    sel = centres.select_enclosed_points(surface.triangulate().clean(), tolerance=0.0,
                                         check_surface=False)
    return sel.point_data["SelectedPoints"].astype(bool)


def step_of(path):
    m = re.search(r"(\d+)\.vti$", path)
    return int(m.group(1)) if m else -1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("output_dir", help="directory with vtkNNNNNN.vti files")
    ap.add_argument("sac", help="closed sac surface (.stl/.vtp)")
    ap.add_argument("-t", "--threshold", type=float, default=1e-4, help="keep cells with |u| > threshold")
    ap.add_argument("-f", "--field", default="velocity", help="velocity point-data name")
    ap.add_argument("-o", "--out", default="sack_velocity.csv", help="per-file CSV")
    ap.add_argument("-s", "--static", help="one-row CSV with the time average, column "
                    "ane_0_velocity_vol_avg (for the EasyVVUQ decoders)")
    ap.add_argument("--last-fraction", type=float, default=1.0, help="the time average (--static, printed) uses "
                    "only the last fraction of the files, e.g. 0.3333 for the last of 3 cycles; the per-file CSV keeps all")
    args = ap.parse_args()

    files = sorted(glob.glob(os.path.join(args.output_dir, "*.vti")), key=step_of)
    if not files:
        raise SystemExit("no .vti files in " + args.output_dir)
    surface = pv.read(args.sac).extract_surface(algorithm=None)

    mask = vol = None
    rows = []
    for path in files:
        grid = pv.read(path)
        if mask is None:
            sub0 = crop_to_surface(grid, surface)
            name = velocity_name(grid, args.field)
            mask = inside_mask(sub0.point_data_to_cell_data(), surface)
            vol = np.prod(grid.spacing)
            if not mask.any():
                raise SystemExit("no cell centres inside the sac; check that the coordinates match")
            print(f"{mask.sum()} cells inside the sac, cell volume {vol:g}, "
                  f"sac volume {mask.sum() * vol:g} (surface volume {surface.volume:g})")
        sub = crop_to_surface(grid, surface).point_data_to_cell_data()
        u = np.asarray(sub.cell_data[name])[mask]
        mag = np.linalg.norm(u, axis=1)
        if not np.isfinite(mag).all():
            raise SystemExit(f"{os.path.basename(path)}: non-finite velocity in the sac, the simulation has "
                             "probably become unstable (reduce dt)")
        keep = mag > args.threshold
        n = int(keep.sum())
        mean = float(mag[keep].mean()) if n else 0.0  # uniform cells: volume weights are equal
        rows.append((step_of(path), n, n * vol, mean))
        print(f"{os.path.basename(path)}: {n} cells, mean |u| = {mean:.6g}")

    for p in (args.out, args.static):
        if p and os.path.dirname(p):
            os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["step", "n_cells", "volume", "mean_velocity_magnitude"])
        w.writerows(rows)
    last = rows[len(rows) - max(1, round(len(rows) * args.last_fraction)):]
    mean_all = np.mean([r[3] for r in last])
    if args.static:
        with open(args.static, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["ane_0_velocity_vol_avg"])
            w.writerow([mean_all])
    print(f"time-averaged over {len(last)} of {len(rows)} files: {mean_all:.6g}  -> {args.out}")


if __name__ == "__main__":
    main()
