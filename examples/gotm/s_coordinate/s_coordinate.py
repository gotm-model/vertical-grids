"""The GOTM example of vertical_grids: a 100 m column on 30 s-coordinate layers.

    python s_coordinate.py --gotm EXE [--update]

Runs GOTM here, checks that its layers are those of vertical_grids.s_fractions (to the
single precision of the output), compares a few numbers with reference.json (--update writes
them) and draws s_coordinate.png: the temperature on the layers over the four days.
"""
import argparse
import json
import subprocess
import sys
from pathlib import Path

import netCDF4
import numpy as np

import vertical_grids

HERE = Path(__file__).resolve().parent


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--gotm", default="gotm", help="the GOTM executable")
    p.add_argument("--update", action="store_true", help="write reference.json")
    p.add_argument("--no-figure", action="store_true")
    args = p.parse_args()
    proc = subprocess.run([args.gotm], cwd=HERE, capture_output=True, text=True)
    if proc.returncode != 0:
        sys.exit(proc.stdout[-2000:] + proc.stderr[-2000:])
    with netCDF4.Dataset(HERE / "s_coordinate.nc") as nc:
        h = np.asarray(nc["h"][:], dtype=float).reshape(nc["h"].shape[0], -1)
        z = np.asarray(nc["z"][:], dtype=float).reshape(h.shape)
        temp = np.asarray(nc["temp"][:], dtype=float).reshape(h.shape)
        hours = np.asarray(nc["time"][:], dtype=float) / 3600.0
    f = vertical_grids.s_fractions(30, 100.0, 10.0, 5.0, 1.0)
    np.testing.assert_array_equal(h[0], (f * 100.0).astype(np.float32))
    zi = np.concatenate([[-100.0], np.cumsum(h[-1]) - 100.0])
    mixed = np.nonzero(temp[-1] < temp[-1, -1] - 0.01)[0]
    results = {
        "h_surface": round(float(h[0, -1]), 4),
        "h_bottom": round(float(h[0, 0]), 4),
        "sst_end": round(float(temp[-1, -1]), 4),
        "mixed_layer_depth_end": round(float(-zi[mixed[-1] + 1]) if mixed.size else 100.0, 3),
    }
    ref = HERE / "reference.json"
    if args.update:
        ref.write_text(json.dumps({"comment": "s_coordinate.py --update", "results": results}, indent=1) + "\n")
    else:
        expected = json.loads(ref.read_text())["results"]
        bad = {k: (v, expected.get(k)) for k, v in results.items()
               if expected.get(k) is None or abs(v - expected[k]) > 1e-3 * max(1.0, abs(expected[k]))}
        if bad:
            sys.exit(f"differs from reference.json: {bad}")
    print("ok:", results)
    if not args.no_figure:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(7, 4))
        tt = np.repeat(hours[:, None], z.shape[1], axis=1)
        pc = ax.pcolormesh(tt, z, temp, shading="nearest", cmap="viridis")
        for k in range(z.shape[1]):
            ax.plot(hours, z[:, k], color="w", lw=0.3, alpha=0.6)
        fig.colorbar(pc, ax=ax, label="temperature (°C)")
        ax.set_xlabel("time (hours)")
        ax.set_ylabel("z (m)")
        ax.set_title("30 s-coordinate layers (hc 10 m, θs 5, θb 1): cooling and wind", fontsize="medium")
        fig.tight_layout()
        fig.savefig(HERE / "s_coordinate.png", dpi=150)


if __name__ == "__main__":
    main()

# SPDX-FileCopyrightText: 2026 Bolding & Bruggeman ApS
# SPDX-License-Identifier: EUPL-1.2
