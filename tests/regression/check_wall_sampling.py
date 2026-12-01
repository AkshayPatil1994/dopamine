#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 DOPAMINE contributors
# SPDX-License-Identifier: AGPL-3.0-only
"""Check a wall shear sample file against the stats CSV, the wall model and a restarted run (exit 77 without netCDF4)."""
import csv
import sys

try:
    import netCDF4
    import numpy as np
except ImportError:
    print("SKIP: python netCDF4/numpy not available")
    sys.exit(77)

full, restarted, stats = sys.argv[1:4]
fail = 0


def check(name, value, tol):
    global fail
    ok = value <= tol
    fail += not ok
    print(f"{'ok  ' if ok else 'FAIL'} {name}: {value:.3e} (tol {tol:g})")


with netCDF4.Dataset(full) as a, netCDF4.Dataset(restarted) as b:
    area = np.array(a["area"][:])
    tw = np.array(a["tau_w"][-1])
    tp = np.array(a["tau_proxy"][-1])
    mag = np.sqrt((tw**2).sum(1))
    tauw_area = (mag * area).sum() / area.sum()
    with open(stats) as f:
        rows = list(csv.DictReader(f))
    tauw_csv = float(rows[-1]["tauw_mean"])
    # The wall-model stress is what the solver applies, so its patch average is the stats tauw_mean.
    check("tau_w area mean vs stats tauw_mean", abs(tauw_area - tauw_csv) / tauw_csv, 1e-9)
    # Reichardt proxy at the first-cell height reproduces the wall model up to the RK stage lag.
    check("tau_proxy vs tau_w (median rel)", float(np.median(np.sqrt(((tp - tw)**2).sum(1)) / mag)), 1e-2)
    check("avg_weight = time span", abs(float(a["avg_weight"][:]) - (float(a["avg_t_end"][:]) - float(a["avg_t_start"][:]))), 1e-12)
    for v in ("time", "tau_w", "tau_proxy", "tau_w_mean", "tau_w_sqmean", "tau_w_mag_mean", "tau_proxy_mean",
              "avg_weight", "avg_t_start", "avg_t_end", "avg_n_samples"):
        x, y = np.array(a[v][:], dtype=float), np.array(b[v][:], dtype=float)
        if x.shape != y.shape:
            check(f"restart {v} shape", 1.0, 0.0)
            continue
        check(f"restart {v}", float(np.abs(x - y).max() / max(np.abs(x).max(), 1e-300)), 1e-12)

sys.exit(1 if fail else 0)
