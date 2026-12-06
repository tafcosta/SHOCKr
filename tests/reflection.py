#!/usr/bin/env python3
"""Reflection coefficient from boundaryTest outputs. After subtracting the eps = 0 run, the incoming pulse
is the largest pressure peak at the probe; the reflected pulse is the largest peak after the incoming one
has passed. R = reflected / incoming (signed): +1 is a wall (velocity fixed), -1 an open end (pressure fixed),
0 no reflection. Also the drift of the eps = 0 background at the first cell (max relative change of Mdot, p).
Usage: reflection.py DIR"""
import sys, glob, os, numpy as np
d = sys.argv[1]
print(f"{'mode':10s} {'M':>4s} {'R':>8s} {'t_in':>7s} {'t_ref':>7s} {'drift Mdot':>11s} {'drift p':>9s}")
for f in sorted(glob.glob(os.path.join(d, "*_e1e-3.txt"))):
    mode = os.path.basename(f).split("_")[0]; M = float(os.path.basename(f).split("_M")[1].split("_")[0])
    try:
        a = np.loadtxt(f); b = np.loadtxt(f.replace("_e1e-3", "_e0"))
    except Exception as e:
        print(f"{mode:10s} {M:4.1f}  failed ({e.__class__.__name__})"); continue
    n = min(len(a), len(b)); a, b = a[:n], b[:n]
    t, dp = a[:, 0], a[:, 1] - b[:, 1]
    if not np.all(np.isfinite(dp)) or np.abs(dp).max() > 1e3:
        print(f"{mode:10s} {M:4.1f}  unstable"); continue
    i1 = np.argmax(np.abs(dp))
    big = np.abs(dp) > 0.1 * abs(dp[i1])
    j = i1
    while j < n - 1 and big[j]: j += 1          # end of the incoming pulse
    tau = t[j] - t[i1]
    late = t > t[j] + 0.5 * tau
    i2 = np.argmax(np.where(late, np.abs(dp), 0)) if late.any() else i1
    R = dp[i2] / dp[i1] if late.any() else np.nan
    drM = np.max(np.abs(b[:, 5] / b[0, 5] - 1)); drp = np.max(np.abs(b[:, 4] / b[0, 4] - 1))
    print(f"{mode:10s} {M:4.1f} {R:8.4f} {t[i1]:7.4f} {t[i2]:7.4f} {drM:11.2e} {drp:9.2e}")
