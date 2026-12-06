#!/usr/bin/env python3
"""Hot subsonic launch against cold supersonic launch at the same Mdot and total energy flux.
For each case, at the last snapshot with the forward shock inside 0.9 kpc (at most 1 Myr):
  Edot_in : energy put on the grid so far / (Edot t), from the change in total energy (no cooling, no gravity)
  Mdot_in : mass flux at the first cell / set value, time-averaged over the run
  R_cd    : contact radius (wind fraction >= 0.5); R_fs: forward shock (outermost cell with rho > 1.05 rho_amb)
  p_sw    : radial momentum of swept-up ambient gas, relative to the cold launch
  M(r)    : Mach number of the free wind at 2 and 5 pc, at 0.1 Myr"""
import glob, os, numpy as np
U = 977.79; KPC = 3.08567758e21; UD = 1.989e33 / KPC**3; G = 5 / 3
def read(f):
    S = []; t = None; rows = []
    for line in open(f):
        if line.startswith("#"):
            if rows: S.append((t, np.array(rows)))
            t = float(line[1:]); rows = []
        elif line.strip(): rows.append([float(x) for x in line.split()])
    if rows: S.append((t, np.array(rows)))
    return S
def etot(a):
    r, rho, v, p = a[:, 0], a[:, 1], a[:, 2], a[:, 3]
    dr = r[2] - r[1]; dV = 4 * np.pi * r**2 * dr
    m = r >= r[1] - 1e-12
    return np.sum(((0.5 * rho * v**2 + p / (G - 1)) * dV)[m])
for tag in sorted(glob.glob("logE*")):
    E = float("1e" + tag.split("logE")[1][:2]); res = {}
    for case in ["cold", "hot_riemann", "hot_dirichlet", "hot_gross"]:
        f = os.path.join(tag, case, "out.txt")
        if not os.path.exists(f) or "All done" not in open(os.path.join(tag, case, "log.txt")).read():
            res[case] = None; continue
        S = read(f); a0 = S[0][1]; rhoa = a0[-1, 1]
        mdot_set = float([l.split()[1] for l in open(os.path.join(tag, case, "config.txt")) if l.startswith("windMassRate")][0])
        k = len(S) - 1
        while k > 1:
            a = S[k][1]; fs = np.where(a[:, 1] > 1.05 * rhoa)[0]
            if len(fs) and a[fs[-1], 0] < 0.9: break
            k -= 1
        t, a = S[k]; r = a[:, 0]; dr = r[2] - r[1]
        Ein = (etot(a) - etot(a0)) * UD * KPC**3 * 1e10 / (E * t * KPC / 1e5)
        md = np.mean([4 * np.pi * s[1][1, 0]**2 * s[1][1, 1] * s[1][1, 2] / U * 1e-6 for s in S[1:k + 1]]) / mdot_set
        X = a[:, 4]; Rcd = r[np.where(X >= 0.5)[0][-1]]
        fs = np.where(a[:, 1] > 1.05 * rhoa)[0]; Rfs = r[fs[-1]]
        amb = (X < 0.5) & (r <= Rfs)
        psw = np.sum((4 * np.pi * r**2 * dr * a[:, 1] * a[:, 2])[amb])
        j = min(range(len(S)), key=lambda q: abs(S[q][0] * U - 0.1)); b = S[j][1]
        mach = lambda rr: (lambda i: abs(b[i, 2]) / np.sqrt(G * b[i, 3] / b[i, 1]))(np.argmin(abs(b[:, 0] - rr)))
        res[case] = dict(t=t * U, Ein=Ein, md=md, Rcd=Rcd * 1e3, Rfs=Rfs * 1e3, psw=psw, M2=mach(0.002), M5=mach(0.005))
    if "cold" not in res: continue
    print(tag)
    for case, x in res.items():
        if x is None:
            print(f"   {case:14s} crashed (negative pressure at the first cells)"); continue
        print(f"   {case:14s} t={x['t']:.2f} Myr  E_in/Edot t={x['Ein']:.2f}  Mdot/set={x['md']:.2f}  R_cd={x['Rcd']:6.1f} pc  R_fs={x['Rfs']:6.1f} pc"
              f"  p_swept/cold={x['psw'] / res['cold']['psw']:.2f}  Mach(2 pc)={x['M2']:.2f} Mach(5 pc)={x['M5']:.2f}")
