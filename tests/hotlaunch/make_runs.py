#!/usr/bin/env python3
"""Same Mdot and same total energy flux (kinetic + enthalpy), launched two ways at r_in = 1 pc:
  cold : supersonic, v = v_inf, T = 1e4 K
  hot  : subsonic at M = 0.5, with v^2/2 + c^2/(gamma-1) = v_inf^2/2  (c = v_inf/sqrt(M^2+3), v = M c),
         with each subsonic boundary (riemann, dirichlet, gross)
Edot = 1e44, 1e45 erg/s; v_inf = 3000, 10000 km/s (Mdot = 2 Edot / v_inf^2); n_H = 1, 100 cm^-3 at 1e4 K.
No gravity, no cooling. Grid 1 pc - 1 kpc, 2500 cells, 1 Myr."""
import os, math
MSUN, YR, MP = 1.989e33, 3.15576e7, 1.6726e-24
UNITDENS = 1.989e33 / 3.08567758e21**3
runs = []
for E in [1e44, 1e45]:
    for vinf in [3000., 10000.]:
        mdot = 2 * E / (vinf * 1e5)**2 * YR / MSUN
        for n in [1., 100.]:
            rho = 1.4 * MP * n / UNITDENS
            base = f"""maxTime            0.001023
outputTimeInterval 0.0000256
gridMin            0.001
gridMax            1.0
NumberCells        2500
NumberGhostCells   1
gasProfile         homogeneous
bgDensity          {rho:.6e}
bgPressure         {rho * 137.5:.6e}
bgVel              0.
gravity            0
windMassRate       {mdot:.6e}
innerBoundary      wind
unitLengthInCgs    3.08567758e21
unitMassInCgs      1.989e33
unitVelocityInCgs  1.e5
outputFile         out.txt
"""
            tag = f"logE{math.log10(E):.0f}_v{vinf:05.0f}_logn{math.log10(n):.0f}"
            cases = {"cold": f"windVel            {vinf}\nwindTemperature    1.0e4\n"}
            M = 0.5; c = vinf / math.sqrt(M * M + 3); v = M * c
            for b in ["riemann", "dirichlet", "gross"]:
                cases[f"hot_{b}"] = f"windVel            {v:.4f}\nwindMach           {M}\nsubsonicBoundary   {b}\n"
            for k, extra in cases.items():
                d = os.path.join(tag, k); os.makedirs(d, exist_ok=True)
                open(os.path.join(d, "config.txt"), "w").write(base + extra); runs.append(os.path.abspath(d))
open("runs.txt", "w").write("\n".join(runs) + "\n"); print(len(runs), "runs")
