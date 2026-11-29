<p align="center">
  <img src="logo.jpg" width="320" alt="SHOCKr logo">
</p>

# SHOCKr

SHOCKr is a 1D spherical hydrodynamic code to model a wind expanding into an ambient medium. It captures reverse and forward shocks, the contact discontinuity, shock weakening and sound waves.
SHOCKr was written to investigate AGN-driven outflows in galactic haloes, but any kind of spherical wind or ambient medium can be modelled with it.

## What it does

- Finite-volume solver for the Euler equations in spherical symmetry, HLLC Riemann solver, uniform or logarithmic radial grid,
- Wind set at the inner boundary. Alternatively, a reflecting inner boundary with the wind added as a mass, momentum and energy source in the first few cells,
- Passive scalar that tracks wind material,
- Ambient gas: homogeneous, power law, NFW halo in hydrostatic equilibrium, or singular isothermal sphere (SIS) in hydrostatic equilibrium,
- Gravity from a central black hole plus the enclosed mass of the initial profile. The potential is static (no self-gravity),
- Compton cooling and heating by the AGN radiation field, integrated exactly each step, with an optional relativistic correction,
- Shock finder that runs at every output and writes the positions, speeds and pre- and post-shock states of the reverse and forward shocks,
- Supersonic winds supported, subsonic branch is in development.

The following are in `src/` but not used by the default driver. To use them, edit `src/shockr.cpp`.

- Rusanov Riemann solver
- Cartesian 1D grid
- Primordial radiative cooling down to 10<sup>4</sup> K, using the exact integration method of Townsend (2009) and `tables/CoolingTable.txt`
- Linearised Euler equations and a Sod shock tube test

## Equations

SHOCKr solves

```math
\frac{\partial \rho}{\partial t} + \frac{1}{r^2}\frac{\partial}{\partial r}\left(r^2 \rho v\right) = 0
```

```math
\frac{\partial (\rho v)}{\partial t} + \frac{1}{r^2}\frac{\partial}{\partial r}\left[r^2 \left(\rho v^2 + P\right)\right] = \frac{2P}{r} - \rho\,\frac{G\left[M_{\rm BH} + M(r)\right]}{r^2}
```

```math
\frac{\partial E}{\partial t} + \frac{1}{r^2}\frac{\partial}{\partial r}\left[r^2 (E + P)\, v\right] = -\rho v\,\frac{G\left[M_{\rm BH} + M(r)\right]}{r^2}
```

```math
\frac{\partial (\rho X)}{\partial t} + \frac{1}{r^2}\frac{\partial}{\partial r}\left(r^2 \rho X v\right) = 0
```

with $E = P/(\gamma - 1) + \rho v^2/2$ and $X$ the wind fraction. $M(r)$ is the enclosed mass of the initial profile. For NFW and SIS this is the total (dark matter plus gas) mass. For the homogeneous and power-law profiles it is the gas mass. Wind injection, and Compton cooling are applied after the hydro update in each step.

## Build and run

Building requires `g++` with C++17. There are no external libraries.

```
make
./run.run
```

`make DIR=path` puts the build files and the executable in `path`. SHOCKr reads `config.txt` from the directory you run it in. The CFL number is 0.3, set in `src/shockr.cpp`.

## Units

Code units are set by `unitLengthInCgs`, `unitMassInCgs` and `unitVelocityInCgs`. The model `config.txt` uses kpc, M<sub>☉</sub> and km/s. All parameters are in code units except `haloMass` (M<sub>☉</sub>), `agnLuminosity` (erg/s) and `comptonTemperature` (K).

## Parameters

Parameters should be listed in `config.txt`, one `name value` pair per line. Unrecognised names are ignored without a warning, so check your spelling!

### Run, grid and output

| Parameter | Default | Meaning |
|---|---|---|
| `maxTime` | required | End time |
| `outputTimeInterval` | required | Time between outputs |
| `gridMin`, `gridMax` | required | Inner and outer radius of the domain |
| `NumberCells` | required | Number of cells |
| `NumberGhostCells` | required | Number of ghost cells at each boundary |
| `gridSpacing` | `uniform` | `uniform`, or `log` for the same dr/r in every cell |
| `outputFile` | required | Name of the main output file. Other output names derive from it |
| `unitLengthInCgs`, `unitMassInCgs`, `unitVelocityInCgs` | required | Code units |

### Moving mesh

| Parameter | Default | Meaning |
|---|---|---|
| `meshMotion` | 0 | 0 = fixed grid. 1 = cell faces move with the contact speed from the Riemann solver, so no gas crosses them (Lagrangian). Values in between move the faces at that fraction of the contact speed. The inner and outer boundary faces remain fixed |
| `meshSplitWidth` | 2 | A cell wider than this times the initial spacing at its radius is split |
| `meshMergeWidth` | 0.2 | A cell thinner than this times the initial spacing is merged with the neighbour closest to it in wind fraction |

Splitting and merging conserve mass, momentum, energy and the wind tracer exactly. With a fixed inner boundary the wind enters the first cell, which then grows and is split, so cells are added at the inner boundary as the run goes. 

### Wind and boundaries

| Parameter | Default | Meaning |
|---|---|---|
| `windMassRate` | required | Wind mass inflow rate in M<sub>☉</sub>/yr |
| `windVel` | required | Wind speed |
| `windTemperature` | – | Wind temperature in K (μ = 0.6). Give this or `windMach` |
| `windMach` | – | Wind Mach number at `gridMin`. Give this or `windTemperature` |
| `innerBoundary` | `wind` | `wind`: wind enters through the ghost cells. `injection`: reflecting wall at `gridMin`, wind added as a source |
| `injectionCells` | 4 | Number of cells the wind is spread over with `injection`. The injected mass, momentum and energy rates are the same as for the ghost-cell wind |
| `outerBoundary` | `zerogradient` | `zerogradient`, or `fixed` to keep the ghost cells at the initial profile (holds a hydrostatic atmosphere in place) |

### Ambient gas

| Parameter | Default | Meaning |
|---|---|---|
| `gasProfile` | `nfw` | `homogeneous`, `powerlaw`, `nfw` or `sis` |
| `bgDensity`, `bgPressure`, `bgVel` | required for `homogeneous` and `powerlaw` | Density, pressure and velocity of the ambient gas |
| `powerLawExponent` | 0 | ρ ∝ r<sup>−α</sup>. Pressure is uniform (`bgPressure`) |
| `powerLawRadius` | `gridMin` | Radius where ρ = `bgDensity` |
| `haloMass` | required for `nfw` | M<sub>200</sub> in M<sub>☉</sub> |
| `haloConcentration` | required for `nfw` | Halo concentration c<sub>200</sub> |
| `baryonFraction` | required for `nfw` | Gas density is this fraction of the NFW density |
| `redshift` | 0 | Sets ρ<sub>crit</sub>(z) for the NFW halo (H<sub>0</sub> = 70 km/s/Mpc, Ω<sub>m</sub> = 0.3, Ω<sub>Λ</sub> = 0.7) |
| `sisSigma` | 200 | SIS velocity dispersion |
| `gasFraction` | 0.16 | SIS gas fraction |

The NFW and SIS profiles are in hydrostatic equilibrium in the potential of the halo and, if `gravity` is 1, the black hole. For NFW, the pressure is integrated inwards from P = 0 at 1000 r<sub>s</sub>. For SIS, we follows King (2003) with P = 0 at infinity.

### Gravity

| Parameter | Default | Meaning |
|---|---|---|
| `gravity` | 1 | 1 = on, 0 = off |
| `blackHoleMass` | 10<sup>7</sup> | Black hole mass |

### Compton cooling

| Parameter | Default | Meaning |
|---|---|---|
| `comptonCooling` | 0 | 0 = off, 1 = cooling and heating, 2 = cooling only |
| `agnLuminosity` | 0 | AGN luminosity. Must be > 0 if `comptonCooling` is on |
| `comptonTemperature` | 2×10<sup>7</sup> | Compton temperature of the AGN spectrum |
| `comptonRelativistic` | 0 | 1 = include the correction for relativistic electrons |

The gas temperature relaxes to T<sub>C</sub> on the Compton timescale, which scales as r<sup>2</sup>/L. Only the thermal energy changes. See `src/ComptonCooling.h` for the equations.

## Output

Output files are deleted at the start of a run and appended to as it goes. With `outputFile run.txt`:

**`run.txt`**: one block per output, starting with `# time`, then one line per cell with r, ρ, v, P, wind fraction X and cell width.

**`run_energy.txt`**: one line per output with time, contact radius minus `gridMin`, wind kinetic energy, wind thermal energy, ambient kinetic energy, ambient thermal energy. Wind gas is everything inside the outermost cell with X > 0.01.

**`run_shock.txt`**: one line per output, written only when the shock finder finds at least two shocked zones. Columns:

1. time
2. reverse shock radius
3. forward shock radius
4. to 7. radii of the cells sampled upstream and downstream of the reverse shock, and upstream and downstream of the forward shock
8. reverse shock speed
9. forward shock speed (both 0 on the first line)
10. to 17. density and velocity in those four cells, in the same order

**`run_compton.txt`** (only if `comptonCooling` is on): time, net thermal energy radiated, and that energy as a fraction of the wind kinetic energy injected so far.

## Example

The `config.txt` in the repository runs a wind into a homogeneous medium without gravity.

## References

- King A., 2003, ApJ, 596, L27
- Navarro J. F., Frenk C. S., White S. D. M., 1997, ApJ, 490, 493
- Townsend R. H. D., 2009, ApJS, 181, 391

## Author

Tiago Costa, Newcastle University (UK)
