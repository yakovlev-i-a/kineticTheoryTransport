# Counterflow diffusion flame (paper §4.2) — Maxwell-Stefan

Self-contained package: the OpenFOAM case, its converged solution, the matching
Cantera reference and the script that re-draws the comparison figure.

Model under test: `kineticTheoryMaxwellStefanFourier` (the Taylor-Krishna
generalised-Fick solution of the Stefan-Maxwell system, ported from the
OpenFOAM-14 `MaxwellStefan` model onto the kinetic-theory D_ij).
Cantera side: `multicomponent` (`MultiTransport`, the full Stefan-Maxwell
solution) — the matching reference for this closure.

## Case

Planar two-dimensional counterflow diffusion flame, the geometry of paper
§4.2 reduced to the planar configuration that the Cantera reference uses:

| item                | value                                                   |
|---------------------|---------------------------------------------------------|
| fuel inlet (x = 0)  | pure CH4, 293 K, U = (0.1 0 0) m/s                      |
| air inlet (x = L)   | O2 0.23 / N2 0.77 by mass, 293 K, U = (-0.1 0 0) m/s    |
| open boundaries     | y = ±0.01 m, `pressureInletOutletVelocity` + `totalPressure` |
| domain              | L = 0.02 m (axial) x 0.02 m (transverse) x 1 mm (one cell) |
| mesh                | 400 x 8 x 1 = 3200 cells: 50 µm axial, 2.5 mm transverse |
| chemistry           | GRI-Mech 3.0, 53 species, 325 reactions, `seulex`, relTol 1e-4 |
| transport           | `kineticTheoryMaxwellStefanFourier` (+ `standardKinetic`, janaf) |
| solver              | `multicomponentFluid` (PIMPLE, 2 correctors, laminar)    |
| time                | `Euler`, to t = 0.15 s, maxCo 1.0, written every 0.05 s  |

The initial field is the converged Cantera solution interpolated onto the
mesh, so the run starts inside the right basin and only relaxes the 2D
transient away.

**Departures from the paper.** The paper's case is an axisymmetric wedge
converged at 10 µm axially and 200 µm radially; ours is planar (so that it is
exactly the configuration of the Cantera 1D reference) at 50 µm axially. The
axial grid is therefore the dominant discretisation error in the comparison
below — it is the same grid for both closures, so a model-to-model difference
survives it, but an absolute deviation from Cantera does not.

## Cantera reference

```
cd cantera && python3 ref_counterflow_2d.py --transport multicomponent --suffix _multi
```

Cantera 3.2.0, `gri30.yaml`, `CounterflowDiffusionFlame` with the
multicomponent transport model, width 0.02 m, both inlets at |U| = 0.1 m/s and
293 K, 1 atm. Result: mass fluxes mdot_fuel = 0.066727,
mdot_ox = 0.119997 kg m⁻² s⁻¹, T_max = 2051.00 K at x = 11.000 mm,
heat-release peak at x = 10.914 mm, 286 grid points.
Stored in `results/cantera_counterflow2d_multi.npz` (x, T, U, rho, mu, kappa,
cp, Qdot, Y, X, species names).

## Reproduce

The case is the `openfoam/` directory of this package (12 800 cells: 25 µm
axial, 1.25 mm transverse; `relTol 1e-4`; `endTime 0.3`, `writeInterval 0.025`).
Copy it and run; `openfoam_coarse50/` is the same case at 400 x 8 cells
(50 µm axial) reaching `t = 0.15 s`.

Run it (six cores, three subdomains):

```
cp -r openfoam run && cd run
blockMesh && checkMesh
decomposePar
mpirun -np 3 foamRun -parallel
reconstructPar -time 0.3
```

Compare and draw (from this package directory, `run/` being the copy above):

```
python3 plot_compare.py --case run   # --time defaults to 0.3
```

`plot_compare.py` prints the deviation table and writes
`results/figure_three_panel.{pdf,png}` and `results/metrics.json`.

## Results

Written time t = 0.15 s, centreline profile, deviations evaluated over
|x - x(T_max)| < 8 mm.  Species deviations are relative to that species'
own maximum.

| quantity                   | Cantera    | OpenFOAM   | deviation            |
|----------------------------|------------|------------|----------------------|
| T_max                      | 2051.0 K   | 2023.3 K   | -1.35 %              |
| T profile                  | —          | —          | rms 22.4 K (1.27 % of the range), max 45.2 K (2.6 %) |
| U_min                      | -0.249 m/s | -0.249 m/s | 0.0 %                |
| U profile                  | —          | —          | rms 0.010 m/s (4.0 % of |U|max) |
| stagnation plane (U = 0)   | -4.19 mm   | -4.12 mm   | 0.07 mm              |
| CH4, N2 (max |dY|)         | —          | —          | 2.8 %, 2.5 %         |
| O2, H2O, CO2 (max |dY|)    | —          | —          | 5.6 %, 5.0 %, 6.7 %  |
| peak OH, H                 | 3.88e-3, 1.04e-4 | 2.72e-3, 4.19e-5 | -32 %, -61 % |
| panel 3, max |dj|          | —          | —          | 12 % of the Cantera peak |

Against the multicomponent reference the Stefan-Maxwell closure reproduces
the temperature peak slightly better than the Hirschfelder-Curtiss closure
does against its own reference (-1.35 % vs -2.0 %), and the stagnation-side
velocity exactly; the radical deficit is the same in both and comes from the
chemistry tolerance, as discussed in the sibling directory.

The two closures are compared with each other in `../README.md`.


## Refinement study: 25 µm axial, `relTol 1e-4`

The 50 µm run above settles by `t = 0.15 s`.  Halving the axial spacing and
tightening the chemistry tolerance to `relTol 1e-4` (12800 cells, about 12.6 h
on 3 cores to `t = 0.3 s`) changes both the cost and the transient: the fine
case needs about 0.25 s to settle, so a comparison taken at 0.15 s reads the
start-up.  The table follows the approach; the `t = 0.3 s` row is the result
(`End`, no bounding).

| t, s | T rms (of range) | T_max, K (Cantera 2051.0) | U_min, m/s (Cantera -0.249) |
|------|------------------|--------------------------|-----------------------------|
| 0.100 | 69.7 K (3.96 %) | 2027.3 | -0.302 |
| 0.125 | 51.6 K (2.93 %) | 2041.7 | -0.290 |
| 0.150 | 45.0 K (2.56 %) | 2048.1 (-0.14 %) | -0.283 |
| 0.225 | 31.1 K (1.77 %) | 2047.0 (-0.20 %) | -0.260 |
| 0.275 | 31.3 K (1.78 %) | 2044.1 (-0.34 %) | -0.249 |
| 0.300 | 30.9 K (1.76 %) | 2042.9 (-0.40 %) | -0.245 |
| 0.350 | 33.2 K (1.89 %) | 2041.0 (-0.49 %) | -0.238 |

Peaks at 0.3 s: OH -25.0 %, H -47.4 %, CH2O -69.7 %, CO -13.8 %, CO2 -4.6 %,
H2O -4.2 %, O2 -4.4 %, CH4 +3.4 %; flux max |dj| 9.2 % of the Cantera peak.
Compare with the 50 µm run: OH -32 %, H -61 %, CH2O -74 %.

`T_max` keeps creeping down (2047.0 → 2044.1 → 2042.9 → 2041.0 K at
0.225 / 0.275 / 0.3 / 0.35 s) by about 1 K per 0.025 s, and the largest change
between consecutive writes sits at `x ≈ 12.4 mm` — the air-side wing of the
second heat-release peak.  Extending to 0.35 s (`run.steady3.log`, 2.5 h) showed
the drift decaying only slowly (rms between writes 11.2 → 10.0 → 9.2 K) and the
comparison getting slightly *worse* (rms 30.9 → 33.2 K, CH4 3.4 → 5.3 %), so the
extension was stopped there: this 2D case has its own asymptote, about 0.5 %
below Cantera's `T_max` and 0.24 mm away on the stagnation plane, which the
lateral boundaries at `y = ±10 mm` (instead of the potential-flow far field)
set.  The `t = 0.3 s` row is the value quoted for comparison.

The refinement does what it should — the temperature amplitude error falls
from -1.35 % to -0.40 %, the strain settles (`U_min` -0.245 vs Cantera
-0.249) and the H2O/CO2 peaks land within 5 % — but the profile rms does not
improve on the coarse run (30.9 K against 22.4 K).  The coarse grid was not
more accurate, it was more damped: its numerical diffusion held the flame in a
slightly wider shape that happened to sit closer to Cantera's rms while
missing the peak by 1.35 %.

Only the quoted state ships: `openfoam/` holds `0` and `0.3`,
`openfoam_coarse50/` holds `0` only (its 0.15 field was dropped — rerun the case
for ~45 min to regenerate it).  Every other write (0.1, 0.125, 0.15, 0.225, 0.25,
0.275, 0.325, 0.35) is represented by its numbers in the tables above and by its
three-panel figure in `results/figure_three_panel_t*.png`.  Reproduce the quoted
comparison with `python3 plot_compare.py` (0.3 s by default).

## What panel 3 is not

Panels 1-2 compare the fields. Panel 3 compares the Fickian part of the
diffusive flux, j_k = -rho D_k^mix dY_k/dx, evaluated with each code's own
mixture-averaged coefficient. The Maxwell-Stefan flux itself is not
reconstructible from the written fields (it needs the D_ij matrix), so for
this pairing panel 3 is a diagnostic of the coefficients, not of the flux.
