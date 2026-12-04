# Counterflow diffusion flame (paper §4.2) — Hirschfelder-Curtiss

Self-contained package: the OpenFOAM case, its converged solution, the matching
Cantera reference and the script that re-draws the comparison figure.

Model under test: `kineticTheoryHirschfelderCurtiss` (mixture-averaged
coefficients plus the correction velocity, the closure of the paper).
Cantera side: `mixture-averaged`.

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
| transport           | `kineticTheoryHirschfelderCurtiss` (+ `standardKinetic`, janaf) |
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
cd cantera && python3 ref_counterflow_2d.py --transport mixture-averaged
```

Cantera 3.2.0, `gri30.yaml`, `CounterflowDiffusionFlame`, width 0.02 m, both
inlets at |U| = 0.1 m/s and 293 K, 1 atm. Result: mass fluxes
mdot_fuel = 0.066727, mdot_ox = 0.119997 kg m⁻² s⁻¹, T_max = 2069.33 K at
x = 11.016 mm, heat-release peak at x = 10.922 mm, 288 grid points.
Stored in `results/cantera_counterflow2d.npz` (x, T, U, rho, mu, kappa, cp,
Qdot, Y, X, species names).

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
| T_max                      | 2069.3 K   | 2027.4 K   | -2.0 %               |
| T profile                  | —          | —          | rms 24.0 K (1.35 % of the range), max 74.9 K (4.2 %) |
| U_min                      | -0.255 m/s | -0.252 m/s | 1.2 %                |
| U profile                  | —          | —          | rms 0.011 m/s (4.4 % of |U|max) |
| stagnation plane (U = 0)   | -4.26 mm   | -4.20 mm   | 0.06 mm              |
| CH4, N2 (max |dY|)         | —          | —          | 2.1 %, 1.8 %         |
| O2, H2O, CO2 (max |dY|)    | —          | —          | 6.4 %, 6.0 %, 6.6 %  |
| peak OH, H                 | 4.02e-3, 1.09e-4 | 2.74e-3, 4.26e-5 | -32 %, -61 % |
| panel 3, max |dj|          | —          | —          | 14 % of the Cantera peak |

The temperature and the major species overlap to within a few per cent, and
the stagnation plane sits within 0.06 mm of Cantera's.  The radical peaks
(OH, H, CH2O) are 30-75 % low: that is the reaction zone, not the transport
— they are the quantity most sensitive to the chemistry integration.  This
run uses `seulex` at relTol 0.1 to keep the 3200-cell transient affordable;
in the 1D case of the sibling directory (`1D-premixed/`) the same flame at
relTol 1e-4 brings OH within ~10 %.

The two closures are compared with each other in `../README.md`.


## Refinement study: 25 µm axial, `relTol 1e-4`

The 50 µm run above settles by `t = 0.15 s`.  Halving the axial spacing and
tightening the chemistry tolerance to `relTol 1e-4` (12800 cells, 16.5 s per
step on 3 cores) changes both the cost and the transient: the fine case needs
about 0.25 s to settle, not 0.15 s, so a comparison taken at 0.15 s reads the
start-up rather than the solution.  The table below follows the approach; the
last row is the result (12.7 h in total, `End`, no bounding).

| t, s | T rms (of range) | T_max, K (Cantera 2069.3) | U_min, m/s (Cantera -0.255) |
|------|------------------|--------------------------|-----------------------------|
| 0.100 | 72.7 K (4.09 %) | 2027.3 | -0.307 |
| 0.125 | 51.2 K (2.88 %) | 2043.4 | -0.294 |
| 0.150 | 42.0 K (2.36 %) | 2054.1 (-0.73 %) | -0.287 |
| 0.225 | 30.4 K (1.71 %) | 2051.6 (-0.86 %) | -0.263 |
| 0.250 | 28.6 K (1.61 %) | 2049.8 (-0.94 %) | -0.257 |
| 0.275 | 29.3 K (1.65 %) | 2048.4 (-1.01 %) | -0.252 |
| 0.300 | 30.6 K (1.72 %) | 2047.0 (-1.08 %) | -0.247 |

Peaks at 0.3 s: OH -23.6 %, H -49.0 %, CH2O -67.6 %, CO -15.9 %, CO2 -3.8 %,
H2O -4.1 %, O2 -4.0 %, CH4 +3.4 %; flux max |dj| 10.1 % of the Cantera peak.
Compare with the 50 µm run: OH -32 %, H -61 %, CH2O -74 %.

The rms has flattened at 29-31 K (`28.6 -> 29.3 -> 30.6` K over the last
0.1 s) while `T_max` is still creeping down by ~1.4 K per 0.025 s, so the
run is settled to within a residual drift, not to machine quiet.  Where the
drift lives: the largest change between two consecutive writes is
`max |dT| = 39 K` at `x = 12.4 mm` - the air-side tail of the second
heat-release peak - and it decays slowly (45 K between 0.25 and 0.275 s,
39 K between 0.275 and 0.3 s).  With the lateral boundaries at
`y = +-10 mm` instead of the potential-flow far field that Cantera imposes,
this wing keeps adjusting; the inner flame is stable.

The refinement does what it should — the temperature amplitude error falls
from -2.0 % to -1.1 % and the radical deficit roughly halves — and the
strain settles (`U_min` -0.247 vs Cantera -0.255, stagnation plane 0.16 mm
from Cantera's).  What it does not do is drive the profile rms below the
coarse run's 24 K: the fine run plateaus at 29-31 K.  The coarse grid was
not more accurate, it was more damped — its numerical diffusion held the
flame in a slightly wider, cooler shape that happened to sit closer to
Cantera's rms while missing the peak by 2 %.

Only the quoted state ships: `openfoam/` holds `0` and `0.3`,
`openfoam_coarse50/` holds `0` only (its 0.15 field was dropped — rerun the case
for ~45 min to regenerate it).  Every other write (0.1, 0.125, 0.15, 0.225, 0.25,
0.275, 0.325, 0.35) is represented by its numbers in the tables above and by its
three-panel figure in `results/figure_three_panel_t*.png`.  Reproduce the quoted
comparison with `python3 plot_compare.py` (0.3 s by default).

## What panel 3 is not

Panels 1-2 compare the fields. Panel 3 compares the Fickian part of the
diffusive flux, j_k = -rho D_k^mix dY_k/dx, evaluated with each code's own
mixture-averaged coefficient. The full flux of this model also carries the
correction velocity, and for the Maxwell-Stefan pairing it needs the D_ij
matrix; neither is written to disk, so panel 3 is a diagnostic of the
coefficients, not of the flux itself.
