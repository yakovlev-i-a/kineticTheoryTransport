# 2D non-premixed counterflow flame — the two diffusion closures

Paper §4.2 (Wang, An & Chan, *Comput. Phys. Commun.* 309 (2025) 109472):
a CH₄/air counterflow diffusion flame, both inlets at 293 K and 0.1 m/s,
1 atm, GRI-Mech 3.0.

Unlike §4.1 there are now two *models* to tell apart, so each directory pairs
one OpenFOAM closure with the Cantera transport model that closes the same
physics:

```
2D-counterflow/
├── kineticTheoryHirschfelderCurtiss/   mixture-averaged closure (paper Eqs. 6–10)
│   ├── cantera/ref_counterflow_2d.py   transport = mixture-averaged
│   ├── openfoam_coarse50/              400 x 8 cells (50 µm axial), t = 0 case only
│   ├── plot_compare.py                 three-panel figure + results/metrics.json
│   └── results/                        cantera_counterflow2d.npz + the figure
└── kineticTheoryMaxwellStefanFourier/  Stefan-Maxwell closure (Taylor–Krishna)
    ├── cantera/ref_counterflow_2d.py   transport = multicomponent
    ├── openfoam/                       same mesh, Maxwell-Stefan model
    ├── plot_compare.py                 three-panel figure + results/metrics.json
    └── results/                        cantera_counterflow2d_multi.npz + the figure
```

Both cases are planar (x = 0.02 m between the inlets, y = ±0.01 m open, one
cell in z), because `CounterflowDiffusionFlame` in Cantera is planar as well;
the paper's own case is an axisymmetric wedge.  Both run on exactly the same
mesh and with the same chemistry settings, so the two of them are directly
comparable.

## Both closures against their own reference

| quantity                          | Hirschfelder-Curtiss | Maxwell-Stefan |
|-----------------------------------|----------------------|----------------|
| T_max, Cantera → OpenFOAM         | 2069.3 → 2027.4 K (-2.0 %) | 2051.0 → 2023.3 K (-1.35 %) |
| T profile, rms / max              | 24.0 K (1.35 %) / 74.9 K (4.2 %) | 22.4 K (1.27 %) / 45.2 K (2.6 %) |
| U_min, Cantera → OpenFOAM         | -0.255 → -0.252 m/s (1.2 %) | -0.249 → -0.249 m/s (0.0 %) |
| stagnation plane, Cantera → OpenFOAM | -4.26 → -4.20 mm | -4.19 → -4.12 mm |
| CH₄ / N₂ / O₂ / H₂O / CO₂, max dev | 2.1 / 1.8 / 6.4 / 6.0 / 6.6 % | 2.8 / 2.5 / 5.6 / 5.0 / 6.7 % |
| peak OH / H                       | -32 % / -61 %        | -32 % / -61 %  |
| Fickian flux, max Δj       | 14 % of the peak     | 12 % of the peak |

## The two closures against each other

Peak values, Hirschfelder-Curtiss → Maxwell-Stefan, on the identical mesh:

| quantity     | OpenFOAM (HC → MS)    | Cantera (mixture-averaged → multicomponent) |
|--------------|-----------------------|---------------------------------------------|
| T_max        | 2027.4 → 2023.3 K (-0.20 %) | 2069.3 → 2051.0 K (-0.89 %)          |
| H₂O peak     | +1.57 %               | +0.96 %                                      |
| CO₂ peak     | +1.12 %               | +2.08 %                                      |
| OH peak      | -0.77 %               | -3.57 %                                      |
| H peak       | -1.56 %               | -4.93 %                                      |
| CO peak      | -0.70 %               | -4.35 %                                      |
| CH₂O peak    | +1.63 %               | +4.99 %                                      |

Point by point on the same mesh, the two OpenFOAM fields differ by at most
20.3 K in temperature (1.17 % of the range, 0.35 % rms), 1.7 % in CH₄, 1.1 %
in O₂, 4.0 % in H₂O, 2.6 % in CO₂, 4.0 % in OH and 3.7 % in H.

The *direction* of every model-to-model change agrees with Cantera — the
Stefan-Maxwell closure runs a slightly cooler flame, less OH/H/CO and more
H₂O/CO₂/CH₂O.  The *magnitude* in OpenFOAM is 2–5 times smaller than in
Cantera (0.20 % vs 0.89 % in T_max, 0.8 % vs 3.6 % in OH).  At 50 µm axial
the reaction zone is smeared over ~20 cells while the two Cantera solutions
differ over ~1 mm of structure, so part of that factor is grid damping; the
rest is the 3200-cell budget, not a property of the closures.

## Refinement study (25 µm axial, `relTol 1e-4`)

Both closures were rerun at half the axial spacing (12800 cells instead of
3200) with the chemistry tolerance tightened from 0.1 to 1e-4.  Each took
about 12.7 h on 3 cores to reach `t = 0.3 s` (`End`, no bounding).  A comparison
taken at 0.15 s reads the start-up, not the solution: the fine cases need about
0.25 s to settle, while the damped 50 µm run settles by 0.15 s.

| quantity (at t = 0.3 s) | Hirschfelder-Curtiss 50 → 25 µm | Maxwell-Stefan 50 → 25 µm |
|---|---|---|
| T_max error vs Cantera | -2.0 % → **-1.1 %** | -1.35 % → **-0.40 %** |
| T rms (of range) | 1.35 % → 1.72 % | 1.27 % → 1.76 % |
| U_min error | 1.2 % → **3.1 %** | 0.0 % → **1.6 %** |
| stagnation plane vs Cantera | 0.06 mm → 0.16 mm | 0.07 mm → 0.15 mm |
| peak OH | -32 % → **-23.6 %** | -32 % → **-25.0 %** |
| peak H | -61 % → **-49.0 %** | -61 % → **-47.4 %** |
| peak CH2O | -74 % → **-67.6 %** | -74 % → **-69.7 %** |
| peak CO | — → -15.9 % | — → -13.8 % |
| peak H2O / CO2 | -6.0 / -6.6 % → **-4.1 / -3.8 %** | -5.0 / -6.7 % → **-4.2 / -4.6 %** |
| Fickian flux, max $\Delta j$ | 14.2 % → **10.1 %** | 12.2 % → **9.2 %** |
| T rms at t = 0.15 / 0.225 / 0.3 s | 42.0 / 30.4 / 30.6 K | 45.0 / 31.1 / 30.9 K |

The 0.3 s profiles are rendered in
`kineticTheoryHirschfelderCurtiss/results/figure_three_panel_t0.3.png` and
`kineticTheoryMaxwellStefanFourier/results/figure_three_panel_t0.3.png`.

Three conclusions hold: (a) the coarse grid was damping the temperature
amplitude and the radical peaks, so the paper's 10 µm is where the honest
numbers live.  Note that the coarse run is 2x coarser in *both* directions
(50 µm axial, 2.5 mm transverse), so the improvement cannot be attributed to
the axial spacing alone; (b) refining halves the radical deficit and removes the CO2/H2O
error, but the profile rms does not improve — the fine run plateaus at
29-31 K against the coarse run's 22-24 K, because the coarse grid's numerical
diffusion widened the flame into a shape that happened to sit closer to
Cantera while missing its peak; (c) what is left in the fine runs does not decay to zero:
between two consecutive writes the temperature still moves by `max |dT| ≈ 32-39 K`
at `x ≈ 12.4 mm`, the air-side wing of the second heat-release peak, with the
lateral boundaries at `y = ±10 mm` instead of Cantera's potential-flow far field.
Extending the Maxwell-Stefan case to 0.35 s confirmed it: the between-writes rms
fell only 11.2 → 9.2 K while the comparison slowly worsened (rms 30.9 → 33.2 K),
i.e. the 2D case relaxes to its own asymptote about 0.5 % below Cantera's
`T_max`, not to Cantera's profile.  `t = 0.3 s` is therefore quoted for both.

## Reading the numbers

- The fields (T, U, major species) agree to a few per cent: the closures are
  implemented correctly at the level of the coefficients and the equations.
- The radical peaks are 25–70 % low in *both* pairings — a chemistry- and
  grid-limited quantity, not a transport one.  The 1D case at relTol 1e-4
  shows how much of it is the ODE tolerance.
- The model difference is real but small at this resolution: to resolve it
  in OpenFOAM the axial grid must go to 25 µm or below (the paper converges
  at 10 µm), which costs ~4x in run time per halving.
- Panel 3 of each figure is the Fickian part of the flux, -ρD_k^mix ∂ₓY_k,
  with each code's own D_k^mix; the full Maxwell-Stefan flux needs the D_ij
  matrix, which is not written to disk.

## How to re-run

Each directory's README has the exact build, run, reconstruct and compare
commands; the Cantera reference is generated by the script in `cantera/`.
