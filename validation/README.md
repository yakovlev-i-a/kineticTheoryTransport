# Validation of the kinetic-theory transport models

Reproduction of two cases of

> Wang, An, Chan, *An OpenFOAM solver incorporating detailed transport model
> for reacting flow simulations*, Comput. Phys. Commun. **309** (2025) 109472,
> §4.1 (one-dimensional premixed flame) and §4.2 (two-dimensional
> non-premixed counterflow flame).

The question is not whether the paper's solver can be re-run, but whether **this
repository's multicomponent diffusion closure reproduces the flame structure an
independent solver (Cantera 3.2) predicts for the same chemistry and the same
boundary conditions**.

## Layout

```
validation/
├── 1D-premixed/                        paper §4.1, 12.5 µm, 8000 cells
│   ├── README.md                       method, results of both closures, caveats
│   ├── kineticTheoryHirschfelderCurtiss/   paper Eqs. 6-10 (mixture-averaged)
│   │   ├── openfoam/                   the case (0/ + t = 0.001 s)
│   │   ├── cantera/ref_premixed_1d.py  generates the reference below
│   │   ├── results/                    cantera_premixed1d.{npz,json,csv} + figure
│   │   ├── plot_compare.py             three-panel comparison figure
│   │   └── README.md
│   └── kineticTheoryMaxwellStefanFourier/  Taylor-Krishna (multicomponent)
│       └── ... same structure, reference `cantera_premixed1d_multi`
├── 1D-premixed/h2-air-soret/           Soret (thermal-diffusion) validation
│   ├── cantera/                        multicomponent, Soret off/on references
│   ├── openfoam-off/  openfoam-soret/  matched pair: only `thermalDiffusion` differs
│   ├── build_cases.py  run_remote.sh  postprocess.py
│   └── README.md
└── 2D-counterflow/                     paper §4.2, 25 µm, 12800 cells
    ├── README.md                       both closures against Cantera and each other
    ├── kineticTheoryHirschfelderCurtiss/
    │   ├── openfoam/                   the case (0/ + t = 0.3 s, 25 µm, relTol 1e-4)
    │   ├── openfoam_coarse50/          the 50 µm case (dictionaries only)
    │   ├── cantera/ref_counterflow_2d.py
    │   ├── results/                    cantera_counterflow2d.npz + figures + metrics
    │   ├── plot_compare.py
    │   └── README.md
    └── kineticTheoryMaxwellStefanFourier/
        └── ... same structure, reference `cantera_counterflow2d_multi`
```

Every package is self-contained: its own case, its own Cantera reference, its
own comparison script and its own figures. The library is selected inside
`openfoam/constant/thermophysicalTransport` and requested from
`openfoam/system/controlDict` (`libs`), so `foamRun` needs no `-libs` flag.

## Headline results

| case | closure | Cantera model | temperature | flame speed / peak |
|---|---|---|---|---|
| §4.1, 12.5 µm | Hirschfelder–Curtiss | mixture-averaged | rms 0.19 % of range | $\Delta S_u = -3.4 \%$ |
| §4.1, 12.5 µm | Maxwell–Stefan | multicomponent | rms 0.10 % of range | reproduced to 0.1–0.2 % |
| §4.2, 25 µm, $t=0.3$ s | Hirschfelder–Curtiss | mixture-averaged | rms 30.6 K (1.72 %), $T_{max}$ $-1.1 \%$ | radicals $-24 \dots -68 \%$ |
| §4.2, 25 µm, $t=0.3$ s | Maxwell–Stefan | multicomponent | rms 30.9 K (1.76 %), $T_{max}$ $-0.40 \%$ | radicals $-25 \dots -70 \%$ |
| H2/air, 12.5 µm | Maxwell–Stefan, anchored pair | multicomponent | $\Delta S = 0.192$ m/s | $\Delta S/S_L = 7.98 \%$ vs Cantera $8.16 \%$ |

Interpretation, in one paragraph each:

* **§4.1 profiles are right, the flame speed is not.** Both closures reproduce
  the Cantera temperature and major-species profiles to 0.1–0.2 % of range, and
  the mixture-averaged coefficients agree with `gas.mix_diff_coeffs` to
  99.75–99.93 %. The $-3.4 \%$ in $S_u$ is identical for the Fickian control and
  therefore belongs to the case, not to the diffusion model: 12.5 µm cells,
  `limitedLinear` convection, `seulex` with `relTol 1e-4`, a fixed-inflow 1D
  domain. Tightening `relTol` from 0.1 to 1e-4 alone moves $S_u$ by 2 p.p.
* **§4.2 is limited by the grid, not by the closure.** At 50 µm axial the
  temperature peak is 2 % low and H is 61 % low; at 25 µm those become 1 % and
  49 %. The paper's converged 10 µm is where the honest numbers live.
* **The radical deficit is structural.** OH, H and CH$_2$O stay 25–70 % below
  Cantera at every resolution and every time — the coarse grid only hid part of
  it.
* **The Soret case is measured differentially.** `h2-air-soret/` runs the
  H2/air flame twice, each anchored at its own Cantera flame speed
  (2.297220 / 2.109708 m/s), once with `thermalDiffusion` off and once on. The
  difference of the two measured flame speeds is $\Delta S = 0.192$ m/s
  ($7.98\%$ of $S_L$), against Cantera's multicomponent Soret effect of
  $0.1875$ m/s ($8.16\%$) — agreement to 3 %. The absolute $S_L$ offset between
  OpenFOAM and Cantera (~5 %, common to both flames) is cancelled in the
  difference, and the pointwise $D_i^T$ was checked separately against
  `thermal_diff_coeffs` to within 2 % over 300–2380 K.

## Finding: the correction velocity is not robust

`kineticTheoryHirschfelderCurtiss` diverges in the 2D counterflow when the
outlet species condition is the textbook `inletOutlet`. The correction velocity
$V_c$ is assembled from `fvc::grad(Y[k])` and `fvc::grad(Wm)` *including the
patch values*, and `inletOutlet` imposes `inletValue` wherever the flow turns
back into the domain. A patch composition that jumps away from the adjacent cell
value therefore produces a large boundary `snGrad`, a large `phiVc`, and —
because `phiVc` enters the species equation as an implicit convective flux with
no limiter — an exponential growth in the cells where the inlet jet meets the
open boundary:

```
t = 4e-6   |U|max 0.26        (flame zone)
t = 8e-6   |U|max 1.79        (open-boundary cell)
t = 1.2e-5 |U|max 13.8
t = 2e-5   |U|max 2.3e8       -> SIGFPE
```

The same case with `kineticTheoryFickianFourier` (no correction velocity) runs to
completion, and the same case with `kineticTheoryHirschfelderCurtiss` and
`zeroGradient` outlets runs to completion — so this is a defect of the closure's
boundary treatment, not of the mesh or of the case. The author's own reference
case (`refs/`, `counterFlowFlame2D_wedge/0/CH4`) has the `inletOutlet` block
commented out with `zeroGradient` active, i.e. they hit the same thing.

## Reproducing a comparison

Inside any package:

```bash
cp -r openfoam run && cd run
blockMesh && checkMesh
decomposePar                 # system/decomposeParDict: 3 subdomains
mpirun -np 3 foamRun -parallel
reconstructPar -time 0.3     # 1D packages: -time 0.001 / 0.003
cd .. && python3 plot_compare.py --time 0.3
```

`plot_compare.py` writes `results/figure_three_panel.{png,pdf}` and
`results/metrics.json`. The temperature/velocity reference comes from
`results/cantera_*.npz`, which `cantera/ref_*.py` regenerates (Cantera 3.2,
`transport_model = mixture-averaged` for the Hirschfelder–Curtiss packages and
`multicomponent` for the Maxwell–Stefan ones).

## Limitations

* **Grid.** §4.2 is at 25 µm axially against the paper's 10 µm; the refinement
  trend is monotone, so a 10 µm run would close more of the amplitude gap, at
  the cost of roughly eight times the 12.7 h a 25 µm run takes.
* **Transverse boundaries.** The sides sit at $y = \pm 10$ mm
  (`pressureInletOutletVelocity`) instead of Cantera's potential-flow far field,
  which leaves a slow drift of the air-side wing (~32 K per 0.025 s at
  $x \approx 12.4$ mm) and puts the asymptote about 0.5 % below Cantera's
  $T_{max}$.
* **Radicals.** OH, H and CH$_2$O remain 25–70 % below the reference; this is
  not explained by the transport model or by the grid and is left open.
* **What is not compared.** The paper also compared $\mu$, $\kappa$ and $c_p$;
  the cases write T, U, p, Qdot and the 53 mass fractions only.
