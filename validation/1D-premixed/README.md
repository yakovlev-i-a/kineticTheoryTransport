# 1D premixed CH₄/air flame — validation of the two diffusion closures

Paper §4.1 (Wang, An & Chan, *Comput. Phys. Commun.* 309 (2025) 109472):
a freely propagating CH₄/air flame at φ = 1, 300 K, 1 atm, GRI-Mech 3.0.

Two directories, one per diffusion closure, named after the model that is
selected in the case's `constant/thermophysicalTransport`:

```
1D-premixed/
├── kineticTheoryHirschfelderCurtiss/   paper Eqs. 6–10, dY form (mixture-averaged)
│   ├── cantera/ref_premixed_1d.py      transport = mixture-averaged
│   ├── openfoam/                       8000 cells, 12.5 µm
│   ├── plot_compare.py                 the three-panel comparison figure
│   └── results/                        cantera_premixed1d.{csv,json,npz} + the figure
└── kineticTheoryMaxwellStefanFourier/  Taylor–Krishna, native OF port
    ├── cantera/ref_premixed_1d.py      transport = multicomponent
    ├── openfoam/                       same mesh, MS model
    ├── plot_compare.py                 the three-panel comparison figure
    └── results/                        cantera_premixed1d_multi.{csv,json,npz} + the figure
```

| folder / dictionary entry | closure | Cantera (`gas.transport_model`) |
|---|---|---|
| `laminar { model kineticTheoryHirschfelderCurtiss; }` | mixture-averaged, with the correction velocity | `mixture-averaged` |
| `laminar { model kineticTheoryMaxwellStefanFourier; }` | Taylor–Krishna generalised Fick | `multicomponent` |

Both are selected inside `openfoam/constant/thermophysicalTransport`; the
library that supplies them is `libkineticTheoryTransport.so`, requested from
the same file and from `system/controlDict`.

The third closure of the repository, `kineticTheoryFickianFourier`, is not
part of this comparison: it is a simplification without the `grad W` term and
without the correction velocity (not mass conserving), and it has no Cantera
counterpart, so it has no folder here.

## Reproducing

Cantera reference (writes into `results/`):

```bash
cd kineticTheoryHirschfelderCurtiss/cantera && python3 ref_premixed_1d.py
cd kineticTheoryMaxwellStefanFourier/cantera && python3 ref_premixed_1d.py
```

The OpenFOAM case, serial (slower) or parallel:

```bash
cd kineticTheoryHirschfelderCurtiss/openfoam && ./Allrun   # blockMesh + checkMesh + foamRun
# or, on 6 cores:
blockMesh && decomposePar && mpirun -np 6 foamRun -parallel && reconstructPar -time 0.001
```

The case needs `libkineticTheoryTransport.so` on the loader path; it is
requested from `system/controlDict` (`libs (...)`), so no `-libs` flag is
needed.  Rebuild the library in the repository root with `wmake libso`.

The comparison figure (needs one written time in `openfoam/` and the
reference in `results/`):

```bash
cd kineticTheoryHirschfelderCurtiss && python3 plot_compare.py
cd kineticTheoryMaxwellStefanFourier && python3 plot_compare.py
```

## Making a variant

The shipped case is `kineticTheoryHirschfelderCurtiss/openfoam/` (8000 cells,
12.5 µm).  Two runs quoted in this README are variants of it, and both are made
from a copy, not from a generator:

* **Fickian control, 25 µm** — copy the case, set
  `laminar { model kineticTheoryFickianFourier; }` in
  `constant/thermophysicalTransport`, halve the axial cell count in
  `system/blockMeshDict` (`hex (0 1 2 3 4 5 6 7) (4000 1 1)`), halve the
  entries of `0/T`, `0/U` and every `0/<species>`, and set `relTol 0.1`.
  It drifts at the same rate as the Hirschfelder–Curtiss case, which is the
  argument that the flame-speed error is not the closure's.
* **2 ms extension** — same case, only `endTime 2e-3; writeInterval 5e-4;` in
  `system/controlDict`.  This is the run the flame speed is measured on.

Keep `--uin`-equivalents consistent: the inlet velocity in `0/U` must equal the
laminar flame speed of the matching Cantera reference (0.380942 m/s
mixture-averaged, 0.383290 m/s multicomponent), otherwise the mapped initial
field relaxes for the first millisecond and the apparent flame drift is
relaxation, not propagation.  That is what produced a wrong $-7.6\,\%$ in an
earlier revision of this work.

The flame-speed measurement: take two written times, locate the isotherms and
the heat-release peak in each, and divide the displacement by the time interval
(the numbers in *Results* come from such a comparison, $Δx/Δt$ over
$1\text{-}2$ ms, $S_u = U_{in} - \Delta x/\Delta t$).

## What the figure shows

1. temperature and CH₄/O₂/H₂O/CO₂ mass fractions,
2. OH, H₂, H, CH₂O, CH₃ on a log scale,
3. `j_k = -ρ D_k^mix ∂Y_k/∂x` for the major species, each code with **its
   own** mixture-averaged coefficient.

Panel 3 is the Fickian part of the flux.  For the Maxwell–Stefan case the
true flux also contains the off-diagonal terms; those need the `D_ij` matrix
and are not reconstructible from the written fields — the panel compares
"coefficient × gradient", not the full model flux.

## Results

| | Hirschfelder–Curtiss | Maxwell–Stefan |
|---|---|---|
| Cantera `S_u`, m/s | 0.38094 | 0.38329 |
| Cantera `T_ad`, K | 2231.82 | 2231.88 |
| Cantera points | 229 | 228 |
| OpenFOAM `T` rms | 0.19 % of range | 0.10 % of range |
| species rms (major) | 0.17–0.51 % | 0.11–0.17 % |
| `max |Δj|` in panel 3 | 7 % of the Cantera peak | 5 % of the Cantera peak |
| median `D_k^mix` OF/Cantera | 99.8–99.9 % | 99.8–99.9 % |

The multicomponent reference burns 0.6 % faster than the mixture-averaged
one — that is the physical content of the closure, and OpenFOAM reproduces
each reference to 0.1–0.2 % in temperature.

## Caveats

* **Mesh.**  4.1 at 25 µm gives `S_u = 0.352 m/s` (-7.6 %), at 12.5 µm
  0.368 (-3.4 %), at 6.25 µm 0.3809 (converged).  The figures here are the
  12.5 µm runs, where the residual deviation is still visible.
* **Cantera's own grid.**  The reference is adaptive; the same flame at four
  adaptive levels gives `S_u` = 0.3926 → 0.3760 m/s, i.e. the reference
  itself is only converged to about ±1 %.  Differences below ~1 % are not
  resolvable against it.
* **Flame speed from a short window.**  The closed 0.1 m domain rings
  acoustically (the heat-release peak oscillates ±25 µm with a ~1.5 ms
  period), so a 0.5 ms window reports a spurious drift of either sign; the
  net displacement over 2.5 ms is 0 ± 10 µm.
* **Different snapshot times.**  `averaged` is compared at t = 1 ms,
  `full` at t = 3 ms (that is how the two runs were written).  Both are past
  the transient.

The summary of both cases, the correction-velocity instability and the
limitations are in `../README.md`.
