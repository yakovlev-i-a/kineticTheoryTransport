# H2/air premixed flame — Soret (thermal-diffusion) validation

Validates the thermal-diffusion term

$$\mathbf{j}_i^{Th} = -D_i^T\,\frac{\nabla T}{T}, \qquad [D_i^T] = \mathrm{kg\,m^{-1}s^{-1}}$$

of `kineticTheoryMaxwellStefanFourier`. The coefficients $D_i^T$ are computed
inside the library from the multicomponent Chapman–Enskog theory (Dixon–Lewis,
Kee et al. 2003 Eq. 12.126) — nothing is read from the dictionary.

**Why H2/air**: the Soret effect on the laminar flame speed is $\approx -8\%$
for H2/air against $\approx -1.7\%$ for CH4/air, and the effect is carried mainly
by the light species ($\mathrm{H_2}$, H), so the test is dominated by the
correctness of $D_i^T$ rather than by the base diffusion closure.

## Design — an anchored pair, not two independent flames

In a duct with a prescribed inflow the flame position, not $S_u$, is the
measured variable: with $\mathrm{d}x_f/\mathrm{d}t = U_{\rm in} - S_L$ a fixed
$U_{\rm in}$ turns the Soret effect into a front displacement. The catch is
that the Soret-on flame is $\approx 8\%$ slower, so with the *same* $U_{\rm in}$
its front keeps drifting downstream and never settles. Each flame is therefore
anchored at its own Cantera flame speed, and two things are measured:

1. **settling** (1 ms). `openfoam-off` starts from the Cantera multicomponent
   solution without Soret with $U_{\rm in}=2.297220$ m/s; `openfoam-soret` from
   the solution *with* Soret, $U_{\rm in}=2.109708$ m/s. The last written state
   of each is OpenFOAM's own settled flame.
2. **measurement** (2.5 ms). Each case continues from its own settled state
   (written time 0) and runs to $t = 2.5$ ms. The quasi-steady drift of the front gives
   $S_L = U_{\rm in} - \mathrm{d}x_f/\mathrm{d}t$ for each flame, and

$$\Delta S = S_L^{\rm off} - S_L^{\rm on},$$

   compared with the Cantera value $2.297220 - 2.109708 = 0.187513$ m/s.

The short **matched pair** (both cases from one state, one $U_{\rm in}$, 0.6 ms)
is kept as a transient probe — it shows the direction of the effect, not a
settled amplitude: the soret front is still relaxing towards the slower flame
at 0.6 ms.

## Files

```
h2-air-soret/
├── cantera/
│   ├── h2_ref_multi.py                  FreeFlame, mixture-averaged x multicomponent, Soret off/on
│   └── results/cantera_h2_soret.json    Su, T_max, x_max_qdot, n_points
│       results/cantera_h2_soret_profiles.npz   profiles on the raw Cantera grid
│       results/pointwise_dti_h2.txt     D_i^T from OpenFOAM + Cantera on 400 flame states
├── build_cases.py                       builds 0/ from the Cantera solutions
├── openfoam-off/  openfoam-soret/       0/ constant/ system/ (identical except the switch)
├── run_anchored.sh                      settling + measurement, 16 ranks
├── launch_anchored.sh                   ships cases + runner to the host
├── analyze_anchored.py                  S_L per case and the anchored differential
├── postprocess.py                       short matched-pair check (`--dir run2`)
├── run2/                                the 0.6 ms matched pair (probe data)
├── run_anchored/                        the 2.5 ms anchored pair (T, Qdot per write)
├── results_anchored.json                written by analyze_anchored.py
└── README.md
```

## Reference data (Cantera 3.2, `gri30.yaml`)

H2:2 / O2:1 / N2:3.76, $T=300$ K, $p=1$ atm, `FreeFlame(width=0.10)`,
refine (ratio 3.0 / slope 0.1 / curve 0.2) then (2.0 / 0.05 / 0.1).

| model | Soret off | Soret on | effect |
|---|---|---|---|
| mixture-averaged | 2.338632 m/s | 2.128700 m/s | $-8.98\%$ |
| **multicomponent** | **2.297220 m/s** | **2.109708 m/s** | **$-8.16\%$** |

The multicomponent row is the reference: $D_i^T$ in OpenFOAM is the
multicomponent coefficient, so comparisons with the mixture-averaged model are
not like-for-like.

## Run

```bash
./launch_anchored.sh t6          # ships the cases + runner, 16 ranks
```

Then fetch the `anchored/{off,on}` time directories and

```bash
python3 analyze_anchored.py --dir run_anchored   # writes results_anchored.json
```

`postprocess.py --dir run2` reproduces the short matched-pair probe.

## Results

Both flames were anchored at their Cantera flame speeds and evolved 2.5 ms from
their settled states (16 ranks, 4132 s and 4382 s).

| quantity | OpenFOAM (anchored) | Cantera multicomponent |
|---|---|---|
| $U_{\rm in}$ (no Soret / Soret) | 2.297220 / 2.109708 m/s | — |
| drift $\mathrm{d}x_f/\mathrm{d}t$ | $-0.1206$ / $-0.1152$ m/s | — |
| $S_L$ (no Soret / Soret) | 2.418 / 2.225 m/s | 2.2972 / 2.1097 m/s |
| $\Delta S = S_L^{\rm off}-S_L^{\rm on}$ | **0.192–0.193 m/s** | **0.1875 m/s** |
| $\Delta S/S_L^{\rm off}$ | **7.95–7.98 %** | **8.16 %** |
| ratio to Cantera | 102–103 % | 100 % |

Both estimators agree: $T=1500$ crossing gives 7.98 %, the $\dot q$ peak 7.95 %.
The absolute $S_L$ of both OpenFOAM flames is $\approx 5\%$ above Cantera (a
common offset — the same $+0.12$ m/s drift in both cases), so the differential,
not the absolute value, is the validated quantity; it reproduces Cantera's
Soret effect to within 3 %. Window sensitivity: fitting from 0.55 ms gives
7.95–7.98 %, from 1.2 ms gives 8.5 % (the common thermal transient is still
decaying), i.e. $\Delta S$ is stable to $\approx \pm 0.5$ percentage points.

The short matched pair (0.6 ms, both cases at $U_{\rm in}=2.2972$) gives only
−2.6 %: at that time the Soret front is still relaxing towards the slower flame,
which is exactly why the anchored protocol is used.

The pointwise coefficients were checked separately: over 400 states of the
H2/air flame (300–2380 K) the library's $D_i^T$ agrees with Cantera's
`thermal_diff_coeffs` (multicomponent) to a median 0.3–0.9 %, worst 1.8 % on
H$_2$O and 9 % on OH (a term of $7\cdot10^{-8}$ kg/m/s). Raw data:
`cantera/results/pointwise_dti_h2.txt` (x, T, $D_i^T$ for all 53 species).

## Caveats

- A restart takes the boundary conditions from `processor*/<time>/`, not from
  `0/` nor from the reconstructed `<time>/` directory — edit the processor
  copies when changing the inlet velocity mid-run.
- A 1–2 % step in the inlet velocity excites an acoustic wave of $\pm 2$–4
  cells ($\pm 20$–30 µm of front position). Anchoring each case at its own
  Cantera flame speed avoids the step altogether; the residual acoustic noise
  decays within $\approx 0.5$ ms.
- $\mathrm{d}x_f/\mathrm{d}t = U_{\rm in} - S_L$ holds only in the
  quasi-steady limit; the first $\approx 0.5$ ms after a state change is a
  transient and is excluded from the fitted window.
- The numerics are inherited unchanged from the validated §4.1 case:
  `limitedLinear 0` on `div(phi,Yi_h)` (limiter effectively off), no `alphaY`,
  `seulex` with `relTol 1e-4`. `openfoam_check` lists these as warnings on both
  cases; they are properties of the paper's setup, not of the Soret term.
