# kineticTheoryTransport

An OpenFOAM-v14 library implementing **detailed multicomponent transport**
based on the standard kinetic theory of gases (Chapman–Enskog /
Lennard–Jones + Stockmayer correction) for reacting flows, with optional
**Soret (thermal-diffusion)** coefficients computed from the same kinetic
theory.

The library provides **three species-diffusion closures**, from the cheap
mixture-averaged approximation up to the strict coupled Stefan–Maxwell
formulation:

| model | diffusion closure | cost |
|---|---|---|
| `kineticTheoryFickianFourier` | mixture-averaged, $\nabla Y_i$ only | low |
| `kineticTheoryHirschfelderCurtiss` | mixture-averaged + $\frac{Y_i}{W_m}\nabla W_m$ + correction velocity | medium |
| `kineticTheoryMaxwellStefanFourier` | strict multicomponent (Stefan–Maxwell → generalised Fick) | high |

A **standalone library**: the native OpenFOAM sources are not modified, so
it is enabled per case through the usual `libs`/`constant/thermophysicalTransport`
entries.

## Attribution and license

**The physics (equations) is classical kinetic theory of gases**, not our
invention:

- Chapman–Enskog for $\mu_k$ and $D_{jk}$: Hirschfelder, Curtiss & Bird (1954);
- collision integrals $\Omega^{(1,1)*}$, $\Omega^{(2,2)*}$ and their
  approximations: Monchick & Mason (1961), Neufeld et al. (1972);
- Wilke's rule for the mixture viscosity: Wilke (1950);
- combination averaging of the thermal conductivity: Mathur, Tondon & Saxena
  (1967);
- mixture-averaged and Stefan–Maxwell multicomponent diffusion:
  Taylor & Krishna (1993), *Multicomponent Mass Transfer*;
- a consolidated presentation of all the equations: **Kee, Coltrin & Glarborg,
  "Chemically Reacting Flow" (2003)**.

**The concrete implementation (class structure, collision-integral
coefficients, Stockmayer correction) is a port** of the GPL fork
`standardKinetic/of-11` from:

> Fei Wang, Liang An, Tat Leung Chan. *An OpenFOAM solver incorporating
> detailed transport model for reacting flow simulations*, Computer Physics
> Communications **309** (2025) 109472.
> https://doi.org/10.1016/j.cpc.2024.109472

The fork is distributed under **GPLv3** (full text in `LICENSE`). This library
is a derivative work and is likewise licensed under GPLv3. If you use the code
in a scientific work, please cite Wang et al. (2025) and Kee et al. (2003).

## What it computes

From the six CHEMKIN molecular parameters (`geometry`, `welldepth`, `diameter`,
`dipole`, `polar`, `relaxation`), the library computes:

- pure-species $\mu_k$, $\kappa_k$, $D_{kk}$;
- binary $D_{jk}$ (Chapman–Enskog, collision integrals
  $\Omega^{(1,1)*}$, $\Omega^{(2,2)*}$ with the Stockmayer polar correction);
- mixture viscosity $\mu$ — Wilke's rule;
- mixture thermal conductivity $\kappa$ — combination averaging (Mathur et al.).

The three diffusion models then assemble the species mass fluxes $\mathbf{j}_i$
from those binary coefficients.

### Model 1 — `kineticTheoryFickianFourier` (mixture-averaged)

Mixture-averaged mass diffusivity of species $i$:

$$ D_{i,\mathrm{m}} = \frac{1 - Y_i}{W_m \sum_{j \ne i} Y_j/(W_j D_{ij})} = \frac{1 - Y_i}{\sum_{j \ne i} X_j/D_{ij}} $$

Species mass flux:

$$ \mathbf{j}_i = -\rho D_{i,\mathrm{m}} \nabla Y_i $$

### Model 2 — `kineticTheoryHirschfelderCurtiss`

Hirschfelder–Curtiss approximation of the diffusion velocity, including the
molecular-weight gradient term:

$$ \mathbf{V}_i = -D_{i,\mathrm{m}} \nabla Y_i - \frac{D_{i,\mathrm{m}} Y_i}{W_m} \nabla W_m $$

To enforce global mass conservation ($\sum_i Y_i \mathbf{V}_i = 0$) a
correction velocity is added:

$$ \mathbf{V}_c = \sum_k \left( D_{k,\mathrm{m}} \nabla Y_k + \frac{D_{k,\mathrm{m}} Y_k}{W_m} \nabla W_m \right) = -\sum_k \mathbf{V}_k $$

Species mass flux:

$$ \mathbf{j}_i = -\rho D_{i,\mathrm{m}} \nabla Y_i - \rho \frac{D_{i,\mathrm{m}} Y_i}{W_m} \nabla W_m + \rho \mathbf{V}_c Y_i $$

### Model 3 — `kineticTheoryMaxwellStefanFourier` (strict multicomponent)

The coupled Stefan–Maxwell relation between the mole-fraction gradients and the
diffusion velocities of all species:

$$ \nabla X_i = \sum_{j \ne i} \frac{X_i X_j}{D_{ij}} (\mathbf{V}_j - \mathbf{V}_i) $$

This is inverted (Taylor–Krishna transformation, an $(N-1)\times(N-1)$
sub-system excluding the default specie) to the generalised Fick form:

$$ \mathbf{j}_i = -\rho D_{ii}^{\mathrm{Fick}} \nabla Y_i - \sum_{j \ne i} \rho D_{ij}^{\mathrm{Fick}} \nabla Y_j $$

where $D_{ii}^{\mathrm{Fick}}$ is the implicit (diagonal) part and
$D_{ij}^{\mathrm{Fick}}$ the explicit (off-diagonal) part.

### Thermal diffusion (Soret) — all three models

Optional and **off by default**. When `thermalDiffusion yes;` is set, each model
adds the thermal-diffusion mass flux

$$ \mathbf{j}_i^{\mathrm{Th}} = -D_i^T \frac{\nabla T}{T} $$

with $D_i^T$ in $\mathrm{kg\,m^{-1}s^{-1}}$ computed inside the library from the
multicomponent Chapman–Enskog (Dixon–Lewis) theory — the same system Cantera's
`MultiTransport::getThermalDiffCoeffs` solves (Kee et al. 2003, Eq. 12.126;
collision-integral tables of Monchick–Mason). Nothing is read from the
dictionary: one $3N\times3N$ system is solved per cell/face (active species
only), so the cost is ~15 % of a chemistry-dominated step.

Where the term enters:

- `kineticTheoryFickianFourier` — added to `j()`, `j(patch)` and `divj()`;
- `kineticTheoryHirschfelderCurtiss` — the same, but **not** to the correction
  velocity (the Soret flux already sums to zero, $\sum_i D_i^T = 0$);
- `kineticTheoryMaxwellStefanFourier` — added to the explicit off-diagonal flux
  `jexp_`, exactly as the native `MaxwellStefan` model does.

The energy equation stays consistent: only the $(h_i-h_d)$ part of the Soret
flux is diffused ($d = $ default specie).

### Energy equation

All three models add the differential-diffusion enthalpy flux
$\sum_i \mathbf{j}_i h_i$ to the energy equation, so the Soret-free
multi-component enthalpy transport is closed consistently.

## Layout

```
kineticTheoryTransport/
├── Make/{files,options}
├── specie/transport/standardKineticTransport/   # species transport (mu_k, kappa_k, D_kk)
├── mixtures/kineticTheoryMixture/               # runtime Djk interface
├── mixtures/kineticTheoryMulticomponentMixture/ # mixture (mu/kappa/Djk)
├── thermophysicalTransport/
│   ├── kineticTheoryFickianFourier/             # model 1: mixture-averaged
│   ├── kineticTheoryHirschfelderCurtiss/        # model 2: + grad(W_m) + correction
│   └── kineticTheoryMaxwellStefanFourier/       # model 3: Stefan-Maxwell
├── chemistryModel/standardChemistryModels.C     # static standard chemistry instantiation
├── thermos.C                    # psi/rho thermo instantiation
├── thermophysicalTransport.C    # diffusion-model registration
└── validation/                  # test case + validation against Cantera
```

## Building

```bash
source /opt/openfoam14/etc/bashrc
cd kineticTheoryTransport
./Allwmake
```

`Allwmake` builds `libkineticTheoryTransport.so` and installs a user-level
`chemistryModel` template override (see below).

## Using in a case

`constant/physicalProperties`:

```cpp
libs ("libkineticTheoryTransport.so");

thermoType
{
    type            hePsiThermo;
    mixture         kineticTheoryMulticomponentMixture;
    transport       standardKinetic;
    thermo          janaf;
    energy          sensibleEnthalpy;
    equationOfState perfectGas;
    specie          specie;
}
```

In `constant/thermo`, each species carries the kinetic parameters instead of
`transport { As ...; Ts ...; }`:

```cpp
transport
{
    geometry        1;      // 0 atom / 1 linear / 2 nonlinear
    welldepth       97.53;  // epsilon/kB [K]
    diameter        3.621;  // sigma [Angstrom]
    dipole          0.0;    // [Debye]
    polar           1.76;   // polarizability [A^3]
    relaxation      4.0;    // Zrot(298) [-]
}
```

`constant/thermophysicalTransport` — pick one of the three diffusion models:

```cpp
laminar
{
    // model           kineticTheoryFickianFourier;          // mixture-averaged
    // model           kineticTheoryHirschfelderCurtiss;     // + grad(W_m) + correction velocity
    model           kineticTheoryMaxwellStefanFourier;     // strict Stefan-Maxwell

    thermalDiffusion yes;    // Soret flux, D_i^T from Chapman-Enskog; default no
}
```

## Validation

`validation/` reproduces the paper's cases with Cantera 3.2 and GRI-Mech 3.0;
`validation/README.md` is the overview, each package has its own README.

- `1D-premixed/kineticTheoryHirschfelderCurtiss/` — CH₄/air premixed flame,
  12.5 µm grid: rms 0.19 % of the temperature range against Cantera
  mixture-averaged, $\Delta S_u = -3.4\%$.
- `1D-premixed/kineticTheoryMaxwellStefanFourier/` — the same flame against
  Cantera multicomponent: rms 0.10 %, $S_u$ reproduced to 0.1–0.2 %.
- `2D-counterflow/` — counterflow diffusion flame, 25 µm grid: rms 30.6/30.9 K
  (1.7 %), radicals 24–70 % below Cantera.
- `1D-premixed/h2-air-soret/` — **thermal diffusion**: H₂/air premixed flame,
  Soret on/off, measured differentially on two anchored flames:
  $\Delta S = 0.19$ m/s ($7.7$–$8.1\%$ of $S_L$) against Cantera
  multicomponent $0.1875$ m/s ($8.16\%$) — agreement within the $\pm4\%$
  resolution of the protocol. The pointwise $D_i^T$ agrees with Cantera's
  `thermal_diff_coeffs` (multicomponent) to a median 0.3–0.9 % over
  300–2380 K.

The models are exercised with `foamRun`; the library is selected in
`constant/thermophysicalTransport` and requested through `libs` in
`system/controlDict`, so no `-libs` flag is needed on the command line.

## Notes for developers

The `standard` chemistry model is **statically instantiated** in
`chemistryModel/standardChemistryModels.C` for the
`standardKinetic<janaf<perfectGas<specie>>, sensibleEnthalpy>` package and
compiled into `libkineticTheoryTransport.so`, so cases do not create a
`dynamicCode/` directory.

If you change the thermo/transport package (a different EoS, energy form or
species transport) and a `dynamicCode/` directory reappears in a case, it means
the new combination is not covered by `standardChemistryModels.C` — add the
corresponding explicit instantiation there and rebuild.

