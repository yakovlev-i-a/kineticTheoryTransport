# kineticTheoryMaxwellStefanFourier

(Maxwell–Stefan).  Dictionary entry in `openfoam/constant/thermophysicalTransport`:
`laminar { model kineticTheoryMaxwellStefanFourier; }`; Cantera counterpart
`gas.transport_model = 'multicomponent'`.

The Taylor–Krishna generalised-Fick closure (`kineticTheoryMaxwellStefanFourier`,
a port of OpenFOAM's native `MaxwellStefan`): the binary `D_ij` matrix is
transformed into a diffusive matrix `D` so that the species equations are
`ddt(rho Y_i) + div(phi Y_i) = div(rho D grad Y_i)`.  This model is **not**
in the paper — it is the repository's extension, so it is validated against
Cantera's `multicomponent` transport, the closest counterpart.

```bash
python3 cantera/ref_premixed_1d.py    # transport = multicomponent (default here)
cd openfoam && ./Allrun               # or the parallel recipe in the top-level README
python3 plot_compare.py               # -> results/figure_three_panel.pdf
```

Compared at `t = 0.003 s` on the same 12.5 µm mesh: `T` rms 0.10 % of the
range, major species 0.11–0.17 %, `max |Δj|` 5 % of the Cantera peak.
OpenFOAM reproduces the multicomponent reference at 0.383 m/s, which is
0.6 % faster than the mixture-averaged one.
