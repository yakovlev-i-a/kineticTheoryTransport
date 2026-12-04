# kineticTheoryHirschfelderCurtiss

(Hirschfelder–Curtiss).  Dictionary entry in `openfoam/constant/thermophysicalTransport`:
`laminar { model kineticTheoryHirschfelderCurtiss; }`; Cantera counterpart
`gas.transport_model = 'mixture-averaged'`.

The paper's mixture-averaged closure (`kineticTheoryHirschfelderCurtiss`):
`V_k = -(D_k^mix/X_k) grad X_k` plus the correction velocity
`V_c = -sum_k Y_k V_k` (Eqs. 6–8), and `q = -lambda grad T + sum rho h_k Y_k V_k`
(Eq. 10).  In the dY form it is `-rho D grad Y - rho D Y/W_m grad W_m + rho V_c Y`.

Its Cantera counterpart is the default `transport_model = 'mixture-averaged'`.

```bash
python3 cantera/ref_premixed_1d.py    # reference (already run -> results/)
cd openfoam && ./Allrun               # or the parallel recipe in the top-level README
python3 plot_compare.py               # -> results/figure_three_panel.pdf
```

Compared at `t = 0.001 s` on a 12.5 µm mesh: `T` rms 0.19 % of the range,
major species 0.17–0.51 %, `max |Δj|` 7 % of the Cantera peak.
