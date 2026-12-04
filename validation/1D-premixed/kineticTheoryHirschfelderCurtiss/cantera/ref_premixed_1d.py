#!/usr/bin/env python3
"""Cantera reference: 1D freely propagating premixed CH4/air flame (paper Sec. 4.1).

Conditions: phi = 1, T_in = 300 K, p = 1 atm, GRI-Mech 3.0.

    python3 ref_premixed_1d.py      # mixture-averaged (default here)

Writes ../results/cantera_premixed1d<suffix>.{csv,json,npz}, i.e. the
reference this directory's plot_compare.py reads.
"""
import argparse
import json
import os

import cantera as ct
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.abspath(os.path.join(HERE, "..", "results"))
os.makedirs(OUT, exist_ok=True)

T_IN = 300.0
P = ct.one_atm

ap = argparse.ArgumentParser()
ap.add_argument("--transport", default="mixture-averaged",
                choices=["mixture-averaged", "multicomponent",
                         "unity-Lewis-number"])
ap.add_argument("--suffix", default="",
                help="appended to the output name")
ap.add_argument("--soret", action="store_true",
                help="enable thermal (Soret) diffusion in the flame")
args = ap.parse_args()
TAG = "cantera_premixed1d" + args.suffix

gas = ct.Solution("gri30.yaml")
gas.transport_model = args.transport
gas.TPX = T_IN, P, "CH4:1, O2:2, N2:7.52"

flame = ct.FreeFlame(gas, width=0.10)
flame.soret_enabled = args.soret
flame.set_refine_criteria(ratio=3.0, slope=0.1, curve=0.2)
flame.solve(loglevel=1, auto=True)
flame.set_refine_criteria(ratio=2.0, slope=0.05, curve=0.1)
flame.solve(loglevel=0, auto=False)

x = flame.grid
T = flame.T
U = flame.velocity
rho = flame.density
mu = flame.viscosity
kappa = flame.thermal_conductivity
cp = flame.cp_mass
qdot = flame.heat_release_rate
Y = flame.Y

species = ["CH4", "O2", "N2", "H2O", "CO2", "CO", "H2", "OH", "H", "CH2O"]
cols = [x, T, U, rho, mu, kappa, cp, qdot] + [
    Y[gas.species_index(s)] for s in species
]
names = ["x", "T", "U", "rho", "mu", "kappa", "cp", "qdot"] + ["Y_" + s for s in species]
data = np.column_stack(cols)
np.savetxt(
    os.path.join(OUT, TAG + ".csv"),
    data,
    delimiter=",",
    header=",".join(names),
    comments="",
)

np.savez(
    os.path.join(OUT, TAG + ".npz"),
    x=x,
    T=T,
    U=U,
    rho=rho,
    mu=mu,
    kappa=kappa,
    cp=cp,
    qdot=qdot,
    Y=Y.T,
    species=np.array(gas.species_names),
)

i_max = int(np.argmax(qdot))
summary = {
    "case": "4.1 1D premixed CH4/air phi=1",
    "transport_model": args.transport,
    "T_in_K": T_IN,
    "p_Pa": P,
    "Su_m_s": float(U[0]),
    "T_max_K": float(T.max()),
    "x_max_qdot_m": float(x[i_max]),
    "n_points": int(len(x)),
    "dx_min_m": float(np.diff(x).min()),
    "dx_max_m": float(np.diff(x).max()),
    "Y_CH4_unburnt": float(Y[gas.species_index("CH4"), 0]),
    "Y_O2_unburnt": float(Y[gas.species_index("O2"), 0]),
}
with open(os.path.join(OUT, TAG + ".json"), "w") as f:
    json.dump(summary, f, indent=2)
print(json.dumps(summary, indent=2))
