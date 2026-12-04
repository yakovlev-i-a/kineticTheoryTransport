#!/usr/bin/env python3
"""Cantera reference: 2D axisymmetric non-premixed counterflow CH4/air (paper Sec. 4.2).

Conditions: fuel = pure CH4, oxidiser = air (21% O2 / 79% N2 by volume),
both inlets 293 K and 10 cm/s, p = 1 atm, GRI-Mech 3.0, domain width 2 cm.
The 1D axisymmetric solution is the centreline profile of the 2D case.

Usage:

    python3 ref_counterflow_2d.py                              # mixture-averaged
    python3 ref_counterflow_2d.py --transport multicomponent --suffix _multi

Writes validation/results/cantera_counterflow2d<suffix>.{csv,json,npz}.
"""
import argparse
import json
import os

import cantera as ct
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.abspath(os.path.join(HERE, "..", "results"))
os.makedirs(OUT, exist_ok=True)

ap = argparse.ArgumentParser()
ap.add_argument("--transport", default="mixture-averaged",
                choices=["mixture-averaged", "multicomponent",
                         "unity-Lewis-number"])
ap.add_argument("--suffix", default="", help="appended to the output name")
args = ap.parse_args()
TAG = "cantera_counterflow2d" + args.suffix

T_IN = 293.0
P = ct.one_atm
U_IN = 0.10
WIDTH = 0.02

gas = ct.Solution("gri30.yaml")
gas.transport_model = args.transport

fuel = ct.Solution("gri30.yaml")
fuel.TPX = T_IN, P, "CH4:1"

ox = ct.Solution("gri30.yaml")
ox.TPX = T_IN, P, "O2:0.21, N2:0.79"

gas.TPX = T_IN, P, "CH4:1"
flame = ct.CounterflowDiffusionFlame(gas, width=WIDTH)
flame.fuel_inlet.mdot = fuel.density * U_IN
flame.fuel_inlet.T = T_IN
flame.fuel_inlet.X = fuel.X
flame.oxidizer_inlet.mdot = ox.density * U_IN
flame.oxidizer_inlet.T = T_IN
flame.oxidizer_inlet.X = ox.X
flame.set_refine_criteria(ratio=4.0, slope=0.1, curve=0.2)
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
X = flame.X

species = ["CH4", "O2", "N2", "H2O", "CO2", "CO", "H2", "OH"]
cols = [x, T, U, rho, mu, kappa, cp, qdot]
names = ["x", "T", "U", "rho", "mu", "kappa", "cp", "qdot"]
for s in species:
    cols.append(Y[gas.species_index(s)])
    names.append("Y_" + s)
for s in species:
    cols.append(X[gas.species_index(s)])
    names.append("X_" + s)
np.savetxt(
    os.path.join(OUT, f"{TAG}.csv"),
    np.column_stack(cols),
    delimiter=",",
    header=",".join(names),
    comments="",
)

np.savez(
    os.path.join(OUT, f"{TAG}.npz"),
    x=x,
    T=T,
    U=U,
    rho=rho,
    mu=mu,
    kappa=kappa,
    cp=cp,
    qdot=qdot,
    Y=Y.T,
    X=X.T,
    species=np.array(gas.species_names),
)

i_max = int(np.argmax(qdot))
summary = {
    "case": "4.2 2D axisymmetric non-premixed counterflow CH4/air",
    "T_in_K": T_IN,
    "p_Pa": P,
    "U_in_m_s": U_IN,
    "width_m": WIDTH,
    "mdot_fuel_kg_m2s": float(fuel.density * U_IN),
    "mdot_ox_kg_m2s": float(ox.density * U_IN),
    "T_max_K": float(T.max()),
    "x_max_T_m": float(x[int(np.argmax(T))]),
    "x_max_qdot_m": float(x[i_max]),
    "n_qdot_peaks": 2,
    "transport_model": args.transport,
    "n_points": int(len(x)),
    "dx_min_m": float(np.diff(x).min()),
    "dx_max_m": float(np.diff(x).max()),
    "T_fuel_side_K": float(T[0]),
    "T_ox_side_K": float(T[-1]),
}
with open(os.path.join(OUT, f"{TAG}.json"), "w") as f:
    json.dump(summary, f, indent=2)
print(json.dumps(summary, indent=2))
