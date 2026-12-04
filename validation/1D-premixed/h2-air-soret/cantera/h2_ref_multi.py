"""Cantera reference for the H2/air thermal-diffusion (Soret) validation case.

FreeFlame, gri30, phi=1 (H2:2 / O2:1 / N2:3.76), 300 K, 1 atm.

For each transport closure (mixture-averaged, multicomponent) the flame is
solved with and without the Soret effect.  The profiles are interpolated onto
the OpenFOAM grid (8000 cells of 12.5 um over 0.1 m) so that the case
constructor can use them as initial fields.

Writes (next to this script):
    results/cantera_h2_soret.json           scalars: Su, Tmax, x_qdot per case
    results/cantera_h2_soret_profiles.npz  profiles on the OpenFOAM grid

Usage:  python3 h2_ref_multi.py
"""

import json
import os

import cantera as ct
import numpy as np

T_IN = 300.0
P = ct.one_atm
MIXTURE = "H2:2, O2:1, N2:3.76"
N_CELLS = 8000
X_OF = (np.arange(N_CELLS) + 0.5) * 1.25e-5

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "results")


def flame(transport, soret):
    gas = ct.Solution("gri30.yaml")
    gas.transport_model = transport
    gas.TPX = T_IN, P, MIXTURE
    f = ct.FreeFlame(gas, width=0.10)
    f.soret_enabled = soret
    f.set_refine_criteria(ratio=3.0, slope=0.1, curve=0.2)
    f.solve(loglevel=0, auto=True)
    f.set_refine_criteria(ratio=2.0, slope=0.05, curve=0.1)
    f.solve(loglevel=0, auto=False)
    return f


def on_grid(f):
    T = np.interp(X_OF, f.grid, f.T)
    U = np.interp(X_OF, f.grid, f.velocity)
    qdot = np.interp(X_OF, f.grid, f.heat_release_rate)
    Y = np.array(
        [np.interp(X_OF, f.grid, f.Y[k]) for k in range(f.gas.n_species)]
    )
    return T, U, qdot, Y


def main():
    os.makedirs(RESULTS, exist_ok=True)
    scalars = {}
    profiles = {"x": X_OF, "species": None, "labels": None}

    for transport in ("mixture-averaged", "multicomponent"):
        for tag, soret in (("off", False), ("on", True)):
            key = f"{'mix' if transport == 'mixture-averaged' else 'multi'}_{tag}"
            f = flame(transport, soret)
            iq = int(np.argmax(f.heat_release_rate))
            scalars[key] = {
                "transport": transport,
                "soret": soret,
                "Su": float(f.velocity[0]),
                "Tmax": float(f.T.max()),
                "x_qdot": float(f.grid[iq]),
                "n_points": int(f.grid.size),
            }
            # store the raw Cantera grid: build_cases.py interpolates it
            profiles[f"raw_x_{key}"] = np.array(f.grid)
            profiles[f"raw_T_{key}"] = np.array(f.T)
            profiles[f"raw_U_{key}"] = np.array(f.velocity)
            profiles[f"raw_qdot_{key}"] = np.array(f.heat_release_rate)
            profiles[f"raw_Y_{key}"] = np.array(f.Y)
            if profiles["species"] is None:
                profiles["species"] = f.gas.species_names
                profiles["labels"] = f.gas.species_names
            print(
                f"{key:10s} Su = {f.velocity[0]:.6f} m/s  "
                f"Tmax {f.T.max():8.2f} K  x_qdot {f.grid[iq] * 1e3:.4f} mm"
            )

    for closure in ("mix", "multi"):
        off = scalars[f"{closure}_off"]["Su"]
        on = scalars[f"{closure}_on"]["Su"]
        scalars[f"{closure}_delta"] = (on - off) / off * 100.0
        print(f"{closure}: Soret effect on Su = {scalars[f'{closure}_delta']:+.2f} %")

    with open(os.path.join(RESULTS, "cantera_h2_soret.json"), "w") as fh:
        json.dump(scalars, fh, indent=2)
    np.savez_compressed(
        os.path.join(RESULTS, "cantera_h2_soret_profiles.npz"), **profiles
    )
    print(f"written: {RESULTS}/cantera_h2_soret.{{json,npz}}")


if __name__ == "__main__":
    main()
