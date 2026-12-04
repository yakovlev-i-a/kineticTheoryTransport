"""Anchored-pair analysis of the H2/air Soret validation.

Protocol (run_pair2_anchored.sh): each flame runs from its own settled state
with the inlet velocity equal to the Cantera flame speed of that case, so both
fronts stay inside the domain long enough to reach a quasi-steady drift:

    off : U_in = S_u(Cantera, no Soret)   = 2.297220 m/s, thermalDiffusion no
    on  : U_in = S_u(Cantera, Soret on)   = 2.109708 m/s, thermalDiffusion yes

For each case   S_L = U_in - dx_front/dt,   and the Soret effect is
dS = S_L(off) - S_L(on).  The inlet velocity is read from the case's own 0/U,
so a mismatched U_in cannot slip through unnoticed.

Usage:  python3 analyze_anchored.py [--dir DIR] [--window 4e-4] [--out FILE]
"""

import argparse
import json
import re
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
X = (np.arange(8000) + 0.5) * 1.25e-5
CASES = {"off": "openfoam-off", "on": "openfoam-soret"}


def read_field(path):
    text = path.read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<(scalar|vector)>\s*\n\s*\d+\s*\n\(", text)
    if not m:
        m = re.search(r"internalField\s+uniform\s+(\([^)]*\)|[-+0-9.eE]+);", text)
        val = m.group(1)
        if val.startswith("("):
            return np.array([float(v) for v in val.strip("()").split()])
        return np.array([float(val)])
    kind = m.group(1)
    body = text[m.end():].split("\n)")[0]
    if kind == "scalar":
        return np.asarray([float(v) for v in re.findall(r"[-+0-9.eE]+", body)])
    return np.asarray([[float(c) for c in t] for t in re.findall(r"\(([^)]*)\)", body)])


def crossing(T, level=1500.0):
    i = int(np.argmax(T > level))
    x0, x1, t0, t1 = X[i - 1], X[i], T[i - 1], T[i]
    return x0 + (level - t0) * (x1 - x0) / (t1 - t0)


def peak_fit(qdot):
    i = int(np.argmax(qdot))
    i0, i1, i2 = max(i - 1, 0), i, min(i + 1, len(qdot) - 1)
    den = qdot[i0] - 2 * qdot[i1] + qdot[i2]
    if abs(den) < 1e-30:
        return X[i]
    return X[i] + 0.5 * (qdot[i0] - qdot[i2]) / den * (X[1] - X[0])


def times_of(case):
    out = []
    for d in case.iterdir():
        if d.is_dir() and re.fullmatch(r"[\d.]+(e[-+]?\d+)?", d.name) and d.name != "0":
            if (d / "T").exists() and (d / "Qdot").exists():
                out.append(float(d.name))
    return sorted(out)


def inlet_U(case, default=None):
    try:
        text = (case / "0" / "U").read_text()
    except FileNotFoundError:
        if default is None:
            raise
        return default
    m = re.search(r"inlet\s*\{[^}]*?value\s+uniform\s+\(([^)]*)\)", text, re.S)
    return float(m.group(1).split()[0])


def theil_sen(t, x, t_min):
    m = t >= t_min
    t, x = t[m], x[m]
    if len(t) < 2:
        return float("nan")
    slopes = [(x[j] - x[i]) / (t[j] - t[i])
              for i in range(len(t)) for j in range(i + 1, len(t))]
    return float(np.median(slopes))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=str(HERE / "run_anchored"))
    ap.add_argument("--u-off", type=float, default=None,
                    help="U_in for the off case when 0/U is not shipped")
    ap.add_argument("--u-on", type=float, default=None,
                    help="U_in for the on case when 0/U is not shipped")
    ap.add_argument("--window", type=float, default=4.0e-4,
                    help="fit only t >= t_first + window (settling is skipped)")
    ap.add_argument("--windows", type=float, nargs="*", default=None,
                    help="several windows (sensitivity of the fit to the start)")
    ap.add_argument("--out", default=str(HERE / "results_anchored.json"))
    args = ap.parse_args()
    root = Path(args.dir)

    ref = json.loads((HERE / "cantera/results/cantera_h2_soret.json").read_text())
    res = {}
    for tag, name in CASES.items():
        d = root / name
        ts = times_of(d)
        if not ts:
            print(f"{name}: no complete time directories under {d}")
            return
        ts = np.array(ts)
        tmin = ts[0] + args.window
        U = inlet_U(d, {"off": args.u_off, "on": args.u_on}[tag])
        out = {"U_in": U, "t_first": float(ts[0]), "t_last": float(ts[-1])}
        for key, pos in (
            ("T1500", np.array([crossing(read_field(d / f"{t:g}/T")) for t in ts])),
            ("Qdot", np.array([peak_fit(read_field(d / f"{t:g}/Qdot")) for t in ts])),
        ):
            rate = theil_sen(ts, pos, tmin)
            out[key] = {"drift": rate, "S_L": U - rate,
                        "x_first": float(pos[0]), "x_last": float(pos[-1])}
            print(f"{name:15s} {key:5s}  U_in={U:.5f}  drift={rate*1e3:+.3f} mm/ms  "
                  f"S_L={U - rate:.5f} m/s   (x {pos[0]*1e3:.4f} -> {pos[-1]*1e3:.4f} mm)")
            for w in (args.windows or []):
                r2 = theil_sen(ts, pos, ts[0] + w)
                print(f"{'':15s} {key:5s}  window {w*1e3:5.2f} ms -> drift {r2*1e3:+.3f} mm/ms  "
                      f"S_L={U - r2:.5f} m/s")
        res[tag] = out

    if "off" in res and "on" in res:
        dS_ref = ref["multi_off"]["Su"] - ref["multi_on"]["Su"]
        for key in ("T1500", "Qdot"):
            dS = res["off"][key]["S_L"] - res["on"][key]["S_L"]
            res[f"pair:{key}"] = {
                "dS": dS,
                "dS_over_SL_off": dS / res["off"][key]["S_L"] * 100.0,
                "dS_ref_cantera": dS_ref,
                "eff_over_cantera": dS / dS_ref * 100.0,
            }
            print(f"anchored pair {key:5s}  dS={dS:+.4f} m/s  "
                  f"DEFF={dS/res['off'][key]['S_L']*100:+.2f} %  "
                  f"Cantera {dS_ref:+.4f} m/s ({dS/dS_ref*100:.1f} % of ref)")
    Path(args.out).write_text(json.dumps(res, indent=2))
    print(f"written: {args.out}")


if __name__ == "__main__":
    main()
