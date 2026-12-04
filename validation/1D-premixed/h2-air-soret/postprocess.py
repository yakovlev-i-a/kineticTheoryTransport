"""Post-process the H2/air Soret validation cases.

For each case the flame-front position is tracked with two sub-cell
estimators (the T = 1500 K crossing and a parabola through the Qdot maximum).
The flame speed follows from the front drift rate and the fixed inlet
velocity:   S_L = U_in - dx_front/dt.  The Soret effect is the ratio of the
two flame speeds.

Usage:  python3 postprocess.py [--cases DIR]
"""

import argparse
import json
import re
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
X = (np.arange(8000) + 0.5) * 1.25e-5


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
    start = m.end()
    body = text[start:]
    if kind == "scalar":
        values = [float(v) for v in re.findall(r"[-+0-9.eE]+", body.split("\n)")[0])]
    else:
        values = [
            [float(c) for c in t]
            for t in re.findall(r"\(([^)]*)\)", body.split("\n)")[0])
        ]
    return np.asarray(values)


def crossing(T, level=1500.0):
    i = int(np.argmax(T > level))
    x0, x1 = X[i - 1], X[i]
    t0, t1 = T[i - 1], T[i]
    return x0 + (level - t0) * (x1 - x0) / (t1 - t0)


def peak_fit(qdot):
    i = int(np.argmax(qdot))
    i0, i1, i2 = max(i - 1, 0), i, min(i + 1, len(qdot) - 1)
    den = qdot[i0] - 2 * qdot[i1] + qdot[i2]
    if abs(den) < 1e-30:
        return X[i]
    shift = 0.5 * (qdot[i0] - qdot[i2]) / den
    return X[i] + shift * (X[1] - X[0])


def times_of(case):
    out = []
    for d in case.iterdir():
        if d.is_dir() and re.fullmatch(r"[\d.]+(e[-+]?\d+)?", d.name) and d.name != "0":
            if (d / "T").exists() and (d / "Qdot").exists():
                out.append(float(d.name))
    return sorted(out)


def theil_sen(t, x, t_min=2.5e-4):
    """Robust slope of x(t) for t >= t_min (median of pairwise slopes)."""
    m = t >= t_min
    t, x = t[m], x[m]
    slopes = [
        (x[j] - x[i]) / (t[j] - t[i])
        for i in range(len(t)) for j in range(i + 1, len(t))
    ]
    return float(np.median(slopes))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cases", default=str(HERE))
    ap.add_argument("--tmin", type=float, default=2.5e-4,
                    help="ignore the start-up window below this time [s]")
    ap.add_argument("--out", default=str(HERE / "results.json"))
    args = ap.parse_args()
    root = Path(args.cases)

    ref = json.loads((HERE / "cantera/results/cantera_h2_soret.json").read_text())
    results = {}
    curves = {}
    for case in ("openfoam-off", "openfoam-soret"):
        d = root / case
        ts = times_of(d)
        if not ts:
            print(f"{case}: no complete time directories")
            continue
        ts = np.array(ts)
        xc = np.array([crossing(read_field(d / f"{t:g}/T")) for t in ts])
        xq = np.array([peak_fit(read_field(d / f"{t:g}/Qdot")) for t in ts])
        curves[case] = (ts, xc, xq)
        for name, pos in (("T1500", xc), ("Qdot", xq)):
            rate = theil_sen(ts, pos, args.tmin)
            SL = ref["multi_off"]["Su"] - rate
            results[f"{case}:{name}"] = {
                "U_in": ref["multi_off"]["Su"],
                "drift_rate": rate,
                "SL": SL,
            }
            print(f"{case:15s} {name:5s}  x {pos[0]*1e3:.4f} -> {pos[-1]*1e3:.4f} mm  "
                  f"drift {rate*1e3:+.3f} mm/ms  S_L = {SL:.5f} m/s")

    # matched pair: both cases share the initial state and the inlet velocity,
    # so the differential front motion isolates the Soret effect
    if {"openfoam-off", "openfoam-soret"} <= set(curves):
        tap = np.linspace(
            max(curves["openfoam-off"][0][0], curves["openfoam-soret"][0][0], args.tmin),
            min(curves["openfoam-off"][0][-1], curves["openfoam-soret"][0][-1]),
            200,
        )
        for name, idx in (("T1500", 1), ("Qdot", 2)):
            xo = np.interp(tap, curves["openfoam-off"][0], curves["openfoam-off"][idx])
            xs = np.interp(tap, curves["openfoam-soret"][0], curves["openfoam-soret"][idx])
            dslope = theil_sen(tap, xs - xo)
            SL_off = results[f"openfoam-off:{name}"]["SL"]
            results[f"pair:{name}"] = {
                "dSL": -dslope,
                "dSL_over_SL": -dslope / SL_off * 100.0,
                "dSL_over_cantera": -dslope / ref["multi_off"]["Su"] * 100.0,
            }
            print(f"matched pair {name:5s}  dSL = {-dslope:+.4f} m/s  "
                  f"DEFF = {-dslope / SL_off * 100:+.2f} %")
        print(f"Cantera multicomponent Soret effect = {ref['multi_delta']:+.2f} %")

    out = Path(args.out)
    out.write_text(json.dumps(results, indent=2))
    print(f"written: {out}")


if __name__ == "__main__":
    main()
