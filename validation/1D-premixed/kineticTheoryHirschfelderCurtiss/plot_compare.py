#!/usr/bin/env python3
"""Cantera vs OpenFOAM comparison for the 1D premixed CH4/air flame.

Three panels:

    1. temperature and the major species mass fractions
    2. the minor species mass fractions (log scale)
    3. the diffusive mass flux of the major species,

Panel 3 is computed for each solution with that code's own mixture-averaged
coefficient:  j_k = -rho * D_k^mix * dY_k/dx.  For the full-multicomponent
pairing this is the Fickian part only - the Maxwell-Stefan flux needs the
D_ij matrix, which is not written to disk.

Everything this script needs is in this directory: `openfoam/` (the case and
one written time), `results/cantera_*.npz` (the Cantera reference), and this
file.  Only cantera, numpy and matplotlib are required.

    python3 plot_compare.py            # figure in results/
    python3 plot_compare.py --time 0.001 --out /tmp/fig.pdf
"""

import argparse
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import cantera as ct

# ---------------------------------------------------------------- config --
CONFIG = dict(
    model="Hirschfelder-Curtiss",
    model_class="kineticTheoryHirschfelderCurtiss",
    cantera="mixture-averaged",
    case="openfoam",
    time="0.001",
    ref="cantera_premixed1d",
    figure="figure_three_panel.pdf",
)
# -------------------------------------------------------------------------

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "results")

MAJOR = [("CH4", "tab:red"), ("O2", "tab:blue"),
         ("H2O", "tab:green"), ("CO2", "tab:purple")]
MINOR = [("OH", "tab:orange"), ("H2", "tab:cyan"), ("H", "tab:brown"),
         ("CH2O", "tab:pink"), ("CH3", "tab:olive")]
FLUX = list(MAJOR)

kB = 1.3806488e-23
NA = 6.022140857e23
PI = np.pi
A_OMEGA = np.array([1.0548, 0.15504, 0.55909, 2.1705, 0.093193, 1.5])
B_OMEGA = np.array([1.0413, 0.11930, 0.43628, 1.6041, 0.095661, 2.0])
GEO = {"atom": 0, "linear": 1, "nonlinear": 2}


# ------------------------------------------------------------------ case --
def read_field(path):
    """Internal field of a written scalar field as a flat array."""
    text = open(path).read()
    m = re.search(
        r"internalField\s+(nonuniform\s+List<(\w+)>\s*\d+\s*\((.*?)\)|"
        r"uniform\s+([^;]+))\s*;", text, re.S)
    if not m:
        raise ValueError(f"cannot parse internalField in {path}")
    if m.group(1).startswith("nonuniform"):
        return np.array([float(v) for v in m.group(3).split()])
    return np.array([float(m.group(4))])


def mesh_geometry(case):
    """(nx, x0, dx) of the single blockMesh block, from blockMeshDict."""
    text = open(os.path.join(case, "system", "blockMeshDict")).read()
    m = re.search(r"vertices\s*\((.*?)\)\s*;", text, re.S)
    pts = [[float(v) for v in t.split()]
           for t in re.findall(r"\(([^)]*)\)", m.group(1))]
    x0 = min(p[0] for p in pts)
    x1 = max(p[0] for p in pts)
    n = re.search(r"hex\s*\([^)]*\)\s*\((\d+)\s+(\d+)\s+(\d+)\)", text)
    nx = int(n.group(1))
    return nx, x0, (x1 - x0)/nx


# -------------------------------------------------------- transport data --
class Species:
    """Transport parameters in the CHEMKIN convention (K, A, Debye, A^3)."""

    def __init__(self, geometry, welldepth, diameter, dipole, polar, relax, W):
        self.geometry = int(geometry)
        self.welldepth = float(welldepth)
        self.diameter = float(diameter)
        self.dipole = float(dipole)
        self.polar = float(polar)
        self.relax = float(relax)
        self.W = float(W)                       # [kg/kmol]

    def sigma(self):
        return 1e-10*self.diameter

    def eps(self):
        return kB*self.welldepth

    def mud(self):
        return 1e-21*10**(-7.0/2.0)*self.dipole

    def pol(self):
        return 1e-30*self.polar


def species_db(gas):
    db = []
    for sp in gas.species():
        tr = sp.transport
        db.append(Species(GEO[tr.geometry], tr.well_depth/kB,
                          tr.diameter*1e10, tr.dipole/3.33564e-30,
                          tr.polarizability*1e30, tr.rotational_relaxation,
                          sp.molecular_weight))
    return db


def omega(coeff, Tstar, deltastar):
    o = coeff[0]*Tstar**(-coeff[1]) + (Tstar + coeff[2])**(-coeff[3])
    f = 1.0 + (np.exp(coeff[4]/Tstar) - np.exp(-coeff[5]/Tstar)) \
        * deltastar**2/(2.0 + 2.5*deltastar)
    return o*f


def D_jk(s1, s2, p, T):
    """Binary diffusion coefficient, paper Eq. (34) with Kee's collision
    integral and the Stockmayer correction."""
    Wkj = s1.W*s2.W/(s1.W + s2.W)
    epskj = np.sqrt(s1.eps()*s2.eps())
    sigkj = 0.5*(s1.sigma() + s2.sigma())
    muk, muj = s1.mud(), s2.mud()
    polk, polj = s1.pol(), s2.pol()

    deltastar = 0.0
    if polk == 0.0:
        if polj == 0.0:
            deltastar = 0.5*muk*muj/(epskj*sigkj**3)
        else:
            alphajstar = polj/s2.sigma()**3
            miukstar = muk/np.sqrt(s1.eps()*s1.sigma()**3)
            ksi = 1.0 + 0.25*alphajstar*miukstar*np.sqrt(s1.eps()/s2.eps())
            epskj *= ksi**2
            sigkj *= ksi**(-1.0/6.0)
            deltastar = 0.5*muk*muj/(epskj*sigkj**3)
    else:
        if polj == 0.0:
            alphakstar = polk/s1.sigma()**3
            miujstar = muj/np.sqrt(s2.eps()*s2.sigma()**3)
            ksi = 1.0 + 0.25*alphakstar*miujstar*np.sqrt(s2.eps()/s1.eps())
            epskj *= ksi**2
            sigkj *= ksi**(-1.0/6.0)
            deltastar = 0.5*muk*muj/(epskj*sigkj**3)

    Tstar = T*kB/epskj
    return 3.0/16.0*np.sqrt(2.0*NA*(kB*T)**3/(PI*Wkj/1000.0)) \
        / (p*sigkj**2*omega(A_OMEGA, Tstar, deltastar))


def dmix(db, names, k, T, p, Ymat):
    """Mixture-averaged coefficient of species k, paper Eq. (21)."""
    idx = names.index(k)
    Yk = Ymat[:, idx]
    W = np.array([s.W for s in db])[None, :]
    Wm = 1.0/np.sum(Ymat/W, axis=1)
    X = Ymat*Wm[:, None]/W
    tot = np.zeros_like(T)
    for j, s in enumerate(db):
        if j != idx:
            tot += X[:, j]/D_jk(db[idx], s, p, T)
    return (1.0 - Yk)/np.maximum(tot, 1e-30)


# ------------------------------------------------------------------ data --
def of_profile(case, time, names):
    """T, rho, Qdot and the species mass fractions of one written time."""
    d = os.path.join(case, str(time))
    if not os.path.isdir(d):
        raise SystemExit(
            f"no time directory {d}\n"
            f"run the case first (see README.md), then reconstructPar it "
            f"if it was run in parallel")
    nx, x0, dx = mesh_geometry(case)
    x = x0 + (np.arange(nx) + 0.5)*dx
    prof = {"x": x,
            "T": read_field(os.path.join(d, "T")),
            "rho": read_field(os.path.join(d, "rho")),
            "qdot": read_field(os.path.join(d, "Qdot"))}
    Y = np.zeros((nx, len(names)))
    for i, s in enumerate(names):
        f = os.path.join(d, s)
        if os.path.exists(f):
            Y[:, i] = read_field(f)
    prof["Y"] = Y/np.sum(Y, axis=1)[:, None]
    return prof


def load_data(case=None, time=None, ref=None):
    """Everything the three panels need, for this directory's pairing."""
    case = os.path.join(HERE, case or CONFIG["case"])
    time = time or CONFIG["time"]
    ref_name = ref or CONFIG["ref"]

    ref = np.load(os.path.join(RESULTS, ref_name + ".npz"), allow_pickle=True)
    names = [str(s) for s in ref["species"]]
    prof = of_profile(case, time, names)

    gas = ct.Solution("gri30.yaml")
    db = species_db(gas)
    p = ct.one_atm

    Dct = np.zeros((len(ref["x"]), len(FLUX)))
    for i in range(len(ref["x"])):
        gas.TPY = ref["T"][i], p, ref["Y"][i]
        Dk = gas.mix_diff_coeffs
        for m, (s, _) in enumerate(FLUX):
            Dct[i, m] = Dk[names.index(s)]
    jct = np.zeros_like(Dct)
    for m, (s, _) in enumerate(FLUX):
        jct[:, m] = -ref["rho"]*Dct[:, m]*np.gradient(
            ref["Y"][:, names.index(s)], ref["x"])

    Dof = np.zeros((len(prof["x"]), len(FLUX)))
    for m, (s, _) in enumerate(FLUX):
        Dof[:, m] = dmix(db, names, s, prof["T"], p, prof["Y"])
    jof = np.zeros_like(Dof)
    for m, (s, _) in enumerate(FLUX):
        jof[:, m] = -prof["rho"]*Dof[:, m]*np.gradient(
            prof["Y"][:, names.index(s)], prof["x"])

    xct = (ref["x"] - ref["x"][int(np.argmax(ref["qdot"]))])*1e3
    xof = (prof["x"] - prof["x"][int(np.argmax(prof["qdot"]))])*1e3
    return dict(names=names, ref=ref, prof=prof, xct=xct, xof=xof,
                jct=jct, jof=jof, Dct=Dct, Dof=Dof)


# ------------------------------------------------------------------ plot --
def draw(axes, d, title=None):
    """Draw the three panels into a list of three axes."""
    names, ref, prof = d["names"], d["ref"], d["prof"]
    a = axes[0]
    a.plot(d["xct"], ref["T"], "-", color="k", lw=1.8, label="Cantera")
    a.plot(d["xof"], prof["T"], "--", color="k", lw=1.4, marker="o",
           markevery=12, ms=2.4, label="OpenFOAM")
    a.set_ylabel("T, K")
    a.grid(alpha=0.3)
    a2 = a.twinx()
    for s, colr in MAJOR:
        i = names.index(s)
        a2.plot(d["xct"], ref["Y"][:, i], "-", color=colr, lw=1.4, label=s)
        a2.plot(d["xof"], d["prof"]["Y"][:, i], "--", color=colr, lw=1.4,
                marker="o", markevery=12, ms=2.4)
    a2.set_ylim(-0.03, 0.28)
    a2.set_ylabel(r"$Y_k$")
    if title:
        a.set_title(title, fontsize=9)

    a = axes[1]
    for s, colr in MINOR:
        i = names.index(s)
        a.semilogy(d["xct"], np.maximum(ref["Y"][:, i], 1e-9), "-",
                   color=colr, lw=1.4, label=s)
        a.semilogy(d["xof"], np.maximum(prof["Y"][:, i], 1e-9), "--",
                   color=colr, lw=1.4, marker="o", markevery=12, ms=2.4)
    a.set_ylim(1e-7, 3e-2)
    a.legend(loc="upper left", ncol=5, fontsize=7, frameon=False,
             handlelength=1.6, columnspacing=1.2)
    a.set_ylabel(r"$Y_k$  (minor species)")
    a.grid(alpha=0.3, which="both")

    a = axes[2]
    jlo = min(d["jof"].min(), d["jct"].min())
    jhi = max(d["jof"].max(), d["jct"].max())
    span = jhi - jlo
    for m, (s, colr) in enumerate(FLUX):
        a.plot(d["xct"], d["jct"][:, m], "-", color=colr, lw=1.5)
        a.plot(d["xof"], d["jof"][:, m], "--", color=colr, lw=1.5,
               marker="o", markevery=12, ms=2.4)
    a.set_ylim(jlo - 0.08*span, jhi + 0.08*span)
    a.set_ylabel(r"$j_k = -\rho D_k^{mix}\,\partial Y_k/\partial x$,"
                 "\n" r"kg m$^{-2}$ s$^{-1}$")
    a.set_xlabel(r"$x - x(\dot q_{max})$, mm")
    a.grid(alpha=0.3)

    win = np.abs(d["xof"]) < 20.0
    dmax = max(np.max(np.abs(d["jof"][win, m] -
                             np.interp(d["xof"][win], d["xct"], d["jct"][:, m])))
               for m in range(len(FLUX)))
    a.text(0.02, 0.06,
           f"max $|\\Delta j|$ = {dmax:.2e} "
           f"({100*dmax/np.max(np.abs(d['jct'])):.0f} % of the Cantera peak)",
           transform=a.transAxes, fontsize=7, color="0.35",
           bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1.5))

    for ax in axes:
        ax.set_xlim(-5.0, 10.0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--time", help="written time to compare")
    ap.add_argument("--case",
                    help="case directory (default: the one shipped here)")
    ap.add_argument("--out", help="output file (default results/<figure>)")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()

    d = load_data(case=args.case, time=args.time)
    out = args.out or os.path.join(RESULTS, CONFIG["figure"])

    fig, axes = plt.subplots(3, 1, figsize=(6.8, 10.2))
    fig.subplots_adjust(top=0.885, bottom=0.085, left=0.14, right=0.86,
                        hspace=0.28)
    draw(axes, d)
    fig.suptitle("1D premixed CH$_4$/air flame, $\\phi=1$",
                 fontsize=10, y=0.985)
    fig.text(0.5, 0.963,
             f"OpenFOAM {CONFIG['model_class']}  vs  Cantera "
             f"{CONFIG['cantera']}",
             ha="center", fontsize=8.5, color="0.25")

    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color="k", lw=1.8, label="Cantera"),
               Line2D([], [], color="k", lw=1.4, ls="--", marker="o", ms=2.6,
                      label="OpenFOAM")] + \
              [Line2D([], [], color=c, lw=1.6, label=s) for s, c in MAJOR]
    fig.legend(handles=handles, loc="upper center", ncol=6, fontsize=7.5,
               frameon=False, bbox_to_anchor=(0.5, 0.943))
    fig.text(0.5, 0.010,
             f"OpenFOAM t = {args.time or CONFIG['time']} s, 12.5 "
             r"$\mu$m; panel 3 is the Fickian part $-\rho D_k^{mix}"
             r"\partial_x Y_k$ with each code's own $D_k^{mix}$.",
             ha="center", fontsize=6.5, color="0.35")

    os.makedirs(RESULTS, exist_ok=True)
    fig.savefig(out, dpi=300, bbox_inches="tight")
    fig.savefig(out.replace(".pdf", ".png"), dpi=150, bbox_inches="tight")
    if not args.quiet:
        print("wrote", out)


if __name__ == "__main__":
    main()
