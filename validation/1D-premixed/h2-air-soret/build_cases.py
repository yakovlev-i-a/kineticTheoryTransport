"""Build the two H2/air Soret validation cases from the Cantera reference.

For each case the 0/ fields are initialised from the matching Cantera
multicomponent solution (soret off / soret on) interpolated onto the OpenFOAM
grid, and the inlet velocity is set to the matching Cantera flame speed.
The flame front then drifts at the rate U_in - S_L(OpenFOAM), so the drift
measures the OpenFOAM flame speed without any external anchor.

Writes:
    openfoam-off/     multicomponent, thermalDiffusion no
    openfoam-soret/   multicomponent, thermalDiffusion yes

Usage:  python3 build_cases.py
"""

import json
import re
import shutil
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PACKAGE = HERE
REPO = HERE.parents[2]
SKELETON = REPO / "validation/1D-premixed/kineticTheoryMaxwellStefanFourier/openfoam"
RESULTS = HERE / "cantera/results"

# Both cases start from the SAME Cantera solution (multicomponent, Soret off)
# and the same inlet velocity: the only difference is the thermalDiffusion
# switch, so the differential front motion isolates the Soret effect and the
# common-mode acoustic noise cancels.
CASES = {
    "openfoam-off": "multi_off",
    "openfoam-soret": "multi_off",
}


def field_header(src, name, dims):
    """Take the FoamFile header of a skeleton field, swap object/location."""
    text = src.read_text()
    header = text.split("// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //")[0]
    header = re.sub(r'location\s+".*?";', 'location    "0";', header)
    header = re.sub(r"object\s+\w+;", f"object      {name};", header)
    return (header.rstrip()
            + "\n\n" + f"dimensions      {dims};\n\n"
            + "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n")


def write_scalar_field(path, name, values, inlet, outlet_type, outlet_value=None,
                       dims="[0 0 0 0 0 0 0]"):
    src = SKELETON / "0" / name
    text = src.read_text()
    body = field_header(src, name, dims)
    vals = "\n".join(f"{v:.9e}" for v in values)
    body += f"internalField   nonuniform List<scalar>\n{len(values)}\n(\n{vals}\n)\n;\n\n"
    body += "boundaryField\n{\n    #includeEtc \"caseDicts/setConstraintTypes\"\n\n"
    body += f"    inlet\n    {{\n        type fixedValue;\n        value uniform {inlet:.9e};\n    }}\n\n"
    if outlet_type == "inletOutlet":
        body += (
            "    outlet\n    {\n        type inletOutlet;\n"
            f"        inletValue uniform {outlet_value:.9e};\n    }}\n\n"
        )
    else:
        body += "    outlet\n    {\n        type zeroGradient;\n    }\n\n"
    body += "}\n\n\n// ************************************************************************* //\n"
    path.write_text(body)


def write_vector_field(path, name, values, inlet_x):
    src = SKELETON / "0" / name
    body = field_header(src, name, "[0 1 -1 0 0 0 0]")
    vals = "\n".join(f"({v:.9e} 0 0)" for v in values)
    body += f"internalField   nonuniform List<vector>\n{len(values)}\n(\n{vals}\n)\n;\n\n"
    body += "boundaryField\n{\n    #includeEtc \"caseDicts/setConstraintTypes\"\n\n"
    body += f"    inlet\n    {{\n        type fixedValue;\n        value uniform ({inlet_x:.9e} 0 0);\n    }}\n\n"
    body += "    outlet\n    {\n        type pressureInletOutletVelocity;\n    }\n\n"
    body += "}\n\n\n// ************************************************************************* //\n"
    path.write_text(body)


def main():
    scalars = json.loads((RESULTS / "cantera_h2_soret.json").read_text())
    prof = np.load(RESULTS / "cantera_h2_soret_profiles.npz", allow_pickle=True)
    species = [str(s) for s in prof["species"]]

    X = (np.arange(8000) + 0.5) * 1.25e-5

    for case, key in CASES.items():
        dst = PACKAGE / case
        if dst.exists():
            shutil.rmtree(dst)
        for part in ("0", "constant", "system"):
            shutil.copytree(SKELETON / part, dst / part)

        xr = prof[f"raw_x_{key}"]
        T = np.interp(X, xr, prof[f"raw_T_{key}"])
        U = np.interp(X, xr, prof[f"raw_U_{key}"])
        Y = np.array([np.interp(X, xr, row) for row in prof[f"raw_Y_{key}"]])
        Su = scalars[key]["Su"]
        unburnt = Y[:, 0]
        burnt_T = T[-1]

        for k, name in enumerate(species):
            write_scalar_field(dst / "0" / name, name, Y[k], unburnt[k], "zeroGradient")

        write_scalar_field(
            dst / "0" / "T", "T", T, 300.0, "inletOutlet", outlet_value=burnt_T,
            dims="[0 0 0 1 0 0 0]",
        )
        write_vector_field(dst / "0" / "U", "U", U, Su)

        # p stays uniform 100000; Qdot is overwritten by the function object
        therm = dst / "constant/thermophysicalTransport"
        text = therm.read_text()
        soret = "yes" if case == "openfoam-soret" else "no"
        text = re.sub(r"thermalDiffusion\s+\w+;", f"thermalDiffusion {soret};", text)
        if "thermalDiffusion" not in text:
            text = text.replace(
                "    model           kineticTheoryMaxwellStefanFourier;",
                "    model           kineticTheoryMaxwellStefanFourier;\n"
                f"    thermalDiffusion {soret};",
            )
        therm.write_text(text)

        ctrl = dst / "system/controlDict"
        ctext = ctrl.read_text()
        ctext = re.sub(r"endTime\s+[\d.eE+-]+;", "endTime         0.001;", ctext)
        ctext = re.sub(r"writeControl\s+\w+;", "writeControl    timeStep;", ctext)
        ctext = re.sub(r"writeInterval\s+[\d.eE+-]+;", "writeInterval   500;", ctext)
        ctrl.write_text(ctext)

        decomp = dst / "system/decomposeParDict"
        dtext = decomp.read_text()
        dtext = re.sub(r"numberOfSubdomains\s+\d+;", "numberOfSubdomains 16;", dtext)
        decomp.write_text(dtext)

        print(
            f"{case}: U_in = {Su:.6f} m/s, Tmax(init) = {T.max():.1f} K, "
            f"sum(Y) = {Y.sum(axis=0).min():.6f}..{Y.sum(axis=0).max():.6f}"
        )


if __name__ == "__main__":
    main()
