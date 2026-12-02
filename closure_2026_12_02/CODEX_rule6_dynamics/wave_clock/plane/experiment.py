"""Reproduce the planar cold reference and the wave comparisons."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from solver import BOX, PI, Sheet, Wave, growing, steps

HERE = Path(__file__).resolve().parent
AI = 0.05
EPOCHS = (0.5, 0.9, 1.3, 3., 5., 6., 8., 10.)
SMOOTH = (0., 0.003, 0.01, 0.03)
SHEETS = {"reference": (4096,0.00015,True), "low": (1024,0.0006,True),
          "middle": (2048,0.0003,True), "rank_force": (2048,0.00015,False)}
WAVES = {
    "e030": (.03,4096,.0015), "e010": (.01,8192,.0015),
    "e003": (.003,16384,.001), "e001": (.001,65536,.0008),
    "e001_spatial": (.001,32768,.0008), "e001_temporal": (.001,65536,.0016),
    "e0005": (.0005,98304,.0008), "free": (.003,8192,.001),
}


def generate_sheet(n, dlog, continuous, gravity=True):
    state = Sheet(n, AI, gravity, continuous)
    rows = {}
    a = AI
    for b in EPOCHS:
        for coefficients in steps(a,b,dlog):
            state.step(*coefficients)
        folds = state.folds()
        row = dict(folds=folds)
        if b < 1 and gravity:
            exact_x, exact_p = growing(state.q,b)
            row["maximum_position_error"] = float(max(abs(state.x-exact_x)))
            row["maximum_momentum_error"] = float(max(abs(state.p-exact_p)))
        if not gravity:
            free_x = state.q - (3*AI-2*AI**1.5/math.sqrt(b))*np.sin(state.q)
            row["exact_free_position_error"] = float(max(abs(state.x - free_x)))
            assert not folds and row["exact_free_position_error"] < 2e-12
        if gravity and b >= 5.:
            assert len(folds) >= 3 and all(f["kind"] == "max" for f in folds[:3])
            assert [(s["outside"],s["inside"]) for s in folds[:3]] == [(1,3),(3,5),(5,7)]
            r3 = folds[2]["radius"]
            row["smoothed_mass_R3"] = [state.fraction(r3,s) for s in SMOOTH]
            # Midpoints of adjacent measured ranks. Use central probe only where
            # the fourth radius is separated on every reference discretization.
            if b >= 8:
                r1,r2,r3,r4 = [f["radius"] for f in folds[:4]]
                row["stream_probes"] = [dict(radius=r, momenta=state.momenta(r))
                                        for r in (0.5*(r2+r3),0.5*(r3+r4))]
                assert [len(probe["momenta"]) for probe in row["stream_probes"]] == [5,7]
        a = b
        rows[str(b)] = row
    return rows


def generate_reference():
    data = {k:generate_sheet(*control) for k,control in SHEETS.items()}
    data["zero_gravity"] = generate_sheet(1024,.001,True,False)
    return dict(ai=AI, smoothing_widths=SMOOTH, controls=SHEETS, rows=data)


def generate_wave(name):
    eps,n,dlog = WAVES[name]
    reference = json.loads((HERE/"sheet.json").read_text())["rows"]["reference"]
    gravity = name != "free"
    state = Wave(n,AI,eps,gravity)
    rows = {}
    free_initial = np.fft.fft(state.psi) if not gravity else None
    a = AI
    for b in EPOCHS:
        for coefficients in steps(a,b,dlog):
            state.step(*coefficients)
        row = state.diagnostics()
        assert abs(row["mass"]-1) < 2e-10
        if not gravity:
            drift = 2*(AI**-0.5 - b**-0.5)
            expected = np.fft.ifft(free_initial * np.exp(-0.5j*eps*state.k**2*drift))
            row["max_free_wave_error"] = float(max(abs(state.psi-expected)))
            assert row["max_free_wave_error"] < 2e-10
        if b in (0.5,0.9):
            ref_q = np.linspace(0,PI,12001)
            ref_x,_ = growing(ref_q,b)
            row["pre_cross_mass_at_0p5"] = state.fraction(0.5)
            row["pre_cross_dust_mass_at_0p5"] = float(np.interp(0.5,ref_x,ref_q)/PI)
        if b >= 5.:
            classical = reference[str(b)]
            radii = [f["radius"] for f in classical["folds"][:3]]
            row["mass_inside_sheet_R1_R2_R3"] = [state.fraction(r) for r in radii]
            row["smoothed_mass_R3"] = [state.fraction(radii[2],s) for s in SMOOTH]
            assert 0 < row["smoothed_mass_R3"][0] < 1
            if b >= 8:
                row["husimi_at_sheet_probes"] = [
                    dict(radius=probe["radius"], by_sigma={
                        str(w):state.local_moments(probe["radius"],w) for w in (.006,.012)})
                    for probe in classical["stream_probes"]]
        rows[str(b)] = row
        a = b
    return dict(epsilon=eps, n=n, dlog_a=dlog, gravity=gravity, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case",choices=["sheet",*WAVES])
    args = parser.parse_args()
    result = generate_reference() if args.case == "sheet" else generate_wave(args.case)
    dest = HERE/(args.case+".json")
    dest.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(dest.name)
