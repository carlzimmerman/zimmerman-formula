#!/usr/bin/env python3
"""RKZ3: form B's vertical bracket at the settled local column (criteria RKZ3_CRITERIA.md, inputs RKZ3_INPUTS.md, D1).

  python3 -I rkz3.py <repo root> stage1 [--mutate]   controls C4 + bands (no word)
  python3 -I rkz3.py <repo root> stage2              the words (run once)

Reads the tables built by rkz3_field.py (controls C1-C3 are in rkz3_field.out). kappa = 1/2 FITTED. Adopts nothing.
"""
import json, math, os, sys
import numpy as np
from scipy.interpolate import RegularGridInterpolator

ROOT = os.path.abspath(sys.argv[1]); MODE = sys.argv[2]; MUTATE = "--mutate" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__))
KZD = os.path.join(ROOT, "closure_2026_12_02", "KZD1_vertical_force_self_built")
FD = os.path.join(HERE, "rkz3_fields")
G = 4.30091e-6; KPC_M = 3.0856775814913673e19; ACC = 1e6 / KPC_M
A0_SI = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
R0 = 8.122; KZ_UNIT = 2 * math.pi * G * 1e6 * ACC
assert abs(2 * math.pi * G * 1e6 - 27.0234) < 1e-3
FOOT = ["canonical", "alt"]; MASSES = ["H_M085", "H_M101", "H_M117", "H_M138"]
CORNERS = ["H1", "H2", "H3"]; SL = ["sm", "s0", "sp"]
VARIANTS = [f"{c}_{s}" for c in CORNERS for s in SL]
Z1 = 0.11 if MUTATE else 1.1
MEAS = [("P", 66.4, 2.2, "as row RKZ carries it"), ("Pa", 67.55, 2.04, "DA1's refit of the same 43 rows"),
        ("I68", 68.0, 4.0, "INFORMATION ONLY: the abstract's surface density standing in for the force (P2 NOT GRADED)"),
        ("KZD1", 72.00, 14.10, "INFORMATION ONLY: lane KZD1's Gaia DR4 value")]
LOG = []


def say(s=""):
    print(s); LOG.append(s)


_T = {}


def tab(name):
    if name not in _T:
        z = np.load(os.path.join(FD, name + ".npz"))
        R, zz = z["R"], z["z"]
        _T[name] = dict(R=R, z=zz, iR=RegularGridInterpolator((R, zz), z["g_R"], bounds_error=True),
                        iz=RegularGridInterpolator((R, zz), z["g_z"], bounds_error=True))
    return _T[name]


def law_g(gN, a0):
    return 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * a0))


def exp_g(gN, a0):
    return gN / (-np.expm1(-np.sqrt(np.maximum(gN / a0, 1e-30))))


_GLX, _GLW = np.polynomial.legendre.leggauss(400)
_U = 0.5 * (_GLX + 1.0); _W = 0.5 * _GLW                      # u = cos(theta) on [0, 1]


def flux_mass(T, r):
    """Gauss flux of a table's field through the sphere of radius r, / 4 pi G (Msun). Symmetric about the plane."""
    Rq = np.maximum(r * np.sqrt(1 - _U ** 2), T["R"][0]); zq = r * _U
    p = np.column_stack([Rq, zq])
    gr = (T["iR"](p) * r * np.sqrt(1 - _U ** 2) + T["iz"](p) * zq) / r      # outward radial component, m/s^2
    return float(-(r ** 2) * np.sum(_W * gr) / ACC / G)


RS = np.linspace(1.0, 10.0, 91)
_M = {}


def masses(var, foot, kernel=law_g):
    k = (var, foot, kernel.__name__)
    if k not in _M:
        N = tab(f"N__{var}"); L = tab(f"L_{foot}__{var}")
        Mb = np.array([flux_mass(N, r) for r in RS]); Mt = np.array([flux_mass(L, r) for r in RS])
        gNp = np.abs(N["iR"](np.column_stack([RS, np.zeros_like(RS)])))
        _M[k] = dict(Mb=Mb, Mc_v=RS ** 2 * (kernel(gNp, A0_SI[foot]) / ACC) / G - Mb, Mc_phi=Mt - Mb)
    return _M[k]


def K(model, var, foot, z, kernel=law_g):
    """K_z(R0, z)/(2 pi G) in Msun/pc^2. model: N, EF, RMv, RMphi, H_Mxxx."""
    name = {"EF": f"L_{foot}__{var}"}.get(model, f"N__{var}" if model in ("N", "RMv", "RMphi") else f"{model}__{var}")
    gz = float(tab(name)["iz"](np.array([[R0, z]]))[0])
    if model in ("RMv", "RMphi"):
        r = math.hypot(R0, z); m = masses(var, foot, kernel)
        gz -= G * float(np.interp(r, RS, m["Mc_v" if model == "RMv" else "Mc_phi"])) / r ** 2 * ACC * z / r
    return -gz / KZ_UNIT


def dist(m, s, bands):
    return min(0.0 if lo <= m <= hi else min(abs(m - lo), abs(m - hi)) / s for lo, hi in bands)


def lfl(dF, dH):
    if dF >= 3 and dH >= 3: return "BOTH EXCLUDED"
    if dF <= 2 and dH >= 3: return "FORM B PREFERRED"
    if dH <= 2 and dF >= 3: return "PREDICTED HALO PREFERRED"
    return "LEVEL"


def gap(a, b):
    return max(0.0, a[0] - b[1], b[0] - a[1])


def bands(foot, with_phi):
    b = {}
    for mod in ["RMv", "EF"] + (["RMphi"] if with_phi else []):
        v = [K(mod, var, foot, Z1) for var in VARIANTS]; b[mod] = (min(v), max(v))
    h = [K(m, var, foot, Z1) for var in VARIANTS for m in MASSES]; b["H"] = (min(h), max(h))
    return b


def stage1():
    say(f"RKZ3 stage 1{'  *** MUTATE: height 0.11 kpc ***' if MUTATE else ''}  (controls C1-C3 are in rkz3_field.out; no word here; kappa = 1/2 FITTED)")
    pred = json.load(open(os.path.join(KZD, "kzd1_predictions.json")))["predictions"]
    ok_v = True; ok_phi = True
    say("\nControl C4 on McMillan baryons (row mcm at the larger extent), K(R0, 1.1)")
    for foot in FOOT:
        sv = pred[foot]["RMv"]["B1_s1"]["Kz11_R0"]; sp = pred[foot]["RMphi"]["B1_s1"]["Kz11_R0"]; spd = pred[foot]["PD"]["B1_s1"]["Kz11_R0"]
        mv = K("RMv", "mcm", foot, Z1, exp_g); mp = K("RMphi", "mcm", foot, Z1); me = K("EF", "mcm", foot, Z1)
        ok_v = ok_v and abs(mv / sv - 1) <= 0.03; ok_phi = ok_phi and abs(mp / sp - 1) <= 0.03
        say(f"    {foot:<9} RM-v (CFG553 kernel) {mv:7.2f} | sealed {sv:7.2f} | {mv / sv - 1:+.2%}    RM-phi (exact field, record's law) {mp:7.2f} | sealed {sp:7.2f} | {mp / sp - 1:+.2%}"
            f"    exact field {me:7.2f} | sealed PD {spd:7.2f} | {me / spd - 1:+.2%}")
        m = masses("mcm", foot); i = int(np.argmin(np.abs(RS - 8.2)))
        say(f"              at r = {RS[i]:.1f} kpc (1e10 Msun): M_b {m['Mb'][i] / 1e10:.3f} | M_c RM-v {m['Mc_v'][i] / 1e10:.3f} | M_c RM-phi {m['Mc_phi'][i] / 1e10:.3f}")
    say(f"  [{'PASS' if ok_v else 'FAIL'}] C4 RM-v construction against the sealed RM-v, within 3 %")
    say(f"  [{'PASS' if ok_phi else 'FAIL'}] C4 RM-phi against the sealed RM-phi as they are (D1), within 3 %{'' if ok_phi else ': RM-phi is NOT BUILT; bracket = RM-v with the exact field'}")
    if MUTATE:
        say(f"\nMUTATE {'BITES (C4 RM-v fails)' if not ok_v else 'DOES NOT BITE'}")
        return 0 if not ok_v else 1
    fo = open(os.path.join(HERE, "rkz3_field.out")).read()
    c13 = ("[FAIL]" not in fo) and ("[PASS]" in fo)
    say(f"  [{'PASS' if c13 else 'FAIL'}] C1-C3 as printed in rkz3_field.out: {fo.count('[PASS]')} PASS lines, {fo.count('[FAIL]')} FAIL lines")
    ready = ok_v and c13
    say(f"\nControls: {'READY' if ready else 'NOT READY'}{'' if ok_phi else ' (RM-phi NOT BUILT)'}")
    say("\nK_z(R0, 1.1 kpc)/(2 pi G), Msun/pc^2, by variant (sm / s0 / sp = local stellar column 30.96 / 33.06 / 35.16)")
    out = dict(ready=ready, with_phi=ok_phi, rows={}, bands={})
    for var in VARIANTS:
        row = dict(N=K("N", var, "canonical", Z1), H=[K(m, var, "canonical", Z1) for m in MASSES])
        for foot in FOOT:
            row[foot] = dict(RMv=K("RMv", var, foot, Z1), RMphi=K("RMphi", var, foot, Z1), EF=K("EF", var, foot, Z1))
        out["rows"][var] = row
        say(f"  {var:<6} Newton {row['N']:6.2f} | RM-v {row['canonical']['RMv']:6.2f} / {row['alt']['RMv']:6.2f} | RM-phi {row['canonical']['RMphi']:6.2f} / {row['alt']['RMphi']:6.2f} | "
            f"exact field {row['canonical']['EF']:6.2f} / {row['alt']['EF']:6.2f} | halo {min(row['H']):6.2f}-{max(row['H']):6.2f}")
    say("\nBands over the nine variants")
    for foot in FOOT:
        b = bands(foot, ok_phi); out["bands"][foot] = {k: list(v) for k, v in b.items()}
        say(f"  {foot:<9} " + " | ".join(f"{k} {v[0]:6.2f}-{v[1]:6.2f}" for k, v in b.items()))
    json.dump(out, open(os.path.join(HERE, "rkz3_stage1.json"), "w"), indent=1)
    return 0 if ready else 1


def stage2():
    s1 = json.load(open(os.path.join(HERE, "rkz3_stage1.json"))); phi = s1["with_phi"]
    say("RKZ3 stage 2 (run once). kappa = 1/2 FITTED; canonical / alt never pooled.")
    if not s1["ready"]:
        say("NOT READY: a control failed; the numbers below are diagnostics only")
    say(f"Bracket = RM-v{' + RM-phi' if phi else ''} + exact field{'' if phi else ' (RM-phi NOT BUILT)'}; bands over 3 corners x 3 local columns; halo over those x 4 masses.")
    res = {}
    for mn, m, s, lab in MEAS:
        say(f"\n##### {mn}: {m:.2f} +- {s:.2f}  ({lab})")
        for foot in FOOT:
            b = bands(foot, phi); F = [b["RMv"], b["EF"]] + ([b["RMphi"]] if phi else [])
            d = {k: dist(m, s, [b[k]]) for k in b}; dB = dist(m, s, F)
            w1 = "EXCLUDED (vertical)" if dB >= 3 else "NO VERDICT for form B"
            cp = lambda Fb: "  CANNOT PREFER" if gap(Fb, b["H"]) / s < 1 else ""
            say(f"  {foot}")
            say(f"    bands: " + " | ".join(f"{k} {v[0]:.2f}-{v[1]:.2f}" for k, v in b.items()))
            say(f"    d: bracket {dB:.2f} | " + " | ".join(f"{k} {v:.2f}" for k, v in d.items()))
            say(f"    W1 kill-only on the bracket: {w1}")
            say(f"    W2 like for like, F = bracket: {lfl(dB, d['H'])}{'  CANNOT PREFER' if min(gap(x, b['H']) for x in F) / s < 1 else ''}")
            for k in [x for x in ("RMv", "RMphi", "EF") if x in b]:
                say(f"    W3 {k} alone: {'EXCLUDED (vertical)' if d[k] >= 3 else 'NO VERDICT'} ; like for like {lfl(d[k], d['H'])}{cp(b[k])}")
            z4 = {k: [(s1['rows'][f'{c}_s0'][foot][k] - m) / s for c in CORNERS] for k in ("RMv", "RMphi", "EF")}
            zh = [[(x - m) / s for x in (min(s1['rows'][f'{c}_s0']['H']), max(s1['rows'][f'{c}_s0']['H']))] for c in CORNERS]
            say("    W4 z by corner at s = 1 (H1, H2, H3): " + " | ".join(f"{k} {' '.join(f'{x:+.2f}' for x in v)}" for k, v in z4.items())
                + " | halo " + " ".join(f"{a:+.2f}..{c:+.2f}" for a, c in zh))
            res[f"{mn}|{foot}"] = dict(m=m, s=s, d_bracket=dB, d=d, W1=w1, W2=lfl(dB, d["H"]), W3={k: lfl(d[k], d["H"]) for k in d if k != "H"}, z4=z4, zh=zh)
    say("\nLane's first line (W1 at P, the frozen row's number): " + " ; ".join(f"{f} {res[f'P|{f}']['W1']}" for f in FOOT))
    for f in FOOT:
        ws = {mn: res[f"{mn}|{f}"]["W1"] for mn in ("P", "Pa")}
        say(f"  {f}: P {ws['P']} ; Pa {ws['Pa']}" + ("  -> DEPENDS ON THE ERROR ADOPTED" if len(set(ws.values())) > 1 else "") + f" ; information I68 {res[f'I68|{f}']['W1']}")
    json.dump(res, open(os.path.join(HERE, "rkz3_stage2.json"), "w"), indent=1)
    return 0


if __name__ == "__main__":
    rc = dict(stage1=stage1, stage2=stage2)[MODE]()
    open(os.path.join(HERE, {"stage1": "rkz3_stage1_MUTATE.out" if MUTATE else "rkz3_stage1.out", "stage2": "rkz3_stage2.out"}[MODE]), "w").write("\n".join(LOG) + "\n")
    sys.exit(rc)
