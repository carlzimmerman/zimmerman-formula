#!/usr/bin/env python3
"""RKZ5: the stellar disc scale length each reading needs to fit the 43 rows of K_z(R, 1.1 kpc) (criteria RKZ5_CRITERIA.md).

  python3 -I -B rkz5.py <repo root> stage1 [--mutate]   controls (C1-C3 read from rkz5_field.out, C4 here); no chi2 off R_d 2.64
  python3 -I -B rkz5.py <repo root> stage2              the words (run once)

Reads rkz5_fields/ through RKZ3's constructions (rkz3.py) and RKZ4's data path (rkz4.py), both unchanged.
kappa = 1/2 FITTED. Adopts nothing.
"""
import importlib.util, json, math, os, sys
import numpy as np
from scipy.stats import chi2 as CHI2

ROOT = os.path.abspath(sys.argv[1]); MODE = sys.argv[2]; MUTATE = "--mutate" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True
R4DIR = os.path.join(ROOT, "closure_2026_12_08", "RKZ4_vertical_force_radial_profile")
_argv = sys.argv; sys.argv = [_argv[0], ROOT, "stage1"] + (["--mutate"] if MUTATE else [])
_sp = importlib.util.spec_from_file_location("rkz4", os.path.join(R4DIR, "rkz4.py"))
r4 = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(r4); sys.argv = _argv
r3 = r4.r3; r3.FD = os.path.join(HERE, "rkz5_fields")                      # RKZ3's loader now reads this lane's tables
R0, ACC, FOOT, MASSES = r3.R0, r3.ACC, r3.FOOT, r3.MASSES
RD = [1.6, 1.8, 2.0, 2.2, 2.4, 2.64, 2.9, 3.2]; BULGE = ["V", "Li"]; READ = ["RMv", "RMphi", "EF"]
tag = lambda b, rd: f"{b}_rd{int(round(rd * 100))}"
HALO = os.path.exists(os.path.join(r3.FD, f"H_M117__{tag('V', 2.64)}.npz"))
PLINE, DLINE, SC, eSC = 0.0027, 9.0, 2.64, 0.13
LOG = []


def say(s=""):
    print(s); LOG.append(s)


_K = {}


def curve(X, b, rd, foot, R):
    k = (X, b, rd, foot)
    if k not in _K: _K[k] = r4.KR(X, tag(b, rd), foot, R)
    return _K[k]


def chis(X, b, foot, R, K, s):
    """chi2 of reading X at each grid R_d (the halo: smallest over the four masses)."""
    if X == "H":
        return [min(r4.chi(curve(m, b, rd, foot, R), K, s) for m in MASSES) for rd in RD]
    return [r4.chi(curve(X, b, rd, foot, R), K, s) for rd in RD]


def parab(c, N):
    """Lowest grid point and the parabola through it and its neighbours. Returns dict."""
    i = int(np.argmin(c)); out = dict(chi2min=float(c[i]), rd_grid=RD[i], p=float(CHI2.sf(c[i], N - 1)))
    if i == 0 or i == len(RD) - 1:
        out.update(status="AT THE EDGE"); return out
    a, bq, _ = np.polyfit(RD[i - 1:i + 2], c[i - 1:i + 2], 2)
    if a <= 0:
        out.update(status="NO MINIMUM"); return out
    f = max(1.0, math.sqrt(c[i] / (N - 1)))
    out.update(status="ok", rd=float(-bq / (2 * a)), err=float(f / math.sqrt(a)), scale=f); return out


def v2(q):
    if q["status"] != "ok": return q["status"], None
    z = (q["rd"] - SC) / math.hypot(q["err"], eSC)
    return ("CONSISTENT" if abs(z) <= 2 else "INCONSISTENT" if abs(z) >= 3 else "MARGINAL"), z


def v3(q):
    e, r = q["EF"]["chi2min"], min(q["RMv"]["chi2min"], q["RMphi"]["chi2min"])
    if e <= q["RMv"]["chi2min"] - DLINE and e <= q["RMphi"]["chi2min"] - DLINE: return "DISC-HUGGING SEPARATED"
    if r <= e - DLINE: return "ROUND SEPARATED"
    return "NOT SEPARATED"


def vc(b, rd, foot):
    """Circular speed at R0 (km/s): Newton, the law in the plane (RM-v's in-plane field), the exact field."""
    p = np.array([[R0, 0.0]]); gN = abs(float(r3.tab(f"N__{tag(b, rd)}")["iR"](p)[0])); gE = abs(float(r3.tab(f"L_{foot}__{tag(b, rd)}")["iR"](p)[0]))
    v = lambda g: math.sqrt(g / ACC * R0)
    return v(gN), v(float(r3.law_g(gN, r3.A0_SI[foot]))), v(gE)


def meta(b, rd):
    z = np.load(os.path.join(r3.FD, f"N__{tag(b, rd)}.npz"), allow_pickle=True)
    try: return json.loads(str(z["meta"]))
    except Exception: return {}


def stage1():
    say(f"RKZ5 stage 1{'  *** MUTATE: rows radii reversed ***' if MUTATE else ''}  (controls; no chi-squared away from R_d 2.64; kappa = 1/2 FITTED)")
    d, K, e = r4.load(); R = R0 - d; N = len(K)
    K0, eK, h, eh, ch = r4.expfit(d, np.log(K), (K / e) ** 2)
    dp = abs(K0 - 67.55) < 0.006 and abs(h - 2.69) < 0.006 and abs(ch - 30.1) < 0.06
    say(f"  data path: the rows' fit K(R0) {K0:.2f} +- {eK:.2f}, h {h:.2f} +- {eh:.2f}, chi2 {ch:.1f} (DA1: 67.55 +- 2.04, 2.69 +- 0.14, 30.1)")
    say(f"  [{'PASS' if dp else 'FAIL'}] data path reproduces DA1's refit")
    if MUTATE:
        say(f"\nMUTATE {'BITES (the data-path control fails)' if not dp else 'DOES NOT BITE'}"); return 0 if not dp else 1
    fo = open(os.path.join(HERE, "rkz5_field.out")).read(); nP, nF = fo.count("[PASS]"), fo.count("[FAIL]")
    c13 = nP > 0 and nF == 0
    say(f"  [{'PASS' if c13 else 'FAIL'}] C1-C3 as printed in rkz5_field.out: {nP} PASS lines, {nF} FAIL lines")
    s4 = json.load(open(os.path.join(R4DIR, "rkz4_stage2.json"))); worst = 0.0
    for lab, s in r4.errsets(K, e).items():
        for f in FOOT:
            for X in READ + ["N"]:
                want = s4[f"{lab}|{f}"]["grade"]["chi2"][X]["H3_s0"]; got = r4.chi(curve(X, "V", 2.64, f, R), K, s)
                worst = max(worst, abs(got / want - 1))
    c4 = worst < 1e-6
    say(f"  [{'PASS' if c4 else 'FAIL'}] C4 RKZ4's chi-squared for H3 at s = 1 reproduced from the new tables at R_d 2.64, bulge V: max rel diff {worst:.1e}")
    ok = dp and c13 and c4
    say(f"\nControls: {'READY' if ok else 'NOT READY'}; halo tables {'present' if HALO else 'NOT BUILT (omitted)'}")
    say("\nInformation: circular speed at R0, km/s (Newton | law in the plane canonical / alt | exact field canonical / alt), and the variant's meta")
    for b in BULGE:
        for rd in RD:
            n, lc, ec = vc(b, rd, "canonical"); _, la, ea = vc(b, rd, "alt"); m = meta(b, rd)
            ms = next((m[k] for k in ("Mstar", "M_star", "stellar_mass", "Mstars", "M") if k in m), None)
            say(f"  {tag(b, rd):<9} V_c Newton {n:6.1f} | law {lc:6.1f} / {la:6.1f} | exact {ec:6.1f} / {ea:6.1f}" + (f" | stellar mass {ms:.3e}" if isinstance(ms, (int, float)) else ""))
    json.dump(dict(ready=bool(ok), halo=HALO), open(os.path.join(HERE, "rkz5_stage1.json"), "w"), indent=1)
    return 0 if ok else 1


def stage2():
    s1 = json.load(open(os.path.join(HERE, "rkz5_stage1.json")))
    say("RKZ5 stage 2 (run once). kappa = 1/2 FITTED; canonical / alt, bulges V / Li, error sets E1 / E2: never pooled.")
    if not s1["ready"]: say("NOT READY: a control failed; the numbers below are diagnostics only")
    d, K, e = r4.load(); R = R0 - d; N = len(K); res = {}
    say(f"{N} rows; star counts R_d {SC} +- {eSC} kpc (information beside: review 2.6 +- 0.5; the rows' own source, dynamical, 2.15 +- 0.14)")
    say(f"fit line: p >= {PLINE} at {N - 1} degrees of freedom, chi2 <= {CHI2.isf(PLINE, N - 1):.1f}; grid R_d {RD}")
    for lab, s in r4.errsets(K, e).items():
        for f in FOOT:
            for b in BULGE:
                say(f"\n##### {lab} | {f} | bulge {b}")
                q = {}
                for X in READ + ["N"] + (["H"] if s1["halo"] else []):
                    c = chis(X, b, f, R, K, s); q[X] = parab(c, N); q[X]["grid"] = c
                    w2, z = v2(q[X]); q[X]["V1"] = "FITS" if q[X]["p"] >= PLINE else "DOES NOT FIT"; q[X]["V2"] = w2; q[X]["z"] = z
                    rdtxt = (f"R_d {q[X]['rd']:.2f} +- {q[X]['err']:.2f}, z {z:+.1f} -> {w2}" if q[X]["status"] == "ok" else f"R_d {q[X]['status']} (lowest grid point {q[X]['rd_grid']})")
                    say(f"  {X:<6} chi2 on the grid: " + " ".join(f"{x:.0f}" for x in c) + f" | min {q[X]['chi2min']:.1f} at {q[X]['rd_grid']}, p {q[X]['p']:.2e} -> {q[X]['V1']} | {rdtxt}"
                        + ("   [information]" if X in ("N", "H") else ""))
                w3 = v3(q); say(f"  V3 geometry: {w3}  (exact field {q['EF']['chi2min']:.1f}, RM-v {q['RMv']['chi2min']:.1f}, RM-phi {q['RMphi']['chi2min']:.1f})")
                res[f"{lab}|{f}|{b}"] = dict(q=q, V3=w3)
    say("\nLane's first line (E1):")
    for f in FOOT:
        w = {b: res[f"E1|{f}|{b}"]["V3"] for b in BULGE}; w2 = {b: res[f"E2|{f}|{b}"]["V3"] for b in BULGE}
        say(f"  {f}: V3 bulge V {w['V']} ; bulge Li {w['Li']}{'  (bulge dependent)' if w['V'] != w['Li'] else ''}"
            + ("  -> DEPENDS ON THE ERROR ADOPTED (E2: " + " ; ".join(w2.values()) + ")" if w2 != w else ""))
        for b in BULGE:
            q = res[f"E1|{f}|{b}"]["q"]
            say(f"     bulge {b}: " + " | ".join(f"{X} {q[X]['V1']}, {q[X]['V2']}" + (f" ({q[X]['rd']:.2f} +- {q[X]['err']:.2f})" if q[X]['status'] == 'ok' else "") for X in READ))
    json.dump(res, open(os.path.join(HERE, "rkz5_stage2.json"), "w"), indent=1)
    return 0


if __name__ == "__main__":
    rc = dict(stage1=stage1, stage2=stage2)[MODE]()
    open(os.path.join(HERE, {"stage1": "rkz5_stage1_MUTATE.out" if MUTATE else "rkz5_stage1.out", "stage2": "rkz5_stage2.out"}[MODE]), "w").write("\n".join(LOG) + "\n")
    sys.exit(rc)
