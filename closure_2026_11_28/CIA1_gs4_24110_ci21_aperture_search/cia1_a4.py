#!/usr/bin/env python3
"""CIA1 amendment A4 (AMENDMENT_A4.md, commit 7b9567c305): the sealed prediction, the LCDM numbers registered with it and the
outcome in one table, in the telescope's units. The plan's flux-to-mass conversion is applied to the PREDICTIONS
(S_req = M_gas,req / k), so the outcome column is the measured flux. No cube is read: every input is sealed or already printed.
    python3 -B cia1_a4.py
POST HOC, A MATTER OF PRESENTATION; nothing here is a test. The governing result (CFG809: [CI](2-1) NOT DETECTED, NO SIDE 8 of 8)
stands whatever this prints. kappa = 1/2 FITTED; one disc excludes no model; no verdict word for any model; not theory closed."""
import os, sys, json, math, re
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "campaign_fresh_gravity", "CFG942_alma_scoring_readiness"))
sys.argv = [sys.argv[0]]; os.environ.pop("CFG942_KERNEL", None)
import cfg942_common as C
import cfg942_gs4 as G4

PLAN = os.path.join(REPO, "campaign_fresh_gravity", "CFG809_gs4_24110_ci21_scoring", "FROZEN_CRITERIA.md")
GOV = os.path.join(REPO, "campaign_fresh_gravity", "CFG942_alma_scoring_readiness", "cfg942_gs4_RELEASE.out")
LIT = os.path.join(REPO, "data_assembly", "gs4_24110_lit", "b20", "boogaard-coladder.tex")
# CFG809's table as its criteria print it: (M*, footing) -> row text, and the framework entries (R_g = R_d, 1.5 R_d); None = FLOOR
TABLE = {("10.89", "canon"): ("| 10.89 | canon 9.36e-11 | 9.82 \\| 10.09 | 9.46 \\| 9.73 | FLOOR | FLOOR |", {"F-DESI": (9.82, 10.09), "F-flat": (9.46, 9.73)}),
         ("10.89", "alt"): ("| 10.89 | alt 1.13e-10 | 9.11 \\| 9.38 | FLOOR | FLOOR | FLOOR |", {"F-DESI": (9.11, 9.38), "F-flat": None}),
         ("10.76", "canon"): ("| 10.76 | canon | 10.43 \\| 10.69 | 10.36 \\| 10.63 | FLOOR | FLOOR |", {"F-DESI": (10.43, 10.69), "F-flat": (10.36, 10.63)}),
         ("10.76", "alt"): ("| 10.76 | alt | 10.33 \\| 10.60 | 10.24 \\| 10.51 | FLOOR | FLOOR |", {"F-DESI": (10.33, 10.60), "F-flat": (10.24, 10.51)})}
SIG = 248.0 / 2.3548200450309493
def frac(W): return math.erf(W / (math.sqrt(2) * SIG))
LINES, CHECKS = [], []
def P(s=""): print(s, flush=True); LINES.append(str(s))
def check(name, ok, extra=""):
    CHECKS.append((name, bool(ok), extra)); P(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f": {extra}" if extra else "")); return bool(ok)
def save(res):
    json.dump(res, open(os.path.join(HERE, "cia1_a4_results.json"), "w"), indent=1)
    open(os.path.join(HERE, "cia1_a4.out"), "w").write("\n".join(LINES) + "\n")


def main():
    P("CIA1 amendment A4: the sealed prediction, the registered LCDM numbers and the outcome in the telescope's units. Amendment 7b9567c305. No cube is read.")
    P("The governing result (CFG809: [CI](2-1) NOT DETECTED, log M_gas < 11.20, NO SIDE 8 of 8) stands whatever this prints. Nothing here is a test.")
    P("kappa = 1/2 FITTED; one disc excludes no model; no verdict word for any model; not theory closed.")
    q = C.Quiet(); C.verify_frozen(q)
    ok = check("K1 harness's frozen-file and seal checks", not q.failed(), f"{len(q.checks) - len(q.failed())} of {len(q.checks)}")
    plan = open(PLAN, encoding="utf-8").read()
    ok &= check("K1 the four rows of the sealed table are in CFG809's criteria as transcribed", all(t[0] in plan for t in TABLE.values()))
    lit = open(LIT, encoding="utf-8").read()
    ok &= check("K1 the published [CI](2-1) row is in the literature table", "\\CI(2--1) & 270.004 $\\pm$ 0.018 & 0.47 $\\pm$ 0.17" in lit)
    gov = open(GOV).read(); mlim = re.search(r"3-sigma upper limit in a circle of radius R_e = 0.88\": S dv < ([\d.]+) Jy km/s", gov)
    ok &= check("K1 the governing run's limit is in its output", mlim is not None)
    if not ok: save(dict(stopped=True)); sys.exit(2)
    snap0 = C.snapshot(); res = {}
    A1 = json.load(open(os.path.join(HERE, "cia1_a1_results.json"))); A3 = json.load(open(os.path.join(HERE, "cia1_a3_results.json")))
    k = C.mgas_ci21(1.0, G4.Z_LINE, G4.NU_OBS, X=1.9e-5, T=25.0)
    fX = k / C.mgas_ci21(1.0, G4.Z_LINE, G4.NU_OBS, X=3.0e-5, T=25.0); fT = k / C.mgas_ci21(1.0, G4.Z_LINE, G4.NU_OBS, X=1.9e-5, T=40.0)
    check("K2 the conversion reproduces the record: 0.47 Jy km/s is log M_gas 10.81", abs(math.log10(k * 0.47) - 10.81) < 0.005, f"{math.log10(k * 0.47):.3f}")

    # ---- A4-1 predictions as a flux -------------------------------------------------------------------------------------------
    P("\n=== A4-1 The sealed gas requirement as a total [CI](2-1) flux, S_req = M_gas,req / k (plan's conversion: X_CI 1.9e-5, T_ex 25 K) ===")
    P(f"  1 Jy km/s is log M_gas {math.log10(k):.3f}")
    pred = {}
    for lm in ("10.76", "10.89"):
        vals = []; nfl = 0
        for ft in ("canon", "alt"):
            ent = TABLE[(lm, ft)][1]; parts = []
            for m in ("F-DESI", "F-flat"):
                if ent[m] is None: parts.append(f"{m} no gas allowed (FLOOR)"); nfl += 1
                else:
                    s = [10 ** x / k for x in ent[m]]; vals += s; parts.append(f"{m} {s[0]:.3f} | {s[1]:.3f}")
            P(f"  M* {lm} | {ft:5s}: " + "; ".join(parts) + " Jy km/s (R_g = R_d | 1.5 R_d); R-H and L-fb: no gas allowed (FLOOR)")
        pred[lm] = dict(lo=min(vals), hi=max(vals), n=len(vals), n_floor=nfl)
        P(f"  M* {lm}: framework rows ask for {min(vals):.3f} to {max(vals):.3f} Jy km/s ({len(vals)} entries" + (f"; {nfl} framework row FLOOR" if nfl else "") + ")"
          + f"; with X_CI 3.0e-5 {min(vals) * fX:.3f} to {max(vals) * fX:.3f}; at T_ex 40 K {min(vals) * fT:.3f} to {max(vals) * fT:.3f}")
    P(f"  every predicted flux rises by a factor {fX:.3f} with X_CI 3.0e-5 and {fT:.3f} at T_ex 40 K")
    res["pred"] = pred; res["factors"] = dict(X3=fX, T40=fT); res["logk"] = math.log10(k)

    # ---- A4-2 the outcome as measured -------------------------------------------------------------------------------------------
    P("\n=== A4-2 The outcome as measured (no conversion) ===")
    cell = (A1["A1_2"]["P"]["S"], A1["A1_2"]["P"]["sigma"]); wide = (A1["A1_6"]["P"]["S"], A1["A1_6"]["P"]["sigma"]); f124 = frac(124)
    meas = [("candidate cell (0.20\", +-100 km/s), a lower bound on the total", cell[0], cell[1]),
            ("literature-matched cell (0.30\", +-124 km/s), a lower bound on the total", wide[0], wide[1]),
            ("literature-matched cell corrected for the line width", wide[0] / f124, wide[1] / f124),
            ("published unresolved flux (Boogaard et al. 2020)", 0.47, 0.17)]
    for name, S, s in meas: P(f"  {name}: {S:.4f} +- {s:.4f} Jy km/s")
    P(f"  the plan's own aperture (R_e = 0.88\", +-300 km/s): NOT DETECTED, S dv < {mlim.group(1)} Jy km/s")
    pos = []
    for lm in ("10.76", "10.89"):
        lo, hi = pred[lm]["lo"], pred[lm]["hi"]
        for name, S, s in meas:
            if S < lo: w = f"below the range by {lo - S:.3f} ({(lo - S) / s:.2f} of its error)"
            elif S > hi: w = f"above the range by {S - hi:.3f} ({(S - hi) / s:.2f} of its error; {S / hi:.1f} times its top)"
            else: w = "inside the range"
            P(f"  M* {lm}, predicted {lo:.3f} to {hi:.3f}: {name.split(',')[0].split(' (')[0]} {S:.3f} is {w}")
            pos.append(dict(Mstar=lm, name=name, S=S, sigma=s, lo=lo, hi=hi, where=w))
    res["measured"] = [dict(name=n, S=S, sigma=s) for n, S, s in meas]; res["position"] = pos; res["limit"] = float(mlim.group(1))

    # ---- A4-3 speeds and shares ---------------------------------------------------------------------------------------------------
    P("\n=== A4-3 Speeds asked of the baryons at R_e and the share of V_c^2 left to something other than baryons, 1 - V_req^2 / V_c^2 (V_c 206 km/s) ===")
    Vc = C.GS4["Vc"]; vq = A3["vreq"]; sh = {}
    for m in ("F-DESI", "F-flat", "R-H", "L-fb(RAR-eq)", "L-ref", "N0"):
        v = sorted({round(vq[key][m], 6) for key in vq}); s = [1 - x ** 2 / Vc ** 2 for x in v]
        P(f"  {m:14s} asks {min(v):.1f} to {max(v):.1f} km/s; share {min(s):.2f} to {max(s):.2f}")
        sh[m] = dict(vmin=min(v), vmax=max(v), smin=min(s), smax=max(s))
    fw = [sh["F-DESI"], sh["F-flat"]]; lc = [sh["L-fb(RAR-eq)"], sh["L-ref"]]
    P(f"  framework rows together: {min(x['vmin'] for x in fw):.1f} to {max(x['vmax'] for x in fw):.1f} km/s, share {min(x['smin'] for x in fw):.2f} to {max(x['smax'] for x in fw):.2f}")
    P(f"  the two registered LCDM numbers together (feedback scale, published decomposition): {min(x['vmin'] for x in lc):.1f} to {max(x['vmax'] for x in lc):.1f} km/s, share {min(x['smin'] for x in lc):.2f} to {max(x['smax'] for x in lc):.2f}")
    six = [e["reading"] for e in A3["summary"][:6]]; rows = [x for x in A3["rows"] if x["reading"] in six]
    vb = [x["Vbar"] for x in rows]; vd = [x["Vbar"] for x in rows if x["shape"] == "Rg=Rd"]; df = [x["dark_fraction_left"] for x in rows]
    P(f"  measured baryons, 72 branch-readings: {min(vb):.1f} to {max(vb):.1f} km/s ({min(vd):.1f} to {max(vd):.1f} for R_g = R_d); share {min(df):+.2f} to {max(df):+.2f}, negative in {sum(v < 0 for v in df)} of 72")
    res["shares"] = sh; res["measured_share"] = dict(min=min(df), max=max(df), n_negative=sum(v < 0 for v in df))
    check("K5 no frozen file changed during the run", snap0 == C.snapshot())
    res["checks"] = CHECKS; save(res); sys.exit(0 if all(c[1] for c in CHECKS) else 1)


if __name__ == "__main__":
    main()
