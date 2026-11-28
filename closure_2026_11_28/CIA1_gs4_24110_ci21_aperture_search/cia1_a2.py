#!/usr/bin/env python3
"""CIA1 amendment A2 (AMENDMENT_A2.md, commit 1f6c519da2): the published ASPECS fluxes for this galaxy (Boogaard et al. 2020,
1mm.C10: CO(7-6) 0.63 +- 0.17, [CI](2-1) 0.47 +- 0.17 Jy km/s, unresolved) against this lane's numbers, and Reading D, which is
Reading C's code path with the published [CI](2-1) flux taken as the disc's total. No cube is read: every input is a number
this lane already printed, or the literature table in the repository.
    python3 -B cia1_a2.py
Correction to the amendment's wording: A2-1 names "A1-5's literature-matched cell"; that cell is A1-6 (A1-5 is the position check).
POST HOC, INFORMATIONAL. The governing result (CFG809: [CI](2-1) NOT DETECTED, NO SIDE 8 of 8) stands whatever this prints.
kappa = 1/2 FITTED; one disc excludes no model; no verdict word for any model; not theory closed."""
import os, sys, json, math, re
from collections import Counter
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "campaign_fresh_gravity", "CFG942_alma_scoring_readiness"))
sys.argv = [sys.argv[0]]; os.environ.pop("CFG942_KERNEL", None)
import cfg942_common as C
import cfg942_gs4 as G4
import cia1 as L1                                                           # constants only (RG_DUST)

LIT = os.path.join(REPO, "data_assembly", "gs4_24110_lit", "b20", "boogaard-coladder.tex")
PUB = {"CO(7-6)": (0.63, 0.17), "[CI](2-1)": (0.47, 0.17)}                  # Jy km/s, as the table prints them
ROWS = {"CO(7-6)": "&  &  &  & CO(7--6) & 269.106 $\\pm$ 0.018 & 0.63 $\\pm$ 0.17 &", "[CI](2-1)": "&  &  &  & \\CI(2--1) & 270.004 $\\pm$ 0.018 & 0.47 $\\pm$ 0.17 &"}
SIG = 248.0 / 2.3548200450309493
def frac(W): return math.erf(W / (math.sqrt(2) * SIG))                      # share of a Gaussian of FWHM 248 km/s inside +-W
LINES, CHECKS = [], []
def P(s=""): print(s, flush=True); LINES.append(str(s))
def check(name, ok, extra=""):
    CHECKS.append((name, bool(ok), extra)); P(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f": {extra}" if extra else "")); return bool(ok)
def lgm(S, X=1.9e-5, T=25.0): return math.log10(C.mgas_ci21(S, G4.Z_LINE, G4.NU_OBS, X=X, T=T))
def save(res):
    json.dump(res, open(os.path.join(HERE, "cia1_a2_results.json"), "w"), indent=1)
    open(os.path.join(HERE, "cia1_a2.out"), "w").write("\n".join(LINES) + "\n")


def reading(tag, S, s, Rq, shapes, show=True):
    """Reading C's loop (cia1_a1.py, lines under 'Reading C'), copied without change; returns sides, robustness, rows."""
    lm_ = lgm(S); route = dict(logMgas=lm_, sig_flux_dex=0.4343 * s / S, detected=True); cnt = Counter(); rob = Counter(); rc = []
    for lm in C.GS4["lmstars"]:
        for shn, Rg in shapes.items():
            for f in C.FOOTS:
                rw = [G4.delta_v(route, f"{f}|{mm}", lm, Rg) for mm in C.MODELS]; sd = G4.side(rw); cnt[sd] += 1
                oth = {o: [G4.delta_v(Rq[o], f"{f}|{mm}", lm, Rg) for mm in C.MODELS] for o in ("CO43 r41 0.37", "D alphaCO 4.36")}
                for k, x in enumerate(rw):
                    rob["ROBUST" if all(G4.tense(oth[o][k]["wording"]) == G4.tense(x["wording"]) for o in oth) else "NOT ROBUST"] += 1
                rc.append(dict(flux=tag, Mstar=lm, shape=shn, foot=f, side=sd, rows=[dict(model=x["model"], Delta=x["Delta"], sigma=x["sigma"], wording=x["wording"]) for x in rw]))
                if show and shn != "Rg=1.5Rd":
                    P(f"    {tag[:34]:34s} | M* {lm} | {shn:8s} | {f}: " + ", ".join(f"{x['model']} {x['Delta']:+.2f}+-{x['sigma']:.2f} {'T' if G4.tense(x['wording']) else 'C'}" for x in rw) + f" => {sd}")
    return lm_, dict(cnt), dict(rob), rc


def main():
    P("CIA1 amendment A2: the published ASPECS fluxes against this lane's numbers, and Reading D. Amendment 1f6c519da2. No cube is read.")
    P("The governing result (CFG809: [CI](2-1) NOT DETECTED, log M_gas < 11.20, NO SIDE 8 of 8) stands whatever this prints.")
    P("kappa = 1/2 FITTED; one disc excludes no model; no verdict word for any model; not theory closed.")
    lit = open(LIT, encoding="utf-8").read()
    ok = check("K1 the two published rows are in the literature table as quoted", all(r in lit for r in ROWS.values()))
    q = C.Quiet(); C.verify_frozen(q); ok &= check("K1 harness's frozen-file and seal checks", not q.failed(), f"{len(q.checks) - len(q.failed())} of {len(q.checks)}")
    if not ok: save(dict(stopped=True)); sys.exit(2)
    snap0 = C.snapshot(); res = {}
    A1 = json.load(open(os.path.join(HERE, "cia1_a1_results.json"))); CO = json.load(open(os.path.join(HERE, "cia1_co76_results.json")))
    co_out = open(os.path.join(HERE, "cia1_co76.out")).read()

    # ---- A2-1 flux cross-checks ----------------------------------------------------------------------------------------------------
    P("\n=== A2-1 flux cross-checks (information, no label) ===")
    P(f"  share of a Gaussian line of FWHM 248 km/s inside the window: +-100 km/s {frac(100):.3f}; +-124 km/s {frac(124):.3f}")
    def row(line, name, S, s, W):
        Sp, sp = PUB[line]; fr = frac(W); d = (S - Sp) / math.hypot(s, sp); dc = (S / fr - Sp) / math.hypot(s / fr, sp)
        P(f"  {line:9s} {name:44s} S dv {S:+.4f} +- {s:.4f}; published {Sp:.2f} +- {sp:.2f}; difference {d:+.2f} combined sigma; corrected for the window {S / fr:+.4f} +- {s / fr:.4f}, difference {dc:+.2f}")
        return dict(line=line, cell=name, S=S, sigma=s, W=W, diff_sigma=d, S_corr=S / fr, sigma_corr=s / fr, diff_sigma_corr=dc)
    x = []
    r = CO["rule"]["A1-1 lattice (19 px, 2.0-7.0\")"]; x.append(row("CO(7-6)", "the rule's cell (0.20\", +-100)", r["S"], r["sigma"], 100))
    x.append(row("CO(7-6)", "literature-matched cell (0.30\", +-124)", CO["lit"]["S"], CO["lit"]["sigma"], 124))
    g = re.search(r"aperture growth at C1, \|v\| <= 100: (.*)", co_out).group(1)
    for rad, S, sn in re.findall(r'([\d.]+)" ([+-][\d.]+) \(S/N ([+-][\d.]+)\)', g):
        if rad in ("0.30", "0.50", "0.88"): x.append(row("CO(7-6)", f"aperture growth ({rad}\", +-100)", float(S), float(S) / float(sn), 100))
    for md in ("P", "E"):
        x.append(row("[CI](2-1)", f"candidate cell, mode {md} (0.20\", +-100)", A1["A1_2"][md]["S"], A1["A1_2"][md]["sigma"], 100))
        x.append(row("[CI](2-1)", f"literature-matched cell A1-6, mode {md} (0.30\", +-124)", A1["A1_6"][md]["S"], A1["A1_6"][md]["sigma"], 124))
    rp = PUB["CO(7-6)"][0] / PUB["[CI](2-1)"][0]; erp = rp * math.hypot(PUB["CO(7-6)"][1] / PUB["CO(7-6)"][0], PUB["[CI](2-1)"][1] / PUB["[CI](2-1)"][0])
    P(f"  flux ratio CO(7-6) / [CI](2-1): this lane's cell {CO['ratio_CO76_CI21']:.2f}; published {rp:.2f} +- {erp:.2f}")
    P(f"  the candidate cell holds {A1['A1_2']['P']['S'] / PUB['[CI](2-1)'][0]:.2f} of the published [CI](2-1) flux as measured ({A1['A1_2']['P']['S'] / frac(100) / PUB['[CI](2-1)'][0]:.2f} after the window correction)")
    res["A2_1"] = dict(rows=x, ratio_cell=CO["ratio_CO76_CI21"], ratio_published=rp, ratio_published_err=erp)

    # ---- A2-2 Reading D --------------------------------------------------------------------------------------------------------------
    shapes = {"Rg=Rd": G4.RD, "Rg=1.5Rd": 1.5 * G4.RD, "Rg=dust": L1.RG_DUST}
    Rq = G4.routes_from(dict(CI21=dict(logMgas={"1.9e-5": 0.0, "3.0e-5": 0.0}, sig_flux_dex=0.0, detected=False)))
    Sp, sp = A1["A1_2"]["P"]["S"], A1["A1_2"]["P"]["sigma"]
    _, cnt0, rob0, rc0 = reading("candidate cell as measured (mode P)", Sp, sp, Rq, shapes, show=False)
    old = [e for e in A1["reading_C"] if e["flux"] == "candidate cell as measured (mode P)"]
    same = len(old) == len(rc0) and all(a["side"] == b["side"] and all(abs(p["Delta"] - q_["Delta"]) < 1e-12 and p["wording"] == q_["wording"] for p, q_ in zip(a["rows"], b["rows"])) for a, b in zip(old, rc0))
    P("\n=== A2-2 READING D (POST HOC, 'AS IF THE PUBLISHED FLUX WERE THE DISC'S TOTAL'; the governing score remains NO SIDE; no model is described as supported or disfavoured) ===")
    if not check("K2 the copied code path reproduces Reading C for the candidate cell (12 sides, 48 rows, every Delta and wording)", same, f"sides {cnt0}; robustness {rob0}"):
        save(res); sys.exit(1)
    Spub, spub = PUB["[CI](2-1)"]; rd = []; summ = []
    for tag, S in ((f"published [CI](2-1) flux {Spub:.2f}", Spub), (f"published minus its error, {Spub - spub:.2f}", Spub - spub), (f"published plus its error, {Spub + spub:.2f}", Spub + spub)):
        lm_, cnt, rob, rc = reading(tag, S, spub, Rq, shapes); rd += rc
        P(f"  {tag}: S dv {S:.4f} +- {spub:.4f} Jy km/s -> log M_gas {lm_:.2f} (X_CI 1.9e-5, T_ex 25 K) / {lgm(S, X=3.0e-5):.2f} (3.0e-5) / {lgm(S, T=40.0):.2f} (T_ex 40 K); "
          f"sides over 2 M* x 3 shapes x 2 footings: {cnt}; per-model robustness against CO43 and dust: {rob}")
        summ.append(dict(flux=tag, S=S, sigma=spub, logMgas=lm_, logMgas_X3=lgm(S, X=3.0e-5), logMgas_T40=lgm(S, T=40.0), sides=cnt, robustness=rob))
    P("  (C = consistent with, T = in tension with, by the governing wording and FLOOR rules. A positive Delta means the baryons give more speed than the model's requirement.")
    P("   FRAMEWORK SIDE means only: a framework row is not in tension while the a0-proportional-to-H(z) row is. One disc excludes no model.)")
    P(f"  for comparison, Reading C (candidate cell, mode P): sides {cnt0}; robustness {rob0}")
    res["reading_D"] = rd; res["reading_D_summary"] = summ; res["reading_C_reproduced"] = dict(sides=cnt0, robustness=rob0)

    # ---- implied acceleration ---------------------------------------------------------------------------------------------------------
    KPC = 3.0856775814913673e19; Vc = C.GS4["Vc"]; gobs = (Vc * 1e3) ** 2 / (G4.RE * KPC); ia = []
    P("\n=== A2-2 implied acceleration scale, a0 = g_obs (V_c^2 / V_bar^2 - 1) at R_e (illustration; negative means the baryons alone exceed the measured speed) ===")
    P("  M*     [CI](2-1) flux      log M_gas   V_bar [km/s]   a0 implied [1e-10]   at M* -0.2 dex   at M* +0.2 dex")
    for lm in C.GS4["lmstars"]:
        for S in (Spub, Spub - spub, Spub + spub):
            lg = lgm(S)
            def a0(dm):
                vb2 = G4.v2s(lm + dm) + G4.v2g(lg, G4.RD); return gobs * (Vc ** 2 / vb2 - 1), math.sqrt(vb2)
            a, vb = a0(0.0); hi, _ = a0(-0.2); lo, _ = a0(+0.2)
            P(f"  {lm}  {S:.2f} Jy km/s        {lg:.2f}        {vb:6.1f}          {a * 1e10:+6.2f}            {hi * 1e10:+6.2f}           {lo * 1e10:+6.2f}")
            ia.append(dict(Mstar=lm, S=S, logMgas=lg, Vbar=vb, a0=a, a0_Mstar_minus=hi, a0_Mstar_plus=lo))
    lo = min(r_["a0_Mstar_plus"] for r_ in ia); hi = max(r_["a0_Mstar_minus"] for r_ in ia)
    P(f"  with the published flux and its error, both stellar masses and the 0.2 dex stellar systematic: a0 implied from {lo * 1e10:+.2f}e-10 to {hi * 1e10:+.2f}e-10 m/s^2 (measured speed {Vc:.0f} km/s)")
    res["implied_a0"] = ia; res["implied_a0_range"] = [lo, hi]
    check("K5 no frozen file changed during the run", snap0 == C.snapshot())
    res["checks"] = CHECKS; save(res); sys.exit(0)


if __name__ == "__main__":
    main()
