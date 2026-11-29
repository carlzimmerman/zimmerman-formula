#!/usr/bin/env python3
"""CIA1 amendment A3 (AMENDMENT_A3.md, commit 1c02fb6c2d): the four sealed rows with the 2 sigma rule and the FLOOR rule shown
apart; the sealed LCDM reference (CFG571: RC100's dark fraction at R_e, 0.56, "not a kill line") as a row L-ref; the
zero-acceleration row N0 (not a sealed row, not any model's prediction); and the nearest row per branch. No cube is read: every
input is a number this lane already printed.
    python3 -B cia1_a3.py
POST HOC, INFORMATIONAL. The governing result (CFG809: [CI](2-1) NOT DETECTED, NO SIDE 8 of 8) stands whatever this prints.
kappa = 1/2 FITTED; one disc excludes no model; no verdict word for any model; not theory closed."""
import os, sys, json, math
from collections import Counter
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "campaign_fresh_gravity", "CFG942_alma_scoring_readiness"))
sys.argv = [sys.argv[0]]; os.environ.pop("CFG942_KERNEL", None)
import cfg942_common as C
import cfg942_gs4 as G4
import cia1 as L1                                                           # constants only (RG_DUST)

FDM_REF = 0.56                                                              # CFG571 criteria: RC100's f_DM(Re) for this disc
LMBAR_REF = 10.76                                                           # RC100's total baryon mass for this disc (same table row)
SIG = 248.0 / 2.3548200450309493
def frac(W): return math.erf(W / (math.sqrt(2) * SIG))
LINES, CHECKS = [], []
def P(s=""): print(s, flush=True); LINES.append(str(s))
def check(name, ok, extra=""):
    CHECKS.append((name, bool(ok), extra)); P(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f": {extra}" if extra else "")); return bool(ok)
def lgm(S, X=1.9e-5, T=25.0): return math.log10(C.mgas_ci21(S, G4.Z_LINE, G4.NU_OBS, X=X, T=T))
def w2(D, s): return "consistent with" if abs(D) <= 2 * s else "in tension with"
def save(res):
    json.dump(res, open(os.path.join(HERE, "cia1_a3_results.json"), "w"), indent=1)
    open(os.path.join(HERE, "cia1_a3.out"), "w").write("\n".join(LINES) + "\n")

SEALED = list(C.MODELS); EXTRA = ["L-ref", "N0"]; REGISTERED = SEALED + ["L-ref"]; ALL = SEALED + EXTRA


def branch_rows(route, lm, Rg, f, Vc):
    """the four sealed rows by the governing delta_v, unchanged; L-ref and N0 with the same baryons, sigma and 2 sigma wording"""
    rw = [G4.delta_v(route, f"{f}|{mm}", lm, Rg) for mm in SEALED]
    s = rw[0]["sigma"]; vb2 = G4.v2s(lm) + G4.v2g(route["logMgas"], Rg)
    out = [dict(model=x["model"], Delta=x["Delta"], sigma=x["sigma"], w2=x["wording_dv"], wfloor=x["wording"], floor=bool(x["floor"])) for x in rw]
    for name, vr in (("L-ref", (1 - FDM_REF) * Vc ** 2), ("N0", Vc ** 2)):
        D = math.log10(vb2 / vr); out.append(dict(model=name, Delta=D, sigma=s, w2=w2(D, s), wfloor=w2(D, s), floor=False))
    same_sigma = all(abs(x["sigma"] - s) < 1e-12 for x in rw)
    # Delta of a sealed row is log10(V_bar^2 / V_req^2) with the same V_bar^2: recover V_req and cross-check V_bar
    vreq = {x["model"]: math.sqrt(vb2 / 10 ** x["Delta"]) for x in out}
    return out, vb2, s, same_sigma, vreq


def main():
    P("CIA1 amendment A3: the sealed rows side by side, the sealed LCDM reference, and the zero-acceleration row. Amendment 1c02fb6c2d. No cube is read.")
    P("The governing result (CFG809: [CI](2-1) NOT DETECTED, log M_gas < 11.20, NO SIDE 8 of 8) stands whatever this prints.")
    P("kappa = 1/2 FITTED; one disc excludes no model; no verdict word for any model; not theory closed.")
    q = C.Quiet(); C.verify_frozen(q)
    if not check("K1 harness's frozen-file and seal checks", not q.failed(), f"{len(q.checks) - len(q.failed())} of {len(q.checks)}"):
        save(dict(stopped=True)); sys.exit(2)
    crit = open(os.path.join(REPO, "campaign_fresh_gravity", "CFG571_prereg_proprietary_alma", "FROZEN_CRITERIA.md"), encoding="utf-8").read()
    tab = open(os.path.join(REPO, "real_research", "data", "rc100_nestorshachar2023_table3_CORRECTED.csv")).read()
    ok = check("K1 the sealed reference is in CFG571's criteria as quoted", "RC100's f_DM(Re) = 0.56" in crit and "not a kill line" in crit)
    ok &= check("K1 the source table's row for this disc reads baryons 10.76, R_e 7.39, dark fraction 0.56, V_c 206", "GS3 15675,2.0,10.76,7.39,0.56,206," in tab)
    if not ok: save(dict(stopped=True)); sys.exit(2)
    snap0 = C.snapshot(); res = {}
    A1 = json.load(open(os.path.join(HERE, "cia1_a1_results.json"))); A2 = json.load(open(os.path.join(HERE, "cia1_a2_results.json")))
    Vc = C.GS4["Vc"]; shapes = {"Rg=Rd": G4.RD, "Rg=1.5Rd": 1.5 * G4.RD, "Rg=dust": L1.RG_DUST}
    Sp, sp = A1["A1_2"]["P"]["S"], A1["A1_2"]["P"]["sigma"]; Se, se = A1["A1_2"]["E"]["S"], A1["A1_2"]["E"]["sigma"]; fr = frac(100)
    TAGC = ("candidate cell as measured (mode P)", "candidate cell as measured (mode E)", "mode P, corrected for a 248 km/s FWHM line (fraction 0.658 inside the window)")
    READ = [("Reading C | " + TAGC[0], Sp, sp, {}, TAGC[0]), ("Reading C | " + TAGC[1], Se, se, {}, TAGC[1]),
            ("Reading C | " + TAGC[2], Sp / fr, sp / fr, {}, TAGC[2]),
            ("Reading D | published minus its error, 0.30", 0.30, 0.17, {}, "published minus its error, 0.30"),
            ("Reading D | published [CI](2-1) flux 0.47", 0.47, 0.17, {}, "published [CI](2-1) flux 0.47"),
            ("Reading D | published plus its error, 0.64", 0.64, 0.17, {}, "published plus its error, 0.64"),
            ("Reading D | 0.47 with X_CI 3.0e-5 (a branch of the plan)", 0.47, 0.17, dict(X=3.0e-5), None),
            ("Reading D | 0.47 at T_ex 40 K (information only in the plan)", 0.47, 0.17, dict(T=40.0), None)]
    stored = {}
    for e in A1["reading_C"] + A2["reading_D"]:
        stored[(e["flux"], e["Mstar"], e["shape"], e["foot"])] = e["rows"]

    # ---- sealed requirements in speed, for orientation -----------------------------------------------------------------------------
    P("\n=== The speed each row asks of the baryons at R_e (V_c 206 km/s), from the sealed numbers ===")
    probe = dict(logMgas=10.5, sig_flux_dex=0.1, detected=True); vq = {}
    for lm in C.GS4["lmstars"]:
        for f in C.FOOTS:
            _, _, _, _, vreq = branch_rows(probe, lm, G4.RD, f, Vc); vq[f"{lm}|{f}"] = vreq
            P(f"  M* {lm} | {f:15s}: " + ", ".join(f"{m} {vreq[m]:.1f}" for m in ALL) + f" km/s; stars alone give {math.sqrt(G4.v2s(lm)):.1f}")
    P("  (a row is FLOOR when the stars alone already exceed what it asks: that is why R-H and L-fb are FLOOR in all four sealed rows.)")
    vref = math.sqrt(G4.v2s(LMBAR_REF)); fdm_geo = 1 - vref ** 2 / Vc ** 2
    P(f"  geometry check on L-ref: the reference's own baryon mass, 10^{LMBAR_REF}, as one thin Freeman disc of this lane gives {vref:.1f} km/s, a dark fraction of {fdm_geo:.2f}"
      f" against the published {FDM_REF}; the difference is the disc geometry and is small beside the offsets below.")
    res["vreq"] = vq; res["geometry_check"] = dict(V=vref, fdm=fdm_geo)

    # ---- A3-1 to A3-4 ------------------------------------------------------------------------------------------------------------------
    P("\n=== A3-1 to A3-4 (POST HOC; Delta = log10(V_bar^2 / V_required^2), positive = the baryons give more speed than the row asks; 'T' = in tension) ===")
    allrows, summ, repro, sig_ok = [], [], [], True
    for tag, S, s, kw, key in READ:
        lg = lgm(S, **kw); route = dict(logMgas=lg, sig_flux_dex=0.4343 * s / S, detected=True)
        per = {m: [] for m in ALL}; near_all, near_reg = Counter(), Counter(); fdm = []; need = []
        for lm in C.GS4["lmstars"]:
            for shn, Rg in shapes.items():
                for f in C.FOOTS:
                    rows, vb2, sg, same, _ = branch_rows(route, lm, Rg, f, Vc); sig_ok &= same
                    if key is not None:
                        old = stored[(key, lm, shn, f)]
                        repro.append(all(abs(a["Delta"] - b["Delta"]) < 1e-12 and abs(a["sigma"] - b["sigma"]) < 1e-12 and a["wfloor"] == b["wording"] for a, b in zip(rows[:4], old)))
                    for x in rows: per[x["model"]].append(x)
                    z = {x["model"]: abs(x["Delta"]) / x["sigma"] for x in rows}
                    na = min(ALL, key=lambda m: z[m]); nr = min(REGISTERED, key=lambda m: z[m]); near_all[na] += 1; near_reg[nr] += 1
                    fd = 1 - vb2 / Vc ** 2; fdm.append(fd)
                    left = (1 - FDM_REF) * Vc ** 2 - G4.v2g(lg, Rg)                 # what L-ref leaves for the stars
                    lneed = math.log10(left / G4.v2s(0.0)) if left > 0 else None; need.append(lneed)
                    allrows.append(dict(reading=tag, logMgas=lg, Mstar=lm, shape=shn, foot=f, Vbar=math.sqrt(vb2), dark_fraction_left=fd,
                                        Mstar_needed_by_Lref=lneed, nearest_all=na, nearest_registered=nr, rows=rows))
        P(f"\n  {tag}: S dv {S:.4f} +- {s:.4f} Jy km/s -> log M_gas {lg:.2f}")
        ent = dict(reading=tag, S=S, sigma=s, logMgas=lg, rows={})
        for m in ALL:
            D = [x["Delta"] for x in per[m]]; Z = [x["Delta"] / x["sigma"] for x in per[m]]
            t2 = sum(x["w2"].startswith("in tension") for x in per[m]); tf = sum(x["wfloor"].startswith("in tension") for x in per[m]); nf = sum(x["floor"] for x in per[m])
            lab = {"L-ref": "L-ref (sealed LCDM reference, not a kill line)", "N0": "N0 (zero extra acceleration; NOT a sealed row)"}.get(m, m)
            P(f"    {lab:50s} Delta {min(D):+.2f} to {max(D):+.2f} dex; Delta/sigma {min(Z):+.2f} to {max(Z):+.2f}; T by 2 sigma alone {t2:2d} of 12"
              + (f"; T with the FLOOR rule {tf:2d} of 12 (FLOOR in {nf})" if m in SEALED else ""))
            ent["rows"][m] = dict(Dmin=min(D), Dmax=max(D), Zmin=min(Z), Zmax=max(Z), T_2sigma=t2, T_floor=tf, n_floor=nf)
        nn = [x for x in need if x is not None]
        P(f"    dark fraction the measured baryons leave at R_e, 1 - V_bar^2/V_c^2: {min(fdm):+.2f} to {max(fdm):+.2f} (sealed reference {FDM_REF}; negative = the baryons alone exceed the measured speed)")
        P(f"    stellar mass L-ref would need with this gas: " + (f"log M* {min(nn):.2f} to {max(nn):.2f} in {len(nn)} of 12 branches" if nn else "none in any branch")
          + (f"; in {12 - len(nn)} the gas alone exceeds what L-ref allows" if len(nn) < 12 else "") + f" (published: {C.GS4['lmstars'][1]} and {C.GS4['lmstars'][0]})")
        fw_all = sum(near_all[m] for m in C.FRAMEWORK); fw_reg = sum(near_reg[m] for m in C.FRAMEWORK)
        P(f"    nearest row by |Delta|/sigma, all six rows: {dict(near_all)} -> a framework row in {fw_all} of 12")
        P(f"    nearest row, registered rows only (four sealed + L-ref): {dict(near_reg)} -> a framework row in {fw_reg} of 12")
        ent.update(dark_fraction=[min(fdm), max(fdm)], Mstar_needed=[min(nn), max(nn)] if nn else None, n_Lref_possible=len(nn),
                   nearest_all=dict(near_all), nearest_registered=dict(near_reg), framework_nearest_all=fw_all, framework_nearest_registered=fw_reg)
        summ.append(ent)
    P()
    check("K2 the four sealed rows reproduce the record's Reading C and Reading D (every Delta, sigma and wording)", len(repro) == 72 and all(repro), f"{sum(repro)} of {len(repro)} branches")
    check("K3 sigma is the same for every row of a branch (it does not depend on the model)", sig_ok)

    # ---- totals over the six readings already in the record ---------------------------------------------------------------------------
    P("\n=== Totals over the six readings already in the record (72 branch-readings; the two labelled conversion routes are not counted) ===")
    six = summ[:6]; tot = {}
    for m in ALL:
        t2 = sum(e["rows"][m]["T_2sigma"] for e in six); tf = sum(e["rows"][m]["T_floor"] for e in six)
        zmin = min(e["rows"][m]["Zmin"] for e in six); zmax = max(e["rows"][m]["Zmax"] for e in six)
        P(f"  {m:14s} T by 2 sigma alone {t2:2d} of 72" + (f"; with the FLOOR rule {tf:2d} of 72" if m in SEALED else " " * 31) + f"; Delta/sigma from {zmin:+.2f} to {zmax:+.2f}")
        tot[m] = dict(T_2sigma=t2, T_floor=tf, Zmin=zmin, Zmax=zmax)
    na = Counter(); nr = Counter()
    for e in six: na.update(e["nearest_all"]); nr.update(e["nearest_registered"])
    P(f"  nearest row, all six rows: {dict(na)}")
    P(f"  nearest row, registered rows only: {dict(nr)}")
    P("  (L-ref is the authors' halo decomposition with their gas assumption; the seal calls it 'not a kill line' and no side is derived from it.")
    P("   N0 is not a sealed row and is not what any model in the seal predicts; where it is nearest, the errors allow no extra acceleration at all.)")
    res.update(summary=summ, totals=tot, nearest_all=dict(na), nearest_registered=dict(nr), rows=allrows)
    check("K5 no frozen file changed during the run", snap0 == C.snapshot())
    res["checks"] = CHECKS; save(res); sys.exit(0 if all(c[1] for c in CHECKS) else 1)


if __name__ == "__main__":
    main()
