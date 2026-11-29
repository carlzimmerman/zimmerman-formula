#!/usr/bin/env python3
"""CIA1 amendment A5 (AMENDMENT_A5.md, commit 80708c006a): the third published stellar mass (ASPECS, log M_star 11.10; a
reported-only branch, not a sealed one), and arithmetic on what was already published about this disc and its class
(LITERATURE_LOOKUP_2026-11-28.md). No cube is read.
    python3 -B cia1_a5.py
POST HOC; nothing here is a test. The governing result (CFG809: [CI](2-1) NOT DETECTED, NO SIDE 8 of 8) stands whatever this
prints. kappa = 1/2 FITTED; one disc excludes no model; no verdict word for any model; not theory closed."""
import os, sys, json, math
from collections import Counter
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "campaign_fresh_gravity", "CFG942_alma_scoring_readiness"))
sys.argv = [sys.argv[0]]; os.environ.pop("CFG942_KERNEL", None)
import cfg942_common as C
import cfg942_gs4 as G4
import cia1 as L1

LM3 = 11.10                                                                 # ASPECS (Boogaard+2020: 11.1 +- 0.1; Aravena+2020: 12.6e10)
FDM_REF = 0.56
SEALED = list(C.MODELS); ALL = SEALED + ["L-ref", "N0"]; REGISTERED = SEALED + ["L-ref"]
LIT = os.path.join(REPO, "data_assembly", "gs4_24110_lit", "b20", "boogaard-coladder.tex")
LOOK = os.path.join(HERE, "LITERATURE_LOOKUP_2026-11-28.md")
# look-up record values (see LITERATURE_LOOKUP_2026-11-28.md for how each was read)
ARAVENA = {"M_Mol,SED": 3.2e10, "M_Mol,RJ": 4.8e10}; SFR, DMS = 109.0, -0.20
TAC = dict(A=0.09, B=-0.62, C=-0.44, D=0.09)
MILGROM = [("COS4 01351", 2.8, 0.26, 0.22), ("D3a 6397", 3.5, 0.22, 0.18), ("GS4 43501", 3.6, 0.22, 0.17),
           ("zC 406690", 4.4, 0.18, 0.14), ("zC 400569", 10.8, 0.08, 0.04), ("D3a 15504", 4.0, 0.20, 0.16)]
A0_M = 1.2e-10
SIGL = 248.0 / 2.3548200450309493
def frac(W): return math.erf(W / (math.sqrt(2) * SIGL))
LINES, CHECKS = [], []
def P(s=""): print(s, flush=True); LINES.append(str(s))
def check(name, ok, extra=""):
    CHECKS.append((name, bool(ok), extra)); P(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f": {extra}" if extra else "")); return bool(ok)
def lgm(S, X=1.9e-5, T=25.0): return math.log10(C.mgas_ci21(S, G4.Z_LINE, G4.NU_OBS, X=X, T=T))
def w2(D, s): return "consistent with" if abs(D) <= 2 * s else "in tension with"
def save(res):
    json.dump(res, open(os.path.join(HERE, "cia1_a5_results.json"), "w"), indent=1)
    open(os.path.join(HERE, "cia1_a5.out"), "w").write("\n".join(LINES) + "\n")
def zeta_a(x): return 1.0 / (1.0 + x)                                       # mu = x/(1+x): g_N = g x/(1+x)
def zeta_b(x):                                                              # nu = 1/(1-exp(-sqrt(y))), y = g_N/a0, g = g_N nu
    lo, hi = 1e-9, 1e3
    for _ in range(300):
        y = 0.5 * (lo + hi)
        if y / (1 - math.exp(-math.sqrt(y))) < x: lo = y
        else: hi = y
    return 1 - y / x


def main():
    P("CIA1 amendment A5: the third published stellar mass, and what was already published about this disc. Amendment 80708c006a. No cube is read.")
    P("The governing result (CFG809: [CI](2-1) NOT DETECTED, log M_gas < 11.20, NO SIDE 8 of 8) stands whatever this prints. Nothing here is a test.")
    P("kappa = 1/2 FITTED; one disc excludes no model; no verdict word for any model; not theory closed.")
    q = C.Quiet(); C.verify_frozen(q)
    ok = check("K1 harness's frozen-file and seal checks", not q.failed(), f"{len(q.checks) - len(q.failed())} of {len(q.checks)}")
    lit = open(LIT, encoding="utf-8").read()
    ok &= check("K1 Boogaard et al.'s table in this repository gives 1mm.C10 log M_star 11.1 +- 0.1, log SFR 2.04 +- 0.10 at z 1.997",
                "1mm.C10             & \\nodata  & \\nodata & 1.997 & $11.1 \\pm 0.1$ & $2.04 \\pm 0.10$" in lit)
    look = open(LOOK, encoding="utf-8").read()
    ok &= check("K1 the look-up record holds the values used here", all(s in look for s in (
        "SFR 109 (-11/+11) Msun/yr", "M_stars 12.6 (-1.3/+1.3) e10 Msun", "Delta_MS -0.20 +- 0.10", "M_Mol,SED 3.2 (-1.0/+0.8) e10 Msun", "M_Mol,RJ 4.8 +- 0.5 e10 Msun",
        "At +0.09 +- 0.05 | Bt -0.62 +- 0.13 | Ct -0.44 +- 0.04 | Dt +0.09 +- 0.05", "COS4 01351 0.854 2.8 0.26 0.22", "zC 400569 2.242 10.8 0.08 0.04")))
    ok &= check("K1 the published stellar mass and star-formation rate agree between the two papers", abs(math.log10(12.6e10) - 11.1) < 0.005 and abs(math.log10(SFR) - 2.04) < 0.005,
                f"log10(12.6e10) = {math.log10(12.6e10):.3f}, log10(109) = {math.log10(SFR):.3f}")
    if not ok: save(dict(stopped=True)); sys.exit(2)
    snap0 = C.snapshot(); res = {}
    A1 = json.load(open(os.path.join(HERE, "cia1_a1_results.json")))
    Vc = C.GS4["Vc"]; shapes = {"Rg=Rd": G4.RD, "Rg=1.5Rd": 1.5 * G4.RD, "Rg=dust": L1.RG_DUST}
    same = all(abs(G4.vreq2(f"{f}|{m}", 10.89) - G4.vreq2(f"{f}|{m}", 10.76)) < 1e-6 * Vc ** 2 for f in C.FOOTS for m in SEALED)
    check("K2 the speed each sealed row asks is the same at both sealed stellar masses (it does not depend on the stellar mass)", same)

    # ---- A5-1 the third stellar mass ---------------------------------------------------------------------------------------------
    P(f"\n=== A5-1 Branch M_star {LM3:.2f} (ASPECS; reported only, NOT a sealed branch) ===")
    vs = {lm: math.sqrt(G4.v2s(lm)) for lm in (10.76, 10.89, LM3)}
    P("  the stars alone give at R_e: " + "; ".join(f"M* {lm:.2f} {v:.1f} km/s" for lm, v in vs.items()) + f"; measured circular speed {Vc:.0f} km/s")
    P(f"  at M* {LM3:.2f} the stars alone exceed the measured speed by {vs[LM3] - Vc:.1f} km/s, {math.log10(vs[LM3] ** 2 / Vc ** 2):+.3f} dex in V^2; the share of V_c^2 they leave is {1 - vs[LM3] ** 2 / Vc ** 2:+.2f}")
    Sp, sp = A1["A1_2"]["P"]["S"], A1["A1_2"]["P"]["sigma"]; Se, se = A1["A1_2"]["E"]["S"], A1["A1_2"]["E"]["sigma"]; fr = frac(100)
    READ = [("Reading C | candidate cell (mode P)", Sp, sp), ("Reading C | candidate cell (mode E)", Se, se), ("Reading C | mode P, corrected for the line width", Sp / fr, sp / fr),
            ("Reading D | published minus its error, 0.30", 0.30, 0.17), ("Reading D | published flux 0.47", 0.47, 0.17), ("Reading D | published plus its error, 0.64", 0.64, 0.17)]
    per = {m: [] for m in ALL}; near = Counter(); nearr = Counter(); shares = []; rows = []
    for tag, S, s in READ:
        g = lgm(S); sg = math.hypot(0.4343 * s / S, 0.2)
        for shn, Rg in shapes.items():
            fb = lambda dg, dm: math.log10(G4.v2s(LM3 + dm) + G4.v2g(g + dg, Rg))
            sig = 0.5 * math.hypot(fb(sg, 0) - fb(-sg, 0), fb(0, 0.2) - fb(0, -0.2)); vb2 = 10 ** fb(0, 0)
            for f in C.FOOTS:
                vr = {m: G4.vreq2(f"{f}|{m}", 10.89) for m in SEALED}; vr["L-ref"] = (1 - FDM_REF) * Vc ** 2; vr["N0"] = Vc ** 2
                z = {}
                for m in ALL:
                    D = math.log10(vb2 / vr[m]); fl = G4.v2s(LM3) >= vr[m]
                    per[m].append(dict(D=D, s=sig, t=w2(D, sig).startswith("in tension"), floor=fl)); z[m] = abs(D) / sig
                near[min(ALL, key=lambda m: z[m])] += 1; nearr[min(REGISTERED, key=lambda m: z[m])] += 1
                shares.append(1 - vb2 / Vc ** 2); rows.append(dict(reading=tag, shape=shn, foot=f, Vbar=math.sqrt(vb2), sigma=sig))
    n = len(shares)
    for m in ALL:
        D = [x["D"] for x in per[m]]; Z = [x["D"] / x["s"] for x in per[m]]
        lab = {"L-ref": "L-ref (sealed LCDM reference)", "N0": "N0 (zero extra acceleration; not sealed)"}.get(m, m)
        P(f"    {lab:42s} FLOOR (stars alone already exceed it) in {sum(x['floor'] for x in per[m]):2d} of {n}; Delta {min(D):+.2f} to {max(D):+.2f} dex; Delta/sigma {min(Z):+.2f} to {max(Z):+.2f}; T by 2 sigma alone {sum(x['t'] for x in per[m]):2d} of {n}")
    vb = [r["Vbar"] for r in rows]
    P(f"  the baryons give {min(vb):.1f} to {max(vb):.1f} km/s; the share of V_c^2 they leave is {min(shares):+.2f} to {max(shares):+.2f}, negative in {sum(v < 0 for v in shares)} of {n}")
    P(f"  nearest row by |Delta|/sigma, all six rows: {dict(near)}; registered rows only: {dict(nearr)}")
    res["A5_1"] = dict(vstars=vs, rows={m: dict(n_floor=sum(x["floor"] for x in per[m]), T=sum(x["t"] for x in per[m]), Zmin=min(x["D"] / x["s"] for x in per[m]), Zmax=max(x["D"] / x["s"] for x in per[m])) for m in ALL},
                       nearest_all=dict(near), nearest_registered=dict(nearr), share=[min(shares), max(shares)], n=n)

    # ---- A5-2 what was already published -------------------------------------------------------------------------------------------
    P("\n=== A5-2 (1) The gas of this disc measured from dust (Aravena et al. 2020), as logarithms, against the sealed requirement ===")
    seal_lo = {"10.76": (10.24, 10.69), "10.89": (9.11, 10.09)}                # CFG809's table, framework entries (min, max)
    for name, M in ARAVENA.items():
        lg = math.log10(M); parts = []
        for lm, (a, b) in seal_lo.items():
            parts.append(f"M* {lm} range {a:.2f} to {b:.2f}: " + ("inside" if a <= lg <= b else (f"above by {lg - b:.2f} dex" if lg > b else f"below by {a - lg:.2f} dex")))
        P(f"  {name} {M / 1e10:.1f}e10 Msun = log {lg:.2f}; " + "; ".join(parts))
    P(f"  this lane's readings: candidate cell log M_gas {lgm(Sp):.2f}; published [CI](2-1) flux {lgm(0.47):.2f}")
    res["aravena"] = {k: math.log10(v) for k, v in ARAVENA.items()}

    P("\n=== A5-2 (2) The empirical scaling relation (Tacconi et al. 2018, 'best' fit, size term left out) applied to this disc: this lane's arithmetic ===")
    z = C.GS4["z"]; tac = []
    for dms, lab in ((DMS, "published main-sequence offset -0.20"), (0.0, "zero offset")):
        for lm in (10.76, 10.89, LM3):
            lt = TAC["A"] + TAC["B"] * math.log10(1 + z) + TAC["C"] * dms + TAC["D"] * (lm - 10.7); M = SFR * 10 ** lt * 1e9
            P(f"  {lab:38s} M* {lm:.2f}: t_depl {10 ** lt:.2f} Gyr; M_gas = {SFR:.0f} x t_depl = {M / 1e10:.1f}e10 Msun = log {math.log10(M):.2f}")
            tac.append(math.log10(M))
    P(f"  scaling relation for this disc: log M_gas {min(tac):.2f} to {max(tac):.2f}")
    res["tacconi"] = [min(tac), max(tac)]

    P("\n=== A5-2 (3) MOND on six discs of the class (Milgrom 2017), and his two interpolating functions on this disc: the last line is this lane's arithmetic ===")
    da = max(abs(zeta_a(x) - a) for _, x, a, _ in MILGROM); db = max(abs(zeta_b(x) - b) for _, x, _, b in MILGROM)
    check("K3 the two functions as coded here reproduce Milgrom's Table I from his printed x (to the rounding of x)", da <= 0.011 and db <= 0.015, f"largest difference {da:.3f} (a), {db:.3f} (b)")
    xs = [x for _, x, _, _ in MILGROM]; za = [a for _, _, a, _ in MILGROM]; zb = [b for _, _, _, b in MILGROM]
    P(f"  his six discs: accelerations {min(xs):.1f} to {max(xs):.1f} a0 at the half-light radius; MOND fractions {min(zb):.2f} to {max(za):.2f} (function a {min(za):.2f} to {max(za):.2f}; function b {min(zb):.2f} to {max(zb):.2f})")
    KPC = 3.0856775814913673e19; gobs = (Vc * 1e3) ** 2 / (G4.RE * KPC); x = gobs / A0_M
    P(f"  this disc: g_obs / a0 = {x:.2f} with his a0 = 1.2e-10 m/s^2; MOND fraction {zeta_b(x):.2f} (function b) and {zeta_a(x):.2f} (function a)")
    res["milgrom"] = dict(x=x, za=zeta_a(x), zb=zeta_b(x))
    check("K5 no frozen file changed during the run", snap0 == C.snapshot())
    res["checks"] = CHECKS; save(res); sys.exit(0 if all(c[1] for c in CHECKS) else 1)


if __name__ == "__main__":
    main()
