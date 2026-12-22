#!/usr/bin/env python3
"""NWT28 G10a (SPARC, DCS1's grader read-only, line 0.0660) and the Milky Way row, with M_200(M_b) from nwt28_budget.json. Reading B: g = law(g_bar) + g_cold.
    nice -n 10 python3 -B nwt28_g10a.py  -> nwt28_g10a.json / .out      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math
from scipy.optimize import brentq
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
SRC = os.path.join(REPO, "closure_2026_12_10", "DCS1_decoupled_cold_sector", "dcs1_gal.py"); s = open(SRC).read()
N = {"__file__": SRC, "__name__": "dcs1_gal_exec"}; exec(compile(s[:s.index('P("G10a: PD1 / QX8 SPARC grader')], SRC, "exec"), N)
np = N["np"]; GALS, A0, f_law, lg, FEET, G, MSUN, KPC, m_nfw = (N[k] for k in ("GALS", "A0", "f_law", "lg", "FEET", "G", "MSUN", "KPC", "m_nfw"))
J = json.load(open(os.path.join(HERE, "nwt28_budget.json"))); LB = np.array(J["lgMb"]); OUT = []; RES = dict(rows={}, controls={}); BAD = []
def P(x=""): print(x, flush=True); OUT.append(str(x))
def M200_of(b, Mb):
    if isinstance(b, float): return b * Mb
    return Mb * 10 ** np.interp(np.log10(Mb), LB, np.array(J["lgM200"][b]) - LB)
def Mcold(R, Mb, b, cf=1.0):                                                   # kpc, Msun
    M = M200_of(b, Mb); c = cf * 5.71 * (M / (2e12 / 0.7)) ** -0.084; R200 = (3 * M / (800 * math.pi * N["rhoc_kpc"](0.0))) ** (1 / 3); return (M - Mb) * m_nfw(np.minimum(R, R200) * c / R200) / m_nfw(c)
CACHE = {}
def gc(i, q, b, cf):
    k = (i, b, cf)
    if k not in CACHE: CACHE[k] = 0.0 if b is None else G * Mcold(q["R"][:, None], N["Mb_nodes"](q)[None, :], b, cf) * MSUN / q["Rm"][:, None] ** 2
    return CACHE[k]
MBG = np.array([math.log10((0.5 * q["meta"]["L36"] + 1.33 * q["meta"]["MHI"]) * 1e9) for q in GALS])
def rms(f, b, cf=1.0, law=True, s=1.0, sel=None):
    wr2 = ws = 0.0
    for i, q in enumerate(GALS):
        if sel is not None and not sel[i]: continue
        g = (f_law(q["GB"], A0[f]) if law else np.maximum(q["GB"], 0)) + s * gc(i, q, b, cf); OK, W = q["OK"], q["W"]; r = np.where(OK, np.log10(q["GO"])[:, None] - lg(g), 0.0); Wm = np.where(OK, W[:, None], 0.0)
        a2, a0 = (Wm * r * r).sum(0), Wm.sum(0); k = int(np.argmin(a2 / np.maximum(a0, 1e-300))); wr2 += a2[k]; ws += a0[k]
    return math.sqrt(wr2 / ws)
def largest(F):                                                               # largest s in [0, 1] with F <= 0 (F falls, then rises)
    g = np.linspace(0, 1, 101); v = [F(x) for x in g]; k = max(i for i in range(101) if v[i] <= 1e-12)
    return 1.0 if k == 100 else float(brentq(F, g[k], g[k + 1], xtol=1e-4)) if v[k] < 0 else float(g[k])
if __name__ == "__main__":
    P("NWT28 G10a: SPARC rms, line 0.0660. Information only; footings never pooled."); P(f"  {'budget':44s} canonical / alt")
    ARMS = [("law alone", None, 1, True), ("(c) 6.41 M_b = LOWEST", 6.41, 1, True), ("(c), concentration x 0.67", 6.41, 0.67, True), ("(a) lowered by root sum of squares, 2 sigma", "rss", 1, True), ("  the same, concentration x 0.67", "rss", 0.67, True),
            ("(a) counting", "a", 1, True), ("(a), concentration x 0.67", "a", 0.67, True), ("(b) PD1", "b", 1, True), ("(b), concentration x 0.67", "b", 0.67, True), ("LOWEST from the table", "low", 1, True),
            ("NEWTON + (c)", 6.41, 1, False), ("NEWTON + (a) lowered, 2 sigma", "rss", 1, False), ("NEWTON + (a)", "a", 1, False), ("NEWTON + (a), concentration x 0.67", "a", 0.67, False)]
    for nm, b, cf, law in ARMS: RES["rows"][nm.strip()] = r = {f: rms(f, b, cf, law) for f in FEET}; P(f"  {nm:44s} " + " / ".join(f"{r[f]:.4f} {'pass' if r[f] <= 0.0660 else 'FAIL'}" for f in FEET))
    for a, vs in (("law alone", (0.0541, 0.0537)), ("(c) 6.41 M_b = LOWEST", (0.0644, 0.0720))):
        for f, v in zip(FEET, vs):
            ok = abs(RES["rows"][a][f] - v) < 6e-5; P(f"  control {a} {f}: {RES['rows'][a][f]:.5f} against DCS1's {v} {'PASS' if ok else 'FAIL'}")
            if not ok: BAD.append(a + f)
    P("\nLargest one ratio M_200 / M_b for all galaxies that passes"); RES["edge"] = {}
    for f in FEET:
        for cf in (1.0, 0.67): v = brentq(lambda l: rms(f, 10 ** l, cf) - 0.0660, 0.2, 1.8, xtol=1e-3); RES["edge"][f"{f}|c{cf}"] = 10 ** v; P(f"  [{f}] concentration x {cf}: {10 ** v:.1f}")
    P("\nBudget (a)'s halo times s: largest s that passes, by galaxy mass (line 0.0660, or the law's own rms if above it)"); RES["bins"] = {}
    for f in FEET:
        for lo, hi in ((0, 20), (0, 9.5), (9.5, 10.25), (10.25, 10.9), (10.9, 20)):
            sel = (MBG >= lo) & (MBG < hi); base = rms(f, None, sel=sel); line = max(0.0660, base); o = {}
            for cf in (1.0, 0.67): F = lambda s_: rms(f, "a", cf, s=s_, sel=sel) - line; o[cf] = largest(F)
            sg = np.linspace(0, 0.3, 31); best = float(sg[int(np.argmin([rms(f, "a", s=x, sel=sel) for x in sg]))]); RES["bins"][f"{f}|{lo}-{hi}"] = dict(n=int(sel.sum()), law=base, full=rms(f, "a", sel=sel), smax=o, best=best)
            med = float(np.median(MBG[sel])); m30 = [float(Mcold(30.0, 10 ** med, b)) / 10 ** med for b in ("a", 6.41)]
            P(f"  [{f}] lg M_b {lo}-{hi} ({sel.sum()} galaxies, median {med:.2f}): law {base:.4f}, with (a) {rms(f, 'a', sel=sel):.4f}; s at most {o[1.0]:.3f} (x 0.67: {o[0.67]:.3f}), best {best:.2f} -> missing inside 30 kpc at least {100 * (1 - o[1.0]):.0f} per cent ({100 * (1 - o[0.67]):.0f}); (a) puts {m30[0]:.1f} M_b there, 6.41 M_b puts {m30[1]:.1f}")
    # ---- Milky Way
    P("\nMilky Way: sealed RM-v curve squared + G M_cold / r, on MGR1's repaired curve, LFL1's scorer (Delta = best predicted halo minus this model; fails at -9), and Monari et al.'s V(20 kpc) 217.9 +- 2.8")
    sys.path.insert(0, os.path.join(REPO, "closure_2026_12_21", "MGR1_milky_way_gate_rescore")); os.environ.pop("DIAG_RMAX", None); import mgr1_core as C
    A = json.load(open(os.path.join(C.HERE, "mgr1_sb1_repaired_mwb1.json"))); S = C.S; MW = C.MW; orig = S.curve_at_s; GK = 4.30091e-6; RES["MW"] = {}
    A = A[0] if isinstance(A, list) else A
    mbv = [float(C.LF.baryon_profile(S.d, v)(60.0)) for v in MW.VAR]; P(f"  the Galaxy's baryons in the sealed profiles: lg M_b {math.log10(min(mbv)):.2f} to {math.log10(max(mbv)):.2f}")
    for nm, b in (("law alone (form B, RM-v)", None), ("(c) 6.41 M_b", 6.41), ("(a) lowered, 2 sigma", "rss"), ("(a)", "a")):
        def patched(model, foot, b=b):
            c = orig(model, foot)
            return c if b is None or model != "RMv" else np.array([np.sqrt(c[k] ** 2 + GK * Mcold(S.Rc, mbv[k], b) / S.Rc) for k in range(len(c))])
        S.curve_at_s = patched; o = {f: C.LF.one(S, C.H, A, f, float(A["R0_kpc"]), lite=True) for f in FEET}; k0 = len(mbv) // 2; V = {f: [float(np.interp(r, S.Rc, patched("RMv", f)[k0])) for r in (8.2, 14.2, 20.0)] for f in FEET}; S.curve_at_s = orig
        RES["MW"][nm] = {f: dict(delta=o[f]["delta"], chi2=o[f]["chi2_F"], V=V[f], label=o[f]["label"]) for f in FEET}
        P(f"  {nm:28s} " + " ; ".join(f"[{f}] V(8.2, 14.2, 20) {V[f][0]:.0f} {V[f][1]:.0f} {V[f][2]:.0f} km/s, chi2 {o[f]['chi2_F']:.1f}, Delta {o[f]['delta']:+.1f} {o[f]['label'].replace('FORM B', 'THIS MODEL')}" for f in FEET))
    ok = abs(RES["MW"]["law alone (form B, RM-v)"]["canonical"]["delta"] + 6.11) < 0.02 and abs(RES["MW"]["law alone (form B, RM-v)"]["alt"]["delta"] - 2.02) < 0.02; P(f"  control MGR1's -6.11 / +2.02: {'PASS' if ok else 'FAIL'}"); BAD += [] if ok else ["MW"]
    RES["controls_ok"] = not BAD; P(f"\ncontrols: {'ALL PASS' if not BAD else BAD}"); json.dump(RES, open(os.path.join(HERE, "nwt28_g10a.json"), "w"), indent=0, default=float); open(os.path.join(HERE, "nwt28_g10a.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
