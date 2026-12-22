#!/usr/bin/env python3
"""OVL1 part E: the threshold tested where it bites.   nice -n 5 python3 -W ignore -B ovl1_faint.py [MUTATE] -> ovl1_faint.out, ovl1_faint.json
E1: SPARC points where ordinary matter's Newton pull b < 0.03 a0, at the stellar mass-to-light ratio the disc grader (NWT33's rms_disc) picks for that galaxy and that model: mean of lg(measured / predicted) per galaxy, then over galaxies; error from the spread between galaxies.
Four models with the same counted halos: second equation (threshold s), first equation (s = 0), the law alone, the halos alone (published response). E2 (information): Li et al.'s isolated lenses through NWT31R's matrix, halo cut at R200 and with its soft edge, the same four.
Models are ovl1_rows.py's (executed read-only). MUTATE: s ten times larger must miss E1 or G10a; exit 1. Information only; no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); _M = "MUTATE" in sys.argv[1:]; sys.argv = [sys.argv[0], "threshold"] + (["x=10"] if _M else []); _s = open(os.path.join(HERE, "ovl1_rows.py")).read(); exec(compile(_s[:_s.index('P(f"OVL1 rows')], "ovl1_rows.py", "exec"), globals()); OUT, BAD, RES = [], [], {}; TH = THR; MUT = False
P(f"OVL1 part E{' MUTATE (s ten times larger)' if _M else ''}, threshold s = {TH:.5f} a0. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
Q, UP = N.S_, np.asarray(N.T10.N["UPS"], float); i0 = Q["i0"]; ng = len(i0); gal = np.repeat(np.arange(ng), np.diff(np.append(i0, len(Q["GO"])))); MODELS = ("second equation", "first equation", "law alone", "halos alone")
def model(name, f):
    global THR, MODE
    THR, MODE = (TH if name == "second equation" else 0.0), ("halo" if name == "halos alone" else "max"); b, c = Q["GB"], (0 * N.GC1 if name == "law alone" else N.GC1); g = felt(b, c, A0[f]); THR, MODE = 0.0, "max"; return g
def pick(g):
    r = np.where(Q["W"] > 0, Q["GO"][:, None] - np.log10(np.maximum(g, 1e-300)), 0.0); a2 = np.add.reduceat(Q["W"] * r * r, i0, 0); k = np.argmin(a2 / np.maximum(Q["A0"], 1e-300), 1); i = np.arange(ng); return r, k, math.sqrt(a2[i, k].sum() / Q["A0"][i, k].sum())
def faint(r, k, f, lo, hi):
    global FW
    j = np.arange(len(gal)); x = Q["GB"][j, k[gal]] / A0[f]; ok = (x < hi) & (x >= lo) & (Q["W"][j, k[gal]] > 0); v = r[j, k[gal]]; w = Q["W"][j, k[gal]]; m = np.array([v[ok & (gal == q)].mean() for q in np.unique(gal[ok])]); mw = np.array([np.average(v[ok & (gal == q)], weights=w[ok & (gal == q)]) for q in np.unique(gal[ok])]); FW = (mw.mean(), mw.std(ddof=1) / math.sqrt(len(mw)), float(np.median(m))) if len(m) > 2 else (float("nan"),) * 3; return (m.mean(), m.std(ddof=1) / math.sqrt(len(m)), len(m), int(ok.sum())) if len(m) > 2 else (float("nan"), float("nan"), len(m), int(ok.sum()))
P("\n== E1. SPARC at its faintest pulls (line: mean within 0.05 dex or within 2 errors of zero)"); WORD = {}
for f in N.FEET:
    for nm in MODELS:
        g = model(nm, f); r, k, rms = pick(g); m, e, n, p = faint(r, k, f, 0, 0.03); fw = FW; parts = [faint(r, k, f, a, b_) for a, b_ in ((0, 0.01), (0.01, 0.02), (0.02, 0.03), (0.03, 0.1))]; h = int(np.argmin(abs(UP - 0.5))); r5 = faint(r, np.full(ng, h), f, 0, 0.03); ok = abs(m) <= 0.05 or abs(m) <= 2 * e
        P(f"[{f}] {nm:15s}: {m:+.3f} +- {e:.3f} dex ({n} galaxies, {p} points) {'within' if ok else 'MISSES'}; by pull < 0.01 / 0.01 to 0.02 / 0.02 to 0.03 / 0.03 to 0.1 a0: " + " / ".join(f"{q[0]:+.3f}" for q in parts) + f"; mass-to-light fixed at {UP[h]:.2f}: {r5[0]:+.3f} +- {r5[1]:.3f}; points weighted as the grader weights them {fw[0]:+.3f} +- {fw[1]:.3f}, middle galaxy {fw[2]:+.3f} (both added after the word was known); all points rms {rms:.4f}"); RES[f"E1|{f}|{nm}"] = [m, e, n, p, rms, ok, *fw]
    WORD[f] = "HOLDS" if RES[f"E1|{f}|second equation"][5] else "MISSES"
P("E1: " + "; ".join(f"{f}: {w}" for f, w in WORD.items())); RES["E1_word"] = WORD
P("\n== E2. Isolated lenses (information; line 30.58 for 15 numbers; NWT31R's matrix, lens redshift as there)")
try:
    R31 = os.path.join(N.PAR, "NWT31R_blind_review"); sys.path.insert(0, R31); import contextlib, io
    with contextlib.redirect_stdout(io.StringIO()): import step3lib as L3
    for f in N.FEET:
        for edge in ("cut", "soft"):
            row = []
            for nm in MODELS:
                def F(Mb, r, nm=nm):
                    global THR, MODE
                    r = np.maximum(np.asarray(r, float), 1e-6); M = float(L3.m200(Mb)); C = L3.soft(M, r, L3.ZL, 1.0, 1.0)[0] if edge == "soft" else L3.lump(M, r, L3.ZL, 1.0, 1.0); q = GK / r ** 2; THR, MODE = (TH if nm == "second equation" else 0.0), ("halo" if nm == "halos alone" else "max"); o = felt(q * Mb, 0 * C if nm == "law alone" else q * C, A0[f]) / q; THR, MODE = 0.0, "max"; return o
                a, b = L3.L.parts(F); x2 = L3.L.chi2(a + b); lv = L3.L.level(a + b); row.append(f"{nm} {x2:.1f} (level {lv[0]:.2f} +- {lv[1]:.2f})"); RES[f"E2|{f}|{edge}|{nm}"] = [x2, *lv]
            P(f"[{f}] halo {'ended at R200' if edge == 'cut' else 'with a soft edge'}: " + "; ".join(row))
except Exception as ex: P(f"   not run: {type(ex).__name__}: {ex}")
if _M: g10 = {f: RES[f"E1|{f}|second equation"][4] for f in N.FEET}; BAD += ["E1 or G10a misses (as it must)"] if all(WORD[f] == "MISSES" or g10[f] > 0.0660 for f in N.FEET) else []
P(f"\nchecks failed: {BAD}"); t = "_MUTATE" if _M else ""; json.dump(RES, open(os.path.join(HERE, f"ovl1_faint{t}.json"), "w"), indent=0, default=float); open(os.path.join(HERE, f"ovl1_faint{t}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
