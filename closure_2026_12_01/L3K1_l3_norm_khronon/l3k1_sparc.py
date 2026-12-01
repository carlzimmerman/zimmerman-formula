#!/usr/bin/env python3
"""L3K1 Q2: SPARC rms of the L3K1 interpolation (AQUAL mu = x / w^(2/3), applied algebraically: x mu(x) = g_N/a0) with the
record's PD1 statistic exactly as HZN2 used it. The loader, the pre-tabulated exact-field term and sparc() are COPIED
unchanged from closure_2026_11_30/HZN2_covariant_eg_perturbations/hzn2_sparc.py (lines 22-44). a0 is the footing value;
nothing is fitted except the per-galaxy mass-to-light grid the statistic profiles. Criteria: CRITERIA.md (d14710aa5d).
Known answers KA1; twins T1 (Neon's monomial, reported) and T2 (simple-mu swapped in).
  python3 -I -B l3k1_sparc.py -> l3k1_sparc.json / .out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."""
import os, sys, json, math, io, contextlib, warnings
warnings.filterwarnings("ignore")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE); import l3k1_mu as LM
OUT = []; FAIL = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def check(name, ok, detail=""):
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}  {detail}")
    if not ok: FAIL.append(name)
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}; FOOTS = ("canonical", "alt")
LINE = {"canonical": 0.0660, "alt": 0.0658}
def glaw(g, a0): g = np.asarray(g, float); return 0.5 * g + np.sqrt(0.25 * g * g + a0 * np.maximum(g, 0.0))
def gl3k1(g, a0): return LM.g_of_gN(np.maximum(np.asarray(g, float), 1e-300), a0, "L3K1")
def gT1(g, a0): return LM.g_of_gN(np.maximum(np.asarray(g, float), 1e-300), a0, "T1")
def gsimple(g, a0): return LM.g_of_gN(np.maximum(np.asarray(g, float), 1e-300), a0, "simple")
# ---- copied from hzn2_sparc.py (unchanged)
CL6 = os.path.join(REPO, "closure_2026_11_06")
sys.path.insert(0, os.path.join(CL6, "QX8_sparc_exact_field")); a_ = sys.argv; sys.argv = [a_[0]]
with contextlib.redirect_stdout(io.StringIO()):
    import qx8 as Q8
sys.argv = a_
GALS = Q8.load_sparc(); lU, lN = np.log(Q8.UPS), np.log(Q8.NODES)
PRE = {f: [np.array([np.interp(lU, lN, T[:, j]) for j in range(T.shape[1])]) for T in (np.load(os.path.join(Q8.PARTS, f, f"{i:03d}.npz"), allow_pickle=False)["T"] for i in range(len(GALS)))] for f in FOOTS}
PD1 = json.load(open(os.path.join(REPO, "closure_2026_11_09", "PD1_phantom_is_dust", "pd1.json")))
HZ = json.load(open(os.path.join(REPO, "closure_2026_11_30", "HZN2_covariant_eg_perturbations", "hzn2_sparc.json")))
def sparc(f, model, a0, exact_term):
    rows = []; ups = []
    for q, Tf in zip(GALS, PRE[f]):
        ge = model(q["GB"], a0)
        lgp = np.log10(np.maximum(ge, 1e-300)) + (Tf if exact_term else 0.0); OK, W = q["OK"], q["W"]
        r = np.where(OK, np.log10(q["GO"])[:, None] - lgp, 0.0); Wm = np.where(OK, W[:, None], 0.0)
        wr2 = (Wm * r * r).sum(0); wr = (Wm * r).sum(0); ws = Wm.sum(0); k = int(np.argmin(wr2 / np.maximum(ws, 1e-300)))
        rows.append((wr2[k], wr[k], ws[k])); ups.append(float(Q8.UPS[k]))
    def pooled(idx):
        wr2 = sum(rows[i][0] for i in idx); wr = sum(rows[i][1] for i in idx); ws = sum(rows[i][2] for i in idx); return dict(rms=float(math.sqrt(wr2 / ws)), mean=float(wr / ws))
    massive = [i for i, q in enumerate(GALS) if q["meta"]["Vflat"] >= 250.0]
    return dict(all=pooled(range(len(rows))), massive=pooled(massive), U_median=float(np.median(ups)))
# ---- end of copy
RES = {}
gtest = np.logspace(-13, -7, 61)
for f in FOOTS:
    a0 = A0[f]
    check(f"inversion: x mu(x) = y to 1e-12 ({f})", np.max(np.abs(gl3k1(gtest, a0) / a0 * LM.mu(gl3k1(gtest, a0) / a0) / (gtest / a0) - 1)) < 1e-12)
    check(f"simple-mu inversion equals the law's closed form to 1e-12 ({f})", np.max(np.abs(gsimple(gtest, a0) / glaw(gtest, a0) - 1)) < 1e-12)
for f in FOOTS:
    a0 = A0[f]; L0 = PD1[f]["P2_SPARC"]["L0"]
    law_T = sparc(f, glaw, a0, True); law0 = sparc(f, glaw, a0, False)
    check(f"KA1 law exact-field reproduces PD1 L0 ({f})", abs(law_T["all"]["rms"] - L0["all"]["rms"]) < 1e-9, f"{law_T['all']['rms']:.6f} vs {L0['all']['rms']:.6f}")
    check(f"KA1 law algebraic reproduces hzn2_sparc.json ({f})", abs(law0["all"]["rms"] - HZ[f]["law_algebraic"]["all"]["rms"]) < 1e-9, f"{law0['all']['rms']:.6f} vs {HZ[f]['law_algebraic']['all']['rms']:.6f}")
    l3 = sparc(f, gl3k1, a0, False); t1 = sparc(f, gT1, a0, False); t2 = sparc(f, gsimple, a0, False)
    prim = l3["all"]["rms"] <= LINE[f]; sec = (l3["all"]["rms"] - law0["all"]["rms"]) <= 0.010
    word = ("PASSES THE SPARC LINE" if prim else "FAILS") + ("" if prim == sec else " [FRAGILE: the algebraic-to-algebraic comparison disagrees]")
    RES[f] = dict(law_exact=law_T, law_algebraic=law0, L3K1=l3, T1_monomial=t1, T2_simple=t2, line=LINE[f], delta_vs_law_alg=l3["all"]["rms"] - law0["all"]["rms"], word=word)
    P(f"[{f}] SPARC rms all / massive (mean; M/L median): L3K1 {l3['all']['rms']:.4f} / {l3['massive']['rms']:.4f} (mean {l3['all']['mean']:+.4f}; M/L {l3['U_median']:.2f}); "
      f"law exact-field {law_T['all']['rms']:.4f}; law algebraic {law0['all']['rms']:.4f} (M/L {law0['U_median']:.2f}); line {LINE[f]:.4f}")
    P(f"[{f}] L3K1 minus law (algebraic): {l3['all']['rms'] - law0['all']['rms']:+.4f} dex; twin T1 (monomial) {t1['all']['rms']:.4f} (reported); twin T2 (simple-mu) {t2['all']['rms']:.4f}")
    check(f"T2 simple-mu twin bites: returns the law's algebraic rms, not L3K1's ({f})", abs(t2["all"]["rms"] - law0["all"]["rms"]) < 1e-9 and abs(t2["all"]["rms"] - l3["all"]["rms"]) > 1e-4,
          f"{t2['all']['rms']:.6f} vs law {law0['all']['rms']:.6f} vs L3K1 {l3['all']['rms']:.6f}")
    P(f"[{f}] Q2 word: {word}")
RES["FAIL"] = FAIL
json.dump(RES, open(os.path.join(HERE, "l3k1_sparc.json"), "w"), indent=1)
open(os.path.join(HERE, "l3k1_sparc.out"), "w").write("\n".join(OUT) + "\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.\n")
P("FAILED:", FAIL if FAIL else "none"); sys.exit(1 if FAIL else 0)
