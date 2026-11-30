#!/usr/bin/env python3
"""HZN2 Q4: the static limit of covariant emergent gravity (HM18 eq. 11, g = g_B + sqrt(a0~ g_B)) against the record's
law g^2/(a0 + g) = g_N. Criteria: CRITERIA.md (frozen, 8639145fbf). The SPARC statistic is PD1's P2-SPARC sparc()
as XJ1 reads it (closure_2026_11_14/XJ1_.../xj1_sparc.py lines 18-58): QX8's loader, the per-galaxy mass-to-light grid
profiled exactly as the record does (the record's own statistic; nothing else fitted), weighted log residual rms.
a0~ is NOT fitted: it is the footing's a0, or Verlinde-matching (1.05 c H_Lambda/6). kappa = 1/2 and 5.41 FITTED.
Footings never pooled. Adopts nothing."""
import os, sys, json, math, io, contextlib, warnings
warnings.filterwarnings("ignore")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = []; FAIL = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def check(name, ok, detail=""):
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}  {detail}")
    if not ok: FAIL.append(name)
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}; FOOTS = ("canonical", "alt")
C = 2.99792458e8; MPC = 3.0857e22
A_VM = 1.05 * C * (67.4e3 / MPC) * math.sqrt(0.685) / 6          # Verlinde-matching on the record's cosmology (HZN1 H2)
def glaw(g, a0): g = np.asarray(g, float); return 0.5 * g + np.sqrt(0.25 * g * g + a0 * np.maximum(g, 0.0))
def gceg(g, a0): g = np.asarray(g, float); return g + np.sqrt(a0 * np.maximum(g, 0.0))
def gdeep(g, a0): g = np.asarray(g, float); return np.sqrt(a0 * np.maximum(g, 0.0))       # MT4 twin
CL6 = os.path.join(REPO, "closure_2026_11_06")
sys.path.insert(0, os.path.join(CL6, "QX8_sparc_exact_field")); a_ = sys.argv; sys.argv = [a_[0]]
with contextlib.redirect_stdout(io.StringIO()):
    import qx8 as Q8
sys.argv = a_
GALS = Q8.load_sparc(); lU, lN = np.log(Q8.UPS), np.log(Q8.NODES)
PRE = {f: [np.array([np.interp(lU, lN, T[:, j]) for j in range(T.shape[1])]) for T in (np.load(os.path.join(Q8.PARTS, f, f"{i:03d}.npz"), allow_pickle=False)["T"] for i in range(len(GALS)))] for f in FOOTS}
PD1 = json.load(open(os.path.join(REPO, "closure_2026_11_09", "PD1_phantom_is_dust", "pd1.json")))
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

RES = {}
# algebraic comparison of the two relations at the same a0
gN = np.logspace(-12, -8, 4001)
for f in FOOTS:
    a0 = A0[f]; d = np.log10(gceg(gN, a0) / glaw(gN, a0)); i = int(np.argmax(np.abs(d)))
    at_a0 = float(np.log10(gceg(a0, a0) / glaw(a0, a0)))
    RES[f] = dict(max_dlog=float(d[i]), at_gN=float(gN[i]), dlog_at_a0=at_a0, dlog_1e_12=float(d[0]), dlog_1e_8=float(d[-1]))
    P(f"[{f}] CEG g_B + sqrt(a0 g_B) vs the law, same a0: max |dlog g| {abs(d[i]):.4f} dex at g_N {gN[i]:.3e} (= {gN[i] / a0:.2f} a0); at g_N = a0: {at_a0:+.4f} dex (2 a0 vs 1.618 a0); at 1e-12: {d[0]:+.4f}; at 1e-8: {d[-1]:+.4f}")
check("g_N = a0: CEG 2 a0, law (1+sqrt5)/2 a0 -> log10(4/(1+sqrt5)) = 0.0920", abs(RES["canonical"]["dlog_at_a0"] - math.log10(4 / (1 + math.sqrt(5)))) < 1e-12)
P(f"transition (g_phi = g_B): g_B = a0~; Verlinde-matching a0~ = {A_VM:.4e} m/s^2")
for f in FOOTS:
    L0 = PD1[f]["P2_SPARC"]["L0"]
    law_T = sparc(f, glaw, A0[f], True)
    check(f"KA7 law with the exact-field term reproduces PD1 L0 ({f})", abs(law_T["all"]["rms"] - L0["all"]["rms"]) < 1e-9, f"{law_T['all']['rms']:.6f} vs {L0['all']['rms']:.6f}")
    law0 = sparc(f, glaw, A0[f], False); ceg = sparc(f, gceg, A0[f], False); cegvm = sparc(f, gceg, A_VM, False); deep = sparc(f, gdeep, A0[f], False)
    RES[f].update(law_exact=law_T, law_algebraic=law0, ceg_footing_a0=ceg, ceg_verlinde_matching=cegvm, MT4_deep=deep)
    line = law_T["all"]["rms"] + 0.010
    P(f"[{f}] SPARC rms (all / massive), mass-to-light profiled as the record: law (exact-field) {law_T['all']['rms']:.4f} / {law_T['massive']['rms']:.4f}; "
      f"law (algebraic) {law0['all']['rms']:.4f} / {law0['massive']['rms']:.4f}; CEG a0~ = footing a0 {ceg['all']['rms']:.4f} / {ceg['massive']['rms']:.4f} (mean {ceg['all']['mean']:+.4f}, M/L median {ceg['U_median']:.2f} vs law {law0['U_median']:.2f}); "
      f"CEG Verlinde-matching {cegvm['all']['rms']:.4f} / {cegvm['massive']['rms']:.4f}; record line {line:.4f}")
    P(f"[{f}] CEG minus law (algebraic, same treatment): {ceg['all']['rms'] - law0['all']['rms']:+.4f} dex rms (footing a0), {cegvm['all']['rms'] - law0['all']['rms']:+.4f} (matching); "
      f"position against the record's line {line:.4f}: {'inside' if ceg['all']['rms'] <= line else 'outside'} / {'inside' if cegvm['all']['rms'] <= line else 'outside'} (reported, not graded)")
    check(f"MT4 deep form alone exceeds the law by > 0.010 ({f})", deep["all"]["rms"] - law0["all"]["rms"] > 0.010, f"{deep['all']['rms']:.4f} vs {law0['all']['rms']:.4f}")
RES["A_VM"] = A_VM; RES["FAIL"] = FAIL
json.dump(RES, open(os.path.join(HERE, "hzn2_sparc.json"), "w"), indent=1)
open(os.path.join(HERE, "hzn2_sparc.out"), "w").write("\n".join(OUT) + "\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.\n")
P("FAILED:", FAIL if FAIL else "none"); sys.exit(1 if FAIL else 0)
