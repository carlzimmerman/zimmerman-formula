#!/usr/bin/env python3
"""MMR1 (FROZEN_CRITERIA.md, committed alone first): R = M_obs / M_B on the B21 KiDS-1000 isolated-lens stack.
G11R1's harness (g11r1.py executed up to its RAW11 data block, as FXG11 loads it), W1 counts, CENTRAL, a1, c_F 0.013.
K0: the unpatched rule-6 layout gives KRR1-grade chi2 199.1117588282 / 195.8266541520.
Then NS["M3_formB"] -> the law alone, Mb (1 + Xlaw(r/r_M)), for lens, neighbours and host; per-bin, per-window amplitude A
(G11R1's per_bin formula, B21 covariance) = R. K0-law: the same with the Newtonian point mass (nu = 1).
    nice -n 15 python3 -I -B mmr1_kids.py   -> mmr1_kids.json / mmr1_kids.out
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import json, math, os, sys, time, resource
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
G11R1 = os.path.join(REPO, "closure_2026_12_09", "G11R1_g11a_grader_reconciliation")
T0 = time.time(); LOG = []; RES = dict(lane="MMR1 KiDS", criteria="222076ffe0", checks={}, points={},
                                       note="Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def jd(o):
    if hasattr(o, "tolist"): return o.tolist()
    if isinstance(o, (np.floating, np.integer)): return float(o)
    if isinstance(o, np.bool_): return bool(o)
    return str(o)
def save():
    RES["seconds"] = round(time.time() - T0, 1); RES["peak_rss_GB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30
    json.dump(RES, open(os.path.join(HERE, "mmr1_kids.json"), "w"), indent=1, default=jd)
    open(os.path.join(HERE, "mmr1_kids.out"), "w").write("\n".join(LOG) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(pass_=bool(ok), **kw); P(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {json.dumps(kw, default=jd)}")

SRC = open(os.path.join(G11R1, "g11r1.py")).read(); CUT = SRC.index("# ---------------- RAW11 data")
G = {"__file__": os.path.join(G11R1, "g11r1.py"), "__name__": "g11r1_lib"}
_a = sys.argv; sys.argv = [G["__file__"]]
exec(compile(SRC[:CUT], G["__file__"], "exec"), G); sys.argv = _a
NS, asm, reduce, model_full, g_krr, lin = G["NS"], G["asm"], G["reduce"], G["model_full"], G["g_krr"], G["lin"]
FOOTS = ("canonical", "alt"); BINS = NS["BINS"]; COVB = NS["COV"]; dB21 = NS["dvec"]; GIDX = NS["GIDX"]; RR0 = G["RR0"]
P(f"MMR1 KiDS. Harness loaded (G11R1 prefix), KRR1 KA pass {NS['KA_OK']}  [{time.time() - T0:.0f} s]")

# ---------------- K0: unpatched rule-6 layout, W1 counts
REF = {"canonical": 199.1117588282, "alt": 195.8266541520}
for f in FOOTS:
    c2 = g_krr(lin(model_full(f, "W1")))["chi2"]
    chk(f"K0_KiDS|{f}", abs(c2 / REF[f] - 1) <= 1e-9, chi2=c2, ref=REF[f])
save()

# ---------------- per-bin, per-window amplitude (G11R1's per_bin formula)
def per_bin(v, d=dB21):
    o = {}
    for gname, ix in GIDX.items():
        o[gname] = {}
        for b in range(4):
            jb = np.array([i for i in ix if i // 15 == b]); Ci = np.linalg.inv(COVB[np.ix_(jb, jb)]); m = v[jb]; w = float(m @ Ci @ m)
            A = float(m @ Ci @ d[jb] / w); o[gname][b + 1] = dict(A=A, sigma=1 / math.sqrt(w), logA=(math.log10(A) if A > 0 else None))
    return o

M3_orig = NS["M3_formB"]; Xlaw = NS["Xlaw"]; rM_Mpc = NS["rM_Mpc"]; A0 = NS["A0"]
def M3_law(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    rM = rM_Mpc(Mb, A0[f]); return lambda r, Mb=Mb, rM=rM: Mb * (1.0 + Xlaw(np.asarray(r, float) / rM))
def M3_newton(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    return lambda r, Mb=Mb: Mb * np.ones_like(np.asarray(r, float))
def model_with(fun, f, tag):
    NS["M3_formB"] = fun; NS["NCNT"] = G["NC"]["W1"]; NS["_cache"].clear()
    try:
        cl = NS["components"]("B", f, 3, "central", tag)
        return lin(asm(cl, "a1", 0.013))
    finally:
        NS["M3_formB"] = M3_orig; NS["_cache"].clear()

FIMF_C = NS["FIMF"]["central"]; DALL = 0.095
for f in FOOTS:
    t = time.time(); vL = model_with(M3_law, f, "MMR1law"); vN = model_with(M3_newton, f, "MMR1newton")
    pL, pN = per_bin(vL), per_bin(vN); gl = g_krr(vL)
    P(f"[{f}] law-only model: KRR1 grade chi2 {gl['chi2']:.2f}/{gl['n']}; " + " ".join(f"{k} {gl[k]['logA']:+.3f}" if gl[k]['logA'] is not None else f"{k} neg" for k in GIDX) + f"  [{time.time() - t:.0f} s]")
    pts = []
    for gname, ix in GIDX.items():
        rwin = RR0[[i for i in ix if i < 15]]; rc = float(np.exp(np.mean(np.log(rwin))))
        for b in range(4):
            B = BINS[b]; lgm = B["lmG_med"] + DALL + B["fe"] * FIMF_C
            q = pL[gname][b + 1]; qn = pN[gname][b + 1]
            pts.append(dict(set=("KiDS-ISO" if gname in ("G100", "G200", "G300") else "KiDS-G11a"), window=gname, bin=b + 1, N_obj=int(B["N"]), z=float(B["z"]),
                            r_Mpc=rc, lgMb=float(lgm), R=q["A"], sigma_A=q["sigma"], R_newton=qn["A"], sigma_A_newton=qn["sigma"]))
            P(f"   {gname} bin {b + 1}: N {B['N']} lgMb {lgm:.3f} r {rc:.3f} Mpc  R_law {q['A']:.3f} +- {q['sigma']:.3f}   R_newton {qn['A']:.3f}")
    RES["points"][f] = pts; RES[f"krr_grade_law|{f}"] = {k: (v if not isinstance(v, dict) else {a: b for a, b in v.items()}) for k, v in gl.items()}
    save()
P(f"done [{time.time() - T0:.0f} s], peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30:.2f} GB. Information only; adopts nothing.")
save()
