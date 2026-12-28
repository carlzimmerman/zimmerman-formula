#!/usr/bin/env python3
"""SPS5 probe (b): DES Y1 redMaPPer Delta Sigma (McClintock et al. 2019, arXiv 1805.00039; 12 stacks lambda >= 20, digitised by SPL1), 0.2 to 30 Mpc,
against Newton (miscentred NFW + 2-halo) and the same + the calm mass of SPS4's action (a1; a3 with eps 0.01, 0.1, 1). M200m fitted per stack and per model.
SPS3's sps3_dy.py is imported read-only (data, boost, miscentring, fit); only its phantom is replaced by this lane's.
    python3 -B sps5_dy.py [jobs=4] [--sps1-coupling | --zero-extra]  -> sps5_dy.out/.json, sps5_dy_mut_sps1.*, sps5_dy_mut_zero.*
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json, time
sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
MUT1, ZERO = "--sps1-coupling" in sys.argv, "--zero-extra" in sys.argv; jobs = int(next((q[5:] for q in sys.argv if q.startswith("jobs=")), 4))
TAG = "_mut_sps1" if MUT1 else "_mut_zero" if ZERO else ""
argv = sys.argv; sys.argv = ["x"]
import sps5_lib as S5
sys.path.insert(0, S5.SPS3); import sps3_dy as DY; sys.path.remove(S5.SPS3)
sys.argv = argv; L = S5.L
from colossus.halo import concentration
OUT, BAD, T0 = [], [], time.time()
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
RG = DY.RG
def phantom(M, z, foot):
    """foot = 'footing|version[|zero]'; Sigma and Delta Sigma (Msun / pc^2) of the calm mass round a host of M200m = M at z, headline choices"""
    parts = foot.split("|"); ft, ver, zero = parts[0], parts[1], len(parts) > 2
    Mh = M * L.h; c = float(concentration.concentration(Mh, "200m", z, model="diemer19")); r200 = (3 * M / (4 * math.pi * 200 * L.RHO0)) ** (1 / 3) / (1 + z)
    rsp = float(L.r_sp(np.array([M]), z, "more15")[0][0]); r, dM = S5.extra_sps4(M, c, r200, rsp, ft, L.HEAD["w"], L.HEAD["rout"], z, zero=zero, ver=ver)
    dd = np.diff(dM); rm = 0.5 * (r[1:] + r[:-1]); X = np.clip(RG[:, None] / rm[None], 0, 1)
    Mcyl = ((1 - np.sqrt(1 - X ** 2)) * dd[None]).sum(1)
    Sig = np.gradient(Mcyl, RG) / (2 * math.pi * RG) / 1e12; DS = Mcyl / (math.pi * RG ** 2) / 1e12 - Sig; return Sig, DS
DY.phantom = phantom
ROB = dict(head={}, infl15=dict(infl=1.5), r5=dict(rmax=5.0), noboost=dict(boost=False), nomis=dict(mis=False))
def job(foot):
    out = {}
    for kind, kw in ROB.items():
        N = [DY.best(s, "newton", **kw) for s in DY.ST]; Sx = [DY.best(s, foot, **kw) for s in DY.ST]
        out[kind] = dict(D=sum(a[0] - b[0] for a, b in zip(Sx, N)), newton=sum(b[0] for b in N), sps=sum(a[0] for a in Sx), npts=sum(b[2] for b in N), lgM_newton=[b[1] for b in N], lgM_sps=[a[1] for a in Sx])
    return foot, out
if __name__ == "__main__":
    import multiprocessing as mp
    P(f"SPS5 DES Y1{TAG}: 12 redMaPPer stacks (lambda >= 20), Delta Sigma 0.2 to 30 Mpc, M200m fitted per stack and model, calm mass of SPS4's action. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
    VERS = ["mut1"] if MUT1 else ["a1", "a3:0.1"] if ZERO else ["a1", "a3:0.1", "a3:0.01", "a3:1"]
    FOOTS = [f"{f}|{v}" + ("|zero" if ZERO else "") for v in VERS for f in L.A0]
    with mp.get_context("fork").Pool(min(jobs, len(FOOTS))) as pool: R = dict(pool.imap_unordered(job, FOOTS, chunksize=1))
    RES = {}
    for foot in FOOTS:
        for kind in ROB:
            q = R[foot][kind]; RES[f"{kind}|{foot}"] = q
            P(f"[{foot}] {kind}: D = {q['D']:+.1f} (Newton chi2 {q['newton']:.1f}, SPS4 {q['sps']:.1f}, {q['npts']} points); fitted lg M200m Newton {np.round(q['lgM_newton'], 2).tolist()}, SPS4 {np.round(q['lgM_sps'], 2).tolist()}")
        d = RES[f"head|{foot}"]["D"]; rob = [RES[f"{k}|{foot}"]["D"] for k in ROB if k != "head"]
        w = "EXCLUDED" if d >= 9 and min(rob) >= 9 else "STRAINED" if d >= 4 else "ALLOWED" if max(rob) < 9 else "CANNOT TELL"; RES[f"word|{foot}"] = w; P(f"[{foot}] DES Y1 word: {w} (D {d:+.1f}; robust " + ", ".join(f"{r:+.1f}" for r in rob) + ")")
    if MUT1:
        for f, rec, line in (("canonical", 910.2, 455), ("alt", 957.8, 479)):
            d = RES[f"head|{f}|mut1"]["D"]; check(f"MUT1_{f}", d >= line, f"SPS1's coupling put back: D {d:+.1f} (line >= +{line}); SPS3's own number {rec:+.1f}, difference {d - rec:+.2f}")
    if ZERO: check("MUT_zero", all(abs(RES[f"{k}|{foot}"]["D"]) < 1e-6 for k in ROB for foot in FOOTS), "zero extra: D = 0 everywhere")
    P(f"checks failed: {BAD}; {time.time() - T0:.0f} s")
    json.dump(RES, open(os.path.join(HERE, f"sps5_dy{TAG}.json"), "w"), indent=1); open(os.path.join(HERE, f"sps5_dy{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
