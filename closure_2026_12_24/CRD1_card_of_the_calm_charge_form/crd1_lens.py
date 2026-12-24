#!/usr/bin/env python3
"""CRD1, gate G11a: the light the calm-charge form predicts round the gate's lenses. The gate's own grader (NWT32R's r32_grade.py, read-only, as in FTC1's ftc1_lens_models.py); only the mass inside r of a lens is ours:
GWP16's halo at supply X, lengths as root M between its runs of 1e10 and 1e11 Msun, less the mean cold density, the galaxy as a point.
  python3 -B crd1_lens.py FOOT X GROW SHIFTS     GROW mean | 0.5 | 1 (with "cut" behind it: only the charge that has fallen in, X times M, belongs to the lens); SHIFTS "red:blue,..." in dex from the published star masses, or "stored"
Writes lens_FOOT_X_GROW_TAG.json into _external_data/crd1. Information only; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import hashlib, json, os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(H, "..", "..")); foot, X, grow, sh = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4].split(","); CUT = "cut" in grow; grow = grow.replace("cut", "")
B = os.path.join(REPO, "_external_data", "crd1"); tag = hashlib.md5(sys.argv[4].encode()).hexdigest()[:6]; NM = "%s_%g_%s%s_%s" % (foot, X, grow, "cut" * CUT, tag); S = os.path.join(B, "work_" + NM); os.makedirs(S, exist_ok=True); t0 = time.time()
RHOC = 2.7754e2 * .674 ** 2 * (.0224 / .674 ** 2) * 5.41; G16 = os.path.join(REPO, "_external_data", "gwp16"); MS = (1e10, 1e11); RG = np.geomspace(.05, 1.2e4, 900)
def profile(M):
    """cold mass inside r less the mean, Msun, on RG kpc: mean of the ways of growing asked for"""
    o = []
    for a in ((.5, 1.) if grow == "mean" else (float(grow),)):
        z = np.load("%s/%s_%g_%g_%g.npz" % (G16, foot, M, X, a)); i = np.argsort(z["r"]); r, m = z["r"][i], np.cumsum(z["m"][i]); j = np.searchsorted(m, X * M) if CUT else len(r); r, m = r[:j], m[:j]; q = np.interp(RG, r, m, left=0.); lo = RG < r[0]; q[lo] = m[0] * (RG[lo] / r[0]) ** 2; o.append(q - 4 * np.pi / 3 * RHOC * np.minimum(RG, r[-1]) ** 3)
    return np.mean(o, 0)
PR = {M: profile(M) for M in MS}
def calm(f, Mb, z, k=3, sup="R6cX", mult=1.0, t1=False):
    """mass inside r of a lens of ordinary mass Mb; the mean-density term does not scale with M, so it is put back before scaling"""
    w = float(np.clip(np.log10(Mb / MS[0]), 0, 1)); u = 4 * np.pi / 3 * RHOC
    def g(r):
        r = 1e3 * np.asarray(r, float); o = 0.      # the grader's radii are Mpc
        for M0, q in ((MS[0], 1 - w), (MS[1], w)):
            if q: k_ = np.sqrt(Mb / M0); o = o + q * (Mb / M0) * np.interp(np.log(np.maximum(r / k_, RG[0])), np.log(RG), PR[M0])
        return Mb + o
    return g
R32 = os.path.join(REPO, "closure_2026_12_21/NWT_new_ways_to_a_theory/NWT32R_blind_review"); src = open(os.path.join(R32, "r32_grade.py")).read().split('if __name__ == "__main__":')[0]
N = {"__file__": os.path.join(R32, "r32_grade.py"), "__name__": "r32"}; exec(compile(src, "r32_grade", "exec"), N); N["C"] = S
if not os.path.exists(os.path.join(S, "lists.npz")): os.symlink(os.path.join(R32, "cache", "lists.npz"), os.path.join(S, "lists.npz"))
G = N["harness"](N["lensfile"]("gate", 0)); N["remember"](G); fimf = dict(G["FIMF"])
if X > 0: G["M3_formB"] = calm
base = N["lensfile"]("pub", 0.0); N["relens"](G, base); keep = G["NCNT"]; out = {}
L = open(os.path.join(REPO, "closure_2026_12_23/FTC1_final_theory_card/ftc1_lens_models.py")).read().split("for x in sh:")[1].split("json.dump")[0]      # FTC1's own loop over the shifts, word for word
arm, m = "calm", "B"; exec(compile("for x in sh:" + L, "ftc1_loop", "exec"))
json.dump(dict(arm=arm, foot=foot, X=X, grow=grow + "cut" * CUT, m=out, R=G["RR"].tolist(), d=G["dvec"].tolist(), C=np.asarray(G["COV"]).tolist()), open(os.path.join(B, "lens_" + NM + ".json"), "w"))
