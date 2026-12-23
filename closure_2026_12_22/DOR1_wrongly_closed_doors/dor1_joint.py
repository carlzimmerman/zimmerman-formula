#!/usr/bin/env python3
"""DOR1 recomputation 7, the skeptic's check on road R24: "the law on ordinary matter + a share (0 to 1) of the counted cold lump, one spread p" on BOTH lens samples at once: the gate's (KRR, 73.68, masses put right, F10) and Li et al.'s (30.58, masses already right).
dor1_lensfloor.py showed that the gate's lenses alone no longer close this class for one of NWT32R's two repairs. Here: for every spread, the share (seven to eight mass nodes, 0 to 1, never falling or free) that makes the larger of the two excesses (chi2 less its line) least. Convex in the share, so one descent per spread; three starts compared.
    DOR1_TMP=<scratch> nice -n 10 python3 -B dor1_joint.py -> dor1_joint.out / .json
Known answers: NWT33's floor on stored masses 75.4 / 77.1 (this coarser share must come within 0.6 above, never below); law alone on Li et al. 74.0 / 58.7.
    MUTATE=1: Li et al.'s data put equal to the law alone + the whole lump at spread 3: the joint excess must fall below zero for A_own and the known answer must fail, exit 1.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, sys
sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); N = os.path.abspath(os.path.join(H, "..", "..", "closure_2026_12_21", "NWT_new_ways_to_a_theory")); T = os.environ["DOR1_TMP"]; sys.path.insert(0, os.path.join(N, "NWT33_wanted_share"))
MUT = bool(os.environ.get("MUTATE"))   # read before the import below, which clears it
import numpy as np, nwt33_lib as L
from scipy.optimize import minimize
O = []; P = lambda s: (print(s, flush=True), O.append(s)); Li = np.load(os.path.join(N, "NWT29_joint_lenses", "cache", "li.npz")); ii = Li["ALL"]; PL = np.linalg.inv(Li["C1"][np.ix_(ii, ii)]) * (64 - len(ii) - 2) / 63
NODES = np.arange(9.0, 12.51, 0.5); K = len(NODES); hats = lambda lg: np.array([np.interp(lg, NODES, np.eye(K)[g]) for g in range(K)]).T; WK = np.linalg.cholesky(L.PK); PUFFS = (1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 8.0)
def lump(M, p): LL = L.lump_gal(M); return L.ev(L.puffed(lambda m, k: 1.0, p), LL[:, None], np.maximum(L.RG, 1e-9)[None] * 1e3, "lens") * L.COLDF * np.array([L.lump(m, L.RG * 1e3, 0.3, coldf=1.0) for m in LL])
def gate(k, f, p): R = np.load(os.path.join(T, f"resp_{k}_{f}.npz")); lga = R["lga"]; V = np.einsum("aik,ak->ai", R["R60"], np.diff(lump(10 ** lga, p), prepend=0.0, axis=1)); return WK.T @ (R["m0"] - L.DK)[L.IX], WK.T @ (V.T @ hats(lga))[L.IX]
def li(f, p):
    a = np.zeros(len(Li["D1"])); B = np.zeros((len(a), K))
    for w, m, TT in ((Li["W1_A"], 10 ** Li["u1"], None), (0.013 * Li["W2_A"], 3 * 10 ** Li["u2"], Li["TH"])):
        c = lump(m, p); h = hats(np.log10(m))
        for j in np.where(w > 0)[0]: t = Li["TL"] if TT is None else TT[j]; a += w[j] * (t @ np.diff(L.base(m[j], L.RG * 1e3, f, True) * np.ones(len(L.RG)), prepend=0.0)); B += w[j] * np.outer(t @ np.diff(c[j], prepend=0.0), h[j])
    return a[ii], B[ii]
def solve(rows, rising):
    """least over s of max(|A + B s|^2 - line)"""
    A = [(0.1 * 0 + a, b, l) for a, b, l in rows]; val = lambda s: [float((a + b @ s) @ (a + b @ s)) - l for a, b, l in A]; best = []
    C = [dict(type="ineq", fun=lambda x, a=a, b=b, l=l: x[-1] - ((a + b @ x[:-1]) @ (a + b @ x[:-1]) - l) / 10, jac=lambda x, a=a, b=b: np.r_[-2 * b.T @ (a + b @ x[:-1]) / 10, 1.0]) for a, b, l in A]
    if rising: D = np.c_[np.diff(np.eye(K), axis=0), np.zeros(K - 1)]; C.append(dict(type="ineq", fun=lambda x: D @ x, jac=lambda x: D))
    for s0 in (np.zeros(K), np.full(K, 0.5), np.ones(K)):
        x = minimize(lambda x: x[-1], np.r_[s0, max(val(s0)) / 10], jac=lambda x: np.eye(K + 1)[-1], bounds=[(0, 1)] * K + [(None, None)], constraints=C, method="SLSQP", options=dict(maxiter=400, ftol=1e-10)).x[:-1]; x = np.clip(x, 0, 1); x = np.maximum.accumulate(x) if rising else x; v = val(x); best.append((max(v), v, x))
    best.sort(key=lambda b: b[0]); return best[0] + (best[-1][0] - best[0][0],)
ok = True; J = {}; WL = np.linalg.cholesky(PL)
for f, kn, kl in (("canonical", 75.4, 74.0), ("alt", 77.1, 58.7)):
    G = {p: li(f, p) for p in PUFFS}; dL = Li["D1"][ii] if not MUT else G[3.0][0] + G[3.0][1].sum(1); LR = {p: (WL.T @ (G[p][0] - dL), WL.T @ G[p][1], 30.58) for p in PUFFS}; c = abs(LR[1.0][0] @ LR[1.0][0] - kl) < 0.1; ok &= bool(c); P(f"[{f}] law alone on Li et al.: {LR[1.0][0] @ LR[1.0][0]:.1f} (known {kl}): {'PASS' if c else 'FAIL'}")
    for ris in (True, False): b = min(((solve([LR[p]], ris), p) for p in PUFFS), key=lambda z: z[0][0]); P(f"    Li et al. alone, share {'never falling' if ris else 'free at every mass'}: least chi2 {b[0][0] + 30.58:.1f} at spread {b[1]:g}, share at log Mb 9 to 12.5: " + " ".join(f"{x:.2f}" for x in b[0][2]))
    for k in ("stored", "gas32", "nb32", "A_own", "B_own", "A_own-0.1", "A_own+0.1"):
        KR = {p: gate(k, f, p) + (73.68,) for p in PUFFS}; o = []
        for ris in (True, False):
            a = min(((solve([KR[p]], ris), p) for p in PUFFS), key=lambda z: z[0][0]); b = min(((solve([KR[p], LR[p]], ris), p) for p in PUFFS), key=lambda z: z[0][0]); o.append((a, b)); J[f"{f}|{k}|{'rising' if ris else 'free'}"] = dict(gate=a[0][0] + 73.68, gate_p=a[1], joint=b[0][0], joint_gate=b[0][1][0] + 73.68, joint_li=b[0][1][1] + 30.58, p=b[1], share=list(b[0][2]), starts=b[0][3])
        s = ""
        if k == "stored": g = o[0][0][0][0] + 73.68; c = -0.06 <= g - kn <= 0.6; ok &= bool(c); s = f"  known answer {kn}: {'PASS' if c else 'FAIL'}"
        P(f"    {k:9s} never falling: gate alone {o[0][0][0][0] + 73.68:6.1f} | both: gate {o[0][1][0][1][0] + 73.68:6.1f}, Li {o[0][1][0][1][1] + 30.58:5.1f}, larger excess {o[0][1][0][0]:+6.1f} at spread {o[0][1][1]:g} {'BOTH MET' if o[0][1][0][0] <= 0 else ''} || free at every mass: gate alone {o[1][0][0][0] + 73.68:6.1f} | both: gate {o[1][1][0][1][0] + 73.68:6.1f}, Li {o[1][1][0][1][1] + 30.58:5.1f}, larger excess {o[1][1][0][0]:+6.1f} at spread {o[1][1][1]:g} {'BOTH MET' if o[1][1][0][0] <= 0 else ''}{s}")
P("Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED."); t = "_MUTATE" if MUT else ""; open(os.path.join(H, f"dor1_joint{t}.out"), "w").write("\n".join(O) + "\n"); MUT or json.dump(J, open(os.path.join(H, "dor1_joint.json"), "w")); sys.exit(0 if ok else 1)
