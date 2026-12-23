#!/usr/bin/env python3
"""DOR1 recomputation 5: is there ONE smooth cold profile (at most 5.41 M_b, any shape) beside the law on ordinary matter that meets the gate's lenses (KRR, 73.68) and Li et al.'s (30.58) once the gate's lens masses are put right (F10)?
NWT29 said NONE EXISTS / BETWEEN with the KiDS masses 0.095 dex too heavy; its Li et al. part already had the right masses. Same class (7 mass nodes, steps of 0.30 or 0.15 dex out to the turnaround radius), same Li matrices (li.npz), KRR on this lane's repaired matrices. Its third row (RAW11) is left out: NWT30 found its errors 1.44 times too large.
The larger of the two excesses (chi2 less its line) is made as small as it goes; both are convex, so one descent finds it; three starts are compared.
    DOR1_TMP=<scratch> nice -n 10 python3 -B dor1_profile.py -> dor1_profile.out / .json     Known answers on stored masses: KRR alone 84.10 / 78.70 canonical; Li et al. alone 31.7 / 24.4 and 32.2 / 27.2.
    MUTATE=1: Li et al.'s data times 1.3; the known answers must fail, exit 1.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys
sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); N = os.path.abspath(os.path.join(H, "..", "..", "closure_2026_12_21", "NWT_new_ways_to_a_theory")); T = os.environ["DOR1_TMP"]; sys.path.insert(0, os.path.join(N, "NWT33_wanted_share"))
MUT = bool(os.environ.get("MUTATE"))   # read before the import below, which clears it
import numpy as np, nwt33_lib as L
from scipy.optimize import minimize
O = []; P = lambda s: (print(s, flush=True), O.append(s)); Li = np.load(os.path.join(N, "NWT29_joint_lenses", "cache", "li.npz")); ii = Li["ALL"]; PL = np.linalg.inv(Li["C1"][np.ix_(ii, ii)]) * (64 - len(ii) - 2) / 63; dL = Li["D1"][ii] * (1.3 if MUT else 1)
NODES = np.arange(9.0, 12.01, 0.5); hats = lambda lg: np.array([np.interp(lg, NODES, np.eye(7)[g]) for g in range(7)]).T; NB = {0.30: 4, 0.15: 8}
def shape(dex, rta): e = np.log(10 ** (-dex * np.arange(NB[dex], -1, -1.0)) * rta); l = np.log(np.maximum(L.RG, 1e-300)); return np.clip((l[None] - e[:-1, None]) / np.diff(e)[:, None], 0, 1)
GI = np.concatenate([L.Z[k] for k in L.Z.files if k.startswith("G_")]); GI = np.array(sorted(set(GI.tolist()))); WK = np.linalg.inv(L.COV[np.ix_(GI, GI)]); dK = L.DK[GI]
def lens(k, f, q, dex):
    R = np.load(os.path.join(T, f"resp_{k}_{f}.npz")); lga = R["lga"]; M = 10 ** lga; R60 = R["R60"]; m0 = R["m0"].copy(); rta = 10 ** np.interp(lga, Li["u1"], np.log10(Li["rta1"][q]))
    h = hats(lga); B = np.zeros((len(m0), 7, NB[dex]))
    for a in range(len(M)): B += np.einsum("ib,g->igb", R60[a] @ np.diff(shape(dex, rta[a]), prepend=0.0, axis=1).T * M[a], h[a])
    return m0[GI], B.reshape(len(m0), -1)[GI]
def li(f, q, dex):
    w1, w2 = Li["W1_A"], Li["W2_A"]; m1, m2 = 10 ** Li["u1"], 3 * 10 ** Li["u2"]; b = lambda m: np.diff(L.base(m, L.RG * 1e3, f, True) * np.ones(len(L.RG)), prepend=0.0); a = np.zeros(len(Li["D1"])); B = np.zeros((len(a), 7, NB[dex])); h1, h2 = hats(np.log10(m1)), hats(np.log10(m2))
    for j in np.where(w1 > 0)[0]: a += w1[j] * (Li["TL"] @ b(m1[j])); B += w1[j] * np.einsum("ib,g->igb", Li["TL"] @ np.diff(shape(dex, Li["rta1"][q][j]), prepend=0.0, axis=1).T * m1[j], h1[j])
    for j in np.where(w2 > 0)[0]: a += 0.013 * w2[j] * (Li["TH"][j] @ b(m2[j])); B += 0.013 * w2[j] * np.einsum("ib,g->igb", Li["TH"][j] @ np.diff(shape(dex, Li["rta2"][q][j]), prepend=0.0, axis=1).T * m2[j], h2[j])
    return a[ii], B.reshape(len(a), -1)[ii]
def solve(K, G, nb, use, cap):
    ev = lambda t: {"K": ((K[0] + K[1] @ t - dK) @ WK @ (K[0] + K[1] @ t - dK) - 73.68, 2 * (WK @ (K[0] + K[1] @ t - dK)) @ K[1]), "L": ((G[0] + G[1] @ t - dL) @ PL @ (G[0] + G[1] @ t - dL) - 30.58, 2 * (PL @ (G[0] + G[1] @ t - dL)) @ G[1])}
    n = 7 * nb; Q = np.zeros((7, n + 1)); [Q.__setitem__((g, slice(g * nb, (g + 1) * nb)), 1) for g in range(7)]; rng = np.random.default_rng(0); out = []
    for s in range(3):
        t0 = np.zeros(n) if s == 0 else rng.dirichlet(np.full(nb, 0.5), 7).ravel(); cons = [dict(type="ineq", fun=lambda x: 1 - Q @ x, jac=lambda x: -Q)] + [dict(type="ineq", fun=lambda x, u=u: x[-1] - ev(x[:-1] * cap)[u][0] / 10, jac=lambda x, u=u: np.r_[-ev(x[:-1] * cap)[u][1] * cap / 10, 1.0]) for u in use]
        x = minimize(lambda x: x[-1], np.r_[t0, max(ev(t0 * cap)[u][0] for u in use) / 10], jac=lambda x: np.eye(n + 1)[-1], bounds=[(0, 1)] * n + [(None, None)], constraints=cons, method="SLSQP", options=dict(maxiter=500, ftol=1e-9)).x[:-1]; x = np.maximum(x, 0); x = (x.reshape(7, nb) / np.maximum(x.reshape(7, nb).sum(1, keepdims=True), 1)).ravel() * cap; e = ev(x); out.append((max(e[u][0] for u in use), e["K"][0] + 73.68, e["L"][0] + 30.58, x))
    out.sort(key=lambda o: o[0]); return out[0] + (out[-1][0] - out[0][0],)
SETS = [k for k in ("stored", "gas32", "nb32", "A_own", "B_own", "A_own-0.1", "A_own+0.1") if os.path.exists(os.path.join(T, f"resp_{k}_alt.npz"))]; J = {}; ok = True
for q, f in enumerate(L.FEET):
    for dex in (0.30, 0.15):
        G = li(f, q, dex); l = solve((np.zeros(len(GI)), np.zeros((len(GI), 7 * NB[dex]))), G, NB[dex], "L", 5.41); w = {("canonical", .3): 31.7, ("canonical", .15): 24.4, ("alt", .3): 32.2, ("alt", .15): 27.2}[f, dex]; c = abs(l[2] - w) < 0.15; ok &= c; P(f"[{f}] steps {dex} dex. Li et al. alone, any profile up to 5.41 M_b: {l[2]:.1f} (NWT29 {w}): {'PASS' if c else 'FAIL'}")
        for k in SETS:
            K = lens(k, f, q, dex); a = solve(K, G, NB[dex], "K", 5.41); b = solve(K, G, NB[dex], "KL", 5.41); d = solve(K, G, NB[dex], "KL", 20.0); e8 = solve(K, G, NB[dex], "KL", 80.0); J[f"{f}|{dex}|{k}"] = dict(krr=a[1], krr_li=a[2], joint=b[0], jk=b[1], jl=b[2], prof=list(b[3]), joint20=d[0], joint80=e8[0], jk80=e8[1], jl80=e8[2]); s = ""
            if k == "stored" and f == "canonical": c = abs(a[1] - (84.10 if dex == .3 else 78.70)) < 0.15; ok &= c; s = f"   known answer {84.10 if dex == .3 else 78.70}: {'PASS' if c else 'FAIL'}"
            P(f"    {k:9s} KRR alone {a[1]:6.1f} (Li there {a[2]:5.1f}) | both: KRR {b[1]:6.1f}, Li {b[2]:5.1f}, larger excess {b[0]:+6.1f} {'BOTH MET' if b[0] <= 0 else ''} | up to 20 M_b: {d[0]:+6.1f} | up to 80 M_b: {e8[0]:+6.1f} (KRR {e8[1]:.1f}, Li {e8[2]:.1f}) | starts agree to {max(a[4], b[4]):.2f}{s}")
P("Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED."); t = "_MUTATE" if MUT else ""; open(os.path.join(H, f"dor1_profile{t}.out"), "w").write("\n".join(O) + "\n"); MUT or json.dump(J, open(os.path.join(H, "dor1_profile.json"), "w")); sys.exit(0 if ok else 1)
