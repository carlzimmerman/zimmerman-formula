#!/usr/bin/env python3
"""NWT29 step 1b: Li et al.'s side. lip1.py's own functions, loaded as NWT12R's blind_ratio.py loads them, with its cached lens population. The lens and host
terms are written as matrices on mass steps and compared with lip1's own functions; form B is returned at NWT12R's case A first.
    nice -n 10 python3 -B nwt29_li_build.py  -> cache/li.npz (not committed), nwt29_li_build.out
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, io, sys, contextlib, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); OUT = []; sys.dont_write_bytecode = True
def say(s): print(s, flush=True); OUT.append(s)
F = os.path.join(REPO, "closure_2026_12_16/LIP1_li_isolated_profile_test/lip1.py"); src = open(F).read(); pop0 = src.index("d = fits.open(GRP"); j = src.index("MODELS = {}"); k = src.index("def stack(")
n0 = dict(__file__=F, __name__="lib"); sys.argv = [F]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:pop0], F, "exec"), n0)
pop = np.load(os.path.join(HERE, "..", "NWT12R_blind_review", "blind_pop.npz")); lm, qu = pop["lm"], pop["qu"]; n0.update(w_eq=np.ones(len(lm))); exec(compile(src[k:j], F, "exec"), n0); NS = n0["NS"]; Rl = n0["Rl"]
LX = np.arange(9.55, 11.7, .3); gm = np.interp(lm, LX, [.130, .067, .025, -.004, -.024, -.022, -.065, -.143]); b0 = np.log10(10 ** lm * (1 + 10 ** (-.69 * lm + 6.63))); E = np.where(qu, .15, 0.)
CASE = {"A": b0 - .010 + E, "A1": b0 + np.where(qu, .167, -.048), "A2": b0 + gm + E, "A3": np.log10(10 ** (lm - .010 + E) + 10 ** lm * 10 ** (-.69 * lm + 6.63)), "B": b0 - .063 + E}
ok = True
for f, ref in (("canonical", 1.206), ("alt", 1.196)):
    n0["lmG"] = CASE["A"]; r = n0["full"](n0["stack"](f, "c", n0["w_eq"]), n0["D1"], n0["C1"]); a = r["ABS"]["G1M"]; g = abs(round(a["A"], 3) - ref) < 1e-9; ok &= g; say(f"C3 form B {f}: ratio at 0.5-1.1 Mpc {a['A']:.3f} +- {a['sigma']:.3f}, chi2 {r['ABS_chi2']:.2f} p {r['ABS_p']:.2g}; NWT12R {ref} -> {'PASS' if g else 'FAIL'}")
RG, RMID, RS, UU, RO, RN, PG = (np.asarray(NS[x]) for x in ("RG", "RMID", "RS", "UU", "RO", "RN", "PG")); n = len(RG); lr = np.log(RMID); K = np.zeros((len(RS), n - 1))
for i, R in enumerate(RS):
    u = UU * math.acosh(max(RG[-1] / R, 1.0)); r = R * np.cosh(u); w = np.zeros(len(u)); w[1:] += 0.5 * np.diff(u); w[:-1] += 0.5 * np.diff(u); w *= 2 * r
    x = np.log(r); q = np.clip(np.searchsorted(lr, x, side="right") - 1, 0, n - 3); t = np.where(x < lr[0], 0.0, (x - lr[q]) / (lr[q + 1] - lr[q])); kp = x <= lr[-1]; K[i] = np.bincount(q[kp], (w * (1 - t))[kp], n - 1) + np.bincount(q[kp] + 1, (w * t)[kp], n - 1)
Sig = K / (4 * math.pi * RMID ** 2 * np.diff(RG)); g = Sig * RS[:, None] ** 2; cum = np.vstack([np.zeros((1, n - 1)), np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(np.log(RS))[:, None], 0)]) * 2 * math.pi
M2 = np.hstack([np.ones((len(RS), 1)), math.pi * RS[0] ** 2 * Sig[:1] + cum])
def ip(xq, xp, A): xq = np.log(xq); xp = np.log(xp); q = np.clip(np.searchsorted(xp, xq, side="right") - 1, 0, len(xp) - 2); t = np.clip((xq - xp[q]) / (xp[q + 1] - xp[q]), 0, 1)[:, None]; return A[q] * (1 - t) + A[q + 1] * t
esd = lambda A, gr: ip(Rl, gr, (A / (math.pi * gr[:, None] ** 2) - np.gradient(A, np.log(gr), axis=0) / (2 * math.pi * gr[:, None] ** 2)) / 1e12)
TL = esd(ip(RO, RS, M2), RO); CP = ip(PG, RS, M2); dC = np.diff(CP, axis=0)
def host(lg): Mg = 10 ** lg; s = 0.68 * min(3.0, math.sqrt(NS["G"] * Mg * NS["MS"] / 1e-15) / NS["MPC"]); return esd((RN > s)[:, None] * CP[:1] + NS["frac"](RN[:, None], s, NS["PM"][None, :]) @ dC, RN)
u1 = np.unique(np.concatenate([np.round(v, 2) for v in CASE.values()])); u2 = np.unique(np.concatenate([np.round(v, 1) for v in CASE.values()])); S = dict(TL=TL, TH=np.array([host(v) for v in u2]), u1=u1, u2=u2, Rl=Rl, D1=n0["D1"], C1=n0["C1"], G1M=n0["GIDX"]["G1M"], ALL=n0["ALL"], RG=RG)
for c, v in CASE.items(): S["W1_" + c] = np.bincount(np.searchsorted(u1, np.round(v, 2)), minlength=len(u1)) / len(v); S["W2_" + c] = np.bincount(np.searchsorted(u2, np.round(v, 1)), minlength=len(u2)) / len(v)
S["rta1"] = np.array([[NS["r_ta"](f, float(v), "c") for v in u1] for f in ("canonical", "alt")]); S["rta2"] = np.array([[NS["r_ta"](f, float(v) + math.log10(3), "c") for v in u2] for f in ("canonical", "alt")])
B3 = NS["M3_formB"]; m = 0.0                                              # matrix against lip1's functions on form B itself (a full, broken profile)
for f in ("canonical", "alt"):
    for i in range(0, len(u1), 40): h = n0["lens_esd"](f, u1[i], "c", Rl); m = max(m, float(np.max(np.abs(TL @ np.diff(B3(f, 10 ** u1[i], 0.3, 3, "R6cX")(RG), prepend=0.0) - h)) / np.max(np.abs(h))))
    for i in range(0, len(u2), 6):
        h = n0["host_esd"](f, u2[i], "c", Rl); NS["_cache"].clear(); p = S["TH"][i] @ np.diff(np.asarray(NS["host_M3"]("B", f, 3, 0.3, 3 * 10 ** u2[i], "R6cX")(RG)), prepend=0.0); m = max(m, float(np.max(np.abs(p - h)) / np.max(np.abs(h))))
ok &= m < 1e-6; say(f"matrix against lip1's lens and host terms (form B, both footings): largest relative difference {m:.1e} -> {'PASS' if m < 1e-6 else 'FAIL'}; masses {u1[0]:.2f} to {u1[-1]:.2f}, hosts to {u2[-1] + math.log10(3):.2f}, radii {len(Rl)}, graded {len(S['ALL'])}")
np.savez(os.path.join(HERE, "cache", "li.npz"), **S); open(os.path.join(HERE, "nwt29_li_build.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if ok else 1)
