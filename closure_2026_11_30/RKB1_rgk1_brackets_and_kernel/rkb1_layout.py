#!/usr/bin/env python3
"""RKB1 (CRITERIA.md, sha256 e13551073c..., sections 3 and 5): a COPY of RGK1's rgk1_layout.py with one switch, the share X.
  python3 -I -B rkb1_layout.py --share 53.64        -> rkb1_layout_X53.64.npz / .json / .out (X set on both footings, halo cache cleared)
  python3 -I -B rkb1_layout.py --share 53.64 --twin -> rkb1_layout_X53.64_T3.* (wrong twin T3: the share is left at PD1's, labelled X_b;
                                                       KA-L2X must fail)
KA-L2X: the cold mass at r_ta equals X_b to 1e-9 at every node. The R_fold twin (--mutate) is not used here. RGK1's docstring follows.
RGK1 layout builder (criteria 9d568f2392, sections 2, 5, 6 KA-L1 / KA-L2, 7). The prefix of XJ1's xj1_lens3.py (up to its
"JNT2's boundary" marker) is executed read-only, as RSC1's rsc1_census.py does; at every node of XJ1's lens grid (log M 7.0 to
13.0 by 0.05, z 0 to 0.85 by 0.05) and each footing, the parameters of profile_E(ft, log M, z, "k3") are stored, with
JNT2's boundary (v_L against v*(z), main mode) deciding the reference layout. Variants: c (R_3 at the galaxy's mass),
m / p (R_3 read at M x 10^-0.2 / 10^+0.2, all else at M; section 5).
  python3 -I -B rgk1_layout.py            -> rgk1_layout.npz, rgk1_layout.json / .out
  python3 -I -B rgk1_layout.py --mutate   -> rgk1_layout_MUTATE.npz / .json / .out (wrong twin: R_fold in place of R_3)
Adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import os, sys, json, math, time, io, contextlib
import numpy as np
T0 = time.time(); CPU0 = time.process_time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RGK1 = os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule"); sys.path.insert(0, RGK1); import rgk1_layout_eval as E
XB = float(sys.argv[sys.argv.index("--share") + 1]); TWIN = "--twin" in sys.argv
XJ = os.path.join(REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface")
MUT = False; TAG = f"_X{XB:g}" + ("_T3" if TWIN else "")
FOOTS = ("canonical", "alt"); VAR = ("c", "m", "p"); DLM = {"c": 0.0, "m": -0.2, "p": 0.2}; KPC = 3.0857e19
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

src = open(os.path.join(XJ, "xj1_lens3.py")).read(); cut = src.index("# ---------------- JNT2's boundary (main mode), copied")
NS = {"__file__": os.path.join(XJ, "xj1_lens3.py"), "__name__": "xj1_lens3_lib"}
_argv = sys.argv; sys.argv = [_argv[0]]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], "xj1_lens3_prefix", "exec"), NS)
sys.argv = _argv
halo, profile_E, Mph, m_nfw, surf_kpc, C, LMG, ZG, XP = (NS[k] for k in ("halo", "profile_E", "Mph", "m_nfw", "surf_kpc", "C", "LMG", "ZG", "XP"))
XP_PD1 = dict(XP)
if not TWIN:                                                       # RKB1: the share switch (SRH1's halo() reads XP; its cache is cleared)
    for _f in ("canonical", "alt"): XP[_f] = XB
    NS["S"]["_HALO"].clear()
P(f"RKB1 share switch: X_b {XB:g}{' (TWIN T3: share left at PD1)' if TWIN else ''}; XP now {XP}; PD1 share {XP_PD1}")
P(f"RGK1 layout{' (WRONG TWIN: R_fold in place of R_3)' if MUT else ''}. XJ1 lens3 prefix executed [{time.time() - T0:.0f} s]; grid {len(LMG)} x {len(ZG)}; X {XP}")

SH = (2, len(VAR), len(LMG), len(ZG)); G = {k: np.zeros(SH) for k in E.KEYS}; ABOVE = np.zeros((2, len(LMG), len(ZG)), bool); R3K = np.zeros(SH)
for a, ft in enumerate(FOOTS):
    for i, lm in enumerate(LMG):
        for j, z in enumerate(ZG):
            lm, z = float(lm), float(z)
            ab = C.vL_kms(10 ** lm, z) > C.vstar_kms(ft, z, "main"); ABOVE[a, i, j] = ab
            X, xs, xta, xf, rM = halo(ft, lm, z); mt = float(m_nfw(xta / xs))
            for b, v in enumerate(VAR):
                if ab: xset = 0.0
                elif MUT: xset = min(1.0 * xf, xta)
                else: xset = min(surf_kpc(ft, z, lm + DLM[v], 7) * KPC / rM, xta)
                if xset <= 0: mode, Cin, CRs, t = 0, 0.0, 0.0, 1.0
                else:
                    Cin = float(min(Mph(xset), X)); CRs = float(X * m_nfw(min(xset, xta) / xs) / mt)
                    if xset < xta: mode, t = 1, (X - Cin) / (X - CRs)
                    else: mode, t = 2, 1.0
                for k_, val in zip(E.KEYS, (X, xs, xta, xf, rM, mt, xset, Cin, CRs, t, mode)): G[k_][a, b, i, j] = val
                R3K[a, b, i, j] = xset * rM / KPC
P(f"grid built [{time.time() - T0:.0f} s]; nodes above v*(z): canonical {int(ABOVE[0].sum())}, alt {int(ABOVE[1].sum())} of {ABOVE[0].size}")

# KA-L1: Milky Way (RSC1's KA1)
LMW = math.log10(6.681e10); ka1 = True; KA = {}
for a, ft in enumerate(FOOTS):
    X, xs, xta, xf, rM = halo(ft, LMW, 0.0)
    r3 = (min(xf, xta) if MUT else min(surf_kpc(ft, 0.0, LMW, 7) * KPC / rM, xta)) * rM / KPC; rf = xf * rM / KPC
    ok = abs(r3 - 99.0) <= 1.0 and abs(rf - 186.0) <= 1.0; ka1 &= ok
    P(f"KA-L1 [{ft}] Milky Way log M_b {LMW:.3f}, z 0: R_set {r3:.2f} kpc (99 +- 1), R_fold {rf:.2f} kpc (186 +- 1) -> {'PASS' if ok else 'FAIL'}")
KA["KA-L1"] = bool(ka1)
# KA-L2: the evaluator against XJ1's profile_E at 50 radii per node; cold mass at r_ta equals X
d2 = 0.0; dX = 0.0; dXb = 0.0
for a, ft in enumerate(FOOTS):
    for b, v in enumerate(VAR):
        for i, lm in enumerate(LMG):
            for j, z in enumerate(ZG):
                p = E.node_params(G, a, b, i, j); xf = p["xf"]
                f = 0.0 if p["mode"] == 0 else (p["xset"] / xf if p["xset"] < p["xta"] else 10.0 * p["xta"] / xf)
                _, M3x, inf = profile_E(ft, float(lm), float(z), f)
                xx = np.geomspace(1e-3, 1.5 * p["xta"], 50); ref = np.asarray(M3x(xx), float); mine = E.M3(p, xx)
                d2 = max(d2, float(np.max(np.abs(mine - ref) / np.maximum(np.abs(ref), 1e-300))))
                dX = max(dX, abs(float(E.M3(p, p["xta"])) / p["X"] - 1)); dXb = max(dXb, abs(float(E.M3(p, p["xta"])) / XB - 1))
                if v == "c" and p["mode"] > 0 and not MUT:                 # the central variant is profile_E's own "k3" case
                    _, M3k, ik = profile_E(ft, float(lm), float(z), "k3")
                    d2 = max(d2, abs(ik["xset"] / p["xset"] - 1), float(np.max(np.abs(np.asarray(M3k(xx), float) - mine) / np.maximum(np.abs(mine), 1e-300))))
ka2 = d2 <= 1e-9 and dX <= 1e-9; KA["KA-L2"] = bool(ka2)
kaX = dXb <= 1e-9; KA["KA-L2X"] = bool(kaX); ka2 = ka2 and kaX
P(f"KA-L2X cold mass at r_ta / X_b - 1: max {dXb:.1e} -> {'PASS' if kaX else 'FAIL'}")
P(f"KA-L2 evaluator vs XJ1's profile_E (50 radii x {2 * 3 * len(LMG) * len(ZG)} nodes): max rel dev {d2:.1e}; cold mass at r_ta / X - 1: max {dX:.1e} -> {'PASS' if ka2 else 'FAIL'}")
# reported: R_3 / R_fold and t over the lens range, z 0 and 0.3
for a, ft in enumerate(FOOTS):
    for z0 in (0.0, 0.3):
        j = int(np.argmin(np.abs(ZG - z0)))
        sel = [i for i, lm in enumerate(LMG) if 9.0 <= lm <= 11.5]
        rr = [G["xset"][a, 0, i, j] / G["xf"][a, 0, i, j] for i in sel if G["mode"][a, 0, i, j] > 0]
        P(f"[{ft}] z {z0}: log M 9 to 11.5: R_set / R_fold {min(rr):.3f} to {max(rr):.3f}; x_ta / x_set {min(G['xta'][a, 0, i, j] / max(G['xset'][a, 0, i, j], 1e-30) for i in sel):.2f} to {max(G['xta'][a, 0, i, j] / max(G['xset'][a, 0, i, j], 1e-30) for i in sel):.2f}; t {min(G['t'][a, 0, i, j] for i in sel):.3f} to {max(G['t'][a, 0, i, j] for i in sel):.3f}")
# KA-N references: the exact layout (central variant) at 300 random (M, z) per footing, off the grid (seed 52)
rng = np.random.default_rng(52); KLM = rng.uniform(8.0, 12.3, 300); KZ = rng.uniform(0.02, 0.8, 300)
KN = {k: np.zeros((2, 300)) for k in E.KEYS}; KNab = np.zeros((2, 300), bool)
for a, ft in enumerate(FOOTS):
    for n, (lm, z) in enumerate(zip(KLM, KZ)):
        lm, z = float(lm), float(z); ab = C.vL_kms(10 ** lm, z) > C.vstar_kms(ft, z, "main"); KNab[a, n] = ab
        X, xs, xta, xf, rM = halo(ft, lm, z); mt = float(m_nfw(xta / xs))
        xset = 0.0 if ab else (min(xf, xta) if MUT else min(surf_kpc(ft, z, lm, 7) * KPC / rM, xta))
        if xset <= 0: mode, Cin, CRs, t = 0, 0.0, 0.0, 1.0
        else:
            Cin = float(min(Mph(xset), X)); CRs = float(X * m_nfw(min(xset, xta) / xs) / mt)
            mode, t = (1, (X - Cin) / (X - CRs)) if xset < xta else (2, 1.0)
        for k_, val in zip(E.KEYS, (X, xs, xta, xf, rM, mt, xset, Cin, CRs, t, mode)): KN[k_][a, n] = val
P(f"KA-N reference layouts: 300 per footing, log M 8 to 12.3, z 0.02 to 0.8; above v*: {int(KNab[0].sum())} / {int(KNab[1].sum())}  [{time.time() - T0:.0f} s]")
np.savez(os.path.join(HERE, f"rkb1_layout{TAG}.npz"), LMG=LMG, ZG=ZG, ABOVE=ABOVE, R3_kpc=R3K, foots=np.array(FOOTS), variants=np.array(VAR), twin=MUT, KA_ok=bool(ka1 and ka2),
         KAN_lm=KLM, KAN_z=KZ, KAN_above=KNab, **G, **{f"KAN_{k}": v for k, v in KN.items()})
RES = dict(lane="RKB1", part="layout at share X_b", criteria="sha256 e13551073c", X_b=XB, twin=MUT, KA=KA, KA_ok=bool(ka1 and ka2), X=XP, n_above={ft: int(ABOVE[a].sum()) for a, ft in enumerate(FOOTS)},
           runtime_s=time.time() - T0, cpu_s=time.process_time() - CPU0, note="Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
P(f"KA-L1 and KA-L2: {'PASS' if RES['KA_ok'] else 'A KNOWN ANSWER FAILS: the chains must print no label'}")
P(f"Compute: wall {RES['runtime_s']:.0f} s, CPU {RES['cpu_s']:.0f} s. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
json.dump(RES, open(os.path.join(HERE, f"rkb1_layout{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"rkb1_layout{TAG}.out"), "w").write("\n".join(OUT) + "\n")
