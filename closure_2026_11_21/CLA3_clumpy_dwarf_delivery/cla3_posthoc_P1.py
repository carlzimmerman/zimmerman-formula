#!/usr/bin/env python3
"""CLA3 post hoc P1 (AMENDMENTS.md P1; POST HOC, written after cla3_grade.out; reported only, no word).
(a) amount words on the unresolved rung-0 fit (D_fit, sigma_fit); (b) on the finest ladder rung (D_fit 10^L_2,
sigma^2 = sigma_fit^2 + sigma_lad^2 + s_2^2), with both MUTATE twins on each; (c) fit sensitivity with the two runs whose
z 0 centre looks caught in a merger (9.4 draw 23: D_2 0.29, z 0.3 mass 0.59 dex below z 0; 9.0 draw 3: f_k = 0 at z 0)
left out. Runs the frozen grader in memory (its file writes removed), so all numbers come from the same code.
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, io, math, contextlib, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.argv = ["x"]
src = open(os.path.join(HERE, "cla3_grade.py")).read()
cut = src.index('json.dump(RES, open(os.path.join(HERE, "cla3_grade.json")')
G = {"__file__": os.path.join(HERE, "cla3_grade.py"), "__name__": "lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:cut], G["__file__"], "exec"), G)
FITS, LAD, ANS, AN, RUNSET, fit = G["FITS"], G["LAD"], G["ANS"], G["AN"], G["RUNSET"], G["fit"]
TS, ZS, KS, LO, Z95 = (9.4, 9.0), (0.0, 0.3), (2, 3), 0.794, 1.645
out = []; R = {}
def P(s): out.append(s); print(s)
def word(vals):
    if all(v[0] >= LO for v in vals.values()): return "DWARFS DELIVERED"
    sh = [c for c, v in vals.items() if v[0] * 10 ** (Z95 * v[1]) < LO]
    if sh: return f"DWARFS SHORT ({len(sh)} of 8 cells: " + ", ".join(f"{c[0]}/z{c[1]}/k{c[2]}" for c in sh) + ")"
    return "DWARFS BORDERLINE (NOT DECIDED)"
for ft in ("canonical", "alt"):
    for lab in ("rung 0 (unresolved)", "finest rung (eps_c / 2.25)"):
        H, Sx = {}, {}
        for T in TS:
            for z in ZS:
                for k in KS:
                    f = FITS[(ft, T, z, k)]; L = LAD[(ft, z, k)]
                    if lab.startswith("rung 0"): c, sg, sl = 0.0, f["sig_fit"], 0.0
                    else: c, sg, sl = L["L2"], math.sqrt(f["sig_fit"] ** 2 + L["sig_lad"] ** 2 + (L["L2"] - L["L1"]) ** 2), math.sqrt(L["sig_lad"] ** 2 + (L["L2"] - L["L1"]) ** 2)
                    H[(T, z, k)] = (f["D_fit"] * 10 ** c, sg); Sx[(T, z, k)] = (ANS[(T, z)]["cells"][(ft, k)]["D"] * 10 ** c, sl)
        w = word(H); m1 = word({c: (2.5 * v[0], v[1]) for c, v in H.items()}); m2 = word(Sx)
        R[f"{ft}|{lab}"] = dict(word=w, MU1=m1, MU2=m2, cells={f"{c}": dict(D=v[0], D_up95=v[0] * 10 ** (Z95 * v[1])) for c, v in H.items()})
        P(f"[{ft}] {lab}: " + "; ".join(f"{c[0]}/z{c[1]}/k{c[2]} {v[0]:.3f} (up95 {v[0] * 10 ** (Z95 * v[1]):.3f})" for c, v in H.items()))
        P(f"[{ft}] {lab}: word {w}; MU1 (x 2.5) {m1}; MU2 (S for H) {m2}")
DROP = {9.4: [23], 9.0: [3]}
for ft in ("canonical", "alt"):
    for T in TS:
        for z in ZS:
            for k in KS:
                ss = [s for s in RUNSET[T] if s not in DROP[T]]; As = [AN[(T, s, z)] for s in ss]
                fr = fit([A["lMb"] for A in As], [math.log10(A["cells"][(ft, k)]["D"]) for A in As], T)
                R[f"{ft}|drop|{T}|z{z}|k{k}"] = dict(n=len(As), D_fit=10 ** fr["icpt"], **fr)
                P(f"[{ft}] sensitivity without {DROP[T]} at {T} z {z} k {k}: n {len(As)}, slope {fr['slope']:+.2f}, D_fit (rung 0) {10 ** fr['icpt']:.3f} "
                  f"(was {FITS[(ft, T, z, k)]['D_fit']:.3f}), finest rung x 10^L2 {10 ** (fr['icpt'] + LAD[(ft, z, k)]['L2']):.3f}, residual sigma {fr['res_sig']:.3f} dex")
Sf = G["load"]("S", 9.4, 0, 58, 0.444444)
if Sf is not None:
    for z in ZS:
        A2 = G["analyse"](Sf, z); A0 = ANS[(9.4, z)]
        for ft in ("canonical", "alt"):
            P(f"[{ft}] S control at 9.4, z {z}: rung 0 (CLA2 file) D2 / D3 {A0['cells'][(ft, 2)]['D']:.3f} / {A0['cells'][(ft, 3)]['D']:.3f} (logMb {A0['lMb']:.3f}); "
              f"rung 2 (eps_c / 2.25, N_g 58) {A2['cells'][(ft, 2)]['D']:.3f} / {A2['cells'][(ft, 3)]['D']:.3f} (logMb {A2['lMb']:.3f})")
P("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
open(os.path.join(HERE, "cla3_posthoc_P1.out"), "w").write("\n".join(out) + "\n")
json.dump(R, open(os.path.join(HERE, "cla3_posthoc_P1.json"), "w"), indent=1, default=float)
