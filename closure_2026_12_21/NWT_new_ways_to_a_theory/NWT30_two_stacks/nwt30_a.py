#!/usr/bin/env python3
"""NWT30 part A: controls and counting. nice -n 10 python3 -B nwt30_a.py -> nwt30_a.out / .json. No model is loaded.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json
from nwt30_lib import *
OUT = []; RES = {}
def P(s=""): print(s, flush=True); OUT.append(s)
f4 = lambda v, q="{:6.2f}": " ".join(q.format(x) for x in v)
# K1: RAW11's stored sums and graded profile
z = np.load(os.path.join(REPO, "closure_2026_12_09", "RAW11_g11a_raw_kids", "raw", "raw11_stage_K1000.npz"), mmap_mode="r"); V = [str(x) for x in z["VARS"]].index("A|0.2|pt|none"); Lr, Rr = z["L"][V], z["Rn"][V]; dv = 0
for a, b, p, j in ((Lr, z["lbin"], z["patch"], "W"), (Rr, z["rbin"], z["rpatch"], "Wr1")):
    o, n, _ = load(j); ok = b >= 0; g = b[ok] * 200 + p[ok]
    for k, q in ((0, 0), (1, 1), (2, 2), (3, 5)):
        t = np.array([np.bincount(g, weights=a[k][ok][:, i], minlength=800) for i in range(15)]).T.reshape(4, 200, 15); m = o[:, :, 0, q]; dv = max(dv, np.abs(m - t).max() / np.abs(t).max())
del Lr, Rr
base = Est("W", "pt", "Wr1", True); K = np.load(os.path.join(H, "..", "NWT29_joint_lenses", "cache", "kids.npz")); e1 = float(np.abs(base.d - K["dR"]).max() / np.abs(K["dR"]).max()); e2 = float(np.abs(base.CJ / K["CR"] - 1)[np.diag_indices(60)].max())
P(f"K1 RAW11 returned: sums per bin, patch and ring {dv:.1e}; graded profile {e1:.1e}; jackknife variances {e2:.1e} -> {'PASS' if max(dv, e1, e2) < 1e-6 else 'FAIL'}"); RES["K1"] = [dv, e1, e2]
inj, w0 = Est("W_inj", "pt"), Est("W", "pt"); ed = np.logspace(np.log10(0.03), np.log10(3), 16); ring = 40 * np.tile(2 * np.diff(ed) / np.diff(ed ** 2), 4); q = (inj.d - w0.d)[IX] / ring[IX]; nn = ((inj.d - w0.d) - ring)[IX] / w0.sh[IX]
P(f"K2 injected 40 Msun/pc^2 at 1 Mpc, falling as 1/R: recovered over the ring average {q.min():.4f} to {q.max():.4f}, at most {np.abs(nn).max():.3f} sigma off -> {'PASS' if np.abs(nn).max() < 1 else 'FAIL'}")
Pc = np.linalg.inv(RP[ii]); cx = lambda e: float((e.x[IX] / e.sh[IX]) @ Pc @ (e.x[IX] / e.sh[IX]))
for nm, e in (("W10 alone", w0), ("W10 minus one random per lens (RAW11)", base), ("W10 minus many randoms", Est("W", "pt", "WrM"))): P(f"K3 cross shear {nm:40s} chi2 {cx(e):6.1f} / 48, p {CH.sf(cx(e), 48):.3f}"); RES["K3 " + nm] = cx(e)
xp = xP[IX] @ np.linalg.inv(CP[ii]) @ xP[IX]; P(f"   cross shear published                               chi2 {xp:6.1f} / 48, p {CH.sf(xp, 48):.3f}")
rt = Est("W_rot", "pt"); r2 = Est("W_rot", "pt", "Wr1_rot", True); P(f"K4 rotated ellipticities: jackknife over counted shape noise, median {np.median(rt.jk[IX] / rt.sh[IX]):.3f} (lenses alone), {np.median(r2.jk[IX] / r2.sh[IX]):.3f} (with one random per lens and boost)")
P("\nA. COUNTING"); eB = Est("B_om", "mix"); eW = Est("W_om", "mix")
P("  published error x wk2 / sqrt(w2k2): " + f"{(A_[:, :, 3] * WK2 / np.sqrt(W2K2)).min():.4f} to {(A_[:, :, 3] * WK2 / np.sqrt(W2K2)).max():.4f}, i.e. 1 / 0.2793: the printed error is the noise of the ellipticities and nothing else (plus sources used twice in a bin)")
for b in range(4):
    P(f"  lens bin {b + 1}: rings 0.09 0.16 0.30 0.56 1.04 1.92 2.60 Mpc"); q = [3, 5, 7, 9, 11, 13, 14]
    P(f"    lenses W10 {w0.n[b]:.0f}, published-list rebuild B {eB.n[b]:.0f}"); P("    pairs W10 (thousand)           " + f4(w0.N[b, q] / 1e3, "{:8.0f}")); P("    wk2 published / W10            " + f4(WK2[b, q] / w0.W[b, q], "{:8.3f}")); P("    wk2 published / B              " + f4(WK2[b, q] / eB.W[b, q], "{:8.3f}")); P("    mean weight w2k2/(var wk2) pub " + f4(W2K2[b, q] / WK2[b, q] / 0.078021, "{:8.3f}")); P("    the same, W10 / B              " + f4(w0.w2[b, q] / w0.W[b, q], "{:8.3f}") + "  /" + f4(eB.w2[b, q] / eB.W[b, q], "{:8.3f}"))
    s = slice(15 * b, 15 * b + 15); u = np.array(q) + 15 * b
    for n, v in (("sigma published", sP), ("sigma counted, B", eB.sh), ("sigma counted, W10", w0.sh), ("sigma counted, W10 + 1 random", base.sh), ("RAW11 jackknife", base.jk), ("jackknife W10, no randoms", w0.jk), ("jackknife B, no randoms", eB.jk)): P(f"    {n:31s}" + f4(v[u], "{:8.3f}"))
P("\n  ratios, median (least, greatest) over the 48 graded points"); md = lambda v: f"{np.median(v[IX]):.3f} ({v[IX].min():.2f}, {v[IX].max():.2f})"; RES["ratio"] = {}
many = Est("W", "pt", "WrM"); manyb = Est("W", "pt", "WrM", True); one = Est("W", "pt", "Wr1"); bm = Est("B_om", "mix", "BrM_om")
for n, v in (("ellipticity scatter, W10 pairs", w0.sig.ravel()), ("published / counted, W10", sP / w0.sh), ("published / counted, B", sP / eB.sh), ("published / RAW11 jackknife", sP / base.jk), ("RAW11 jackknife / counted, W10 without randoms", base.jk / w0.sh), ("RAW11 counted (lens + one random, boost) / counted without", base.sh / w0.sh), ("RAW11 jackknife / RAW11 counted", base.jk / base.sh), ("jackknife without randoms / counted, W10", w0.jk / w0.sh), ("jackknife one random no boost / counted without", one.jk / w0.sh), ("jackknife many randoms / counted lens part, W10", many.jk / w0.sh), ("jackknife many randoms, boost / counted lens part", manyb.jk / w0.sh), ("jackknife without randoms / counted, B", eB.jk / eB.sh), ("jackknife many randoms / published, B", bm.jk / sP), ("boost factor, one random", base.B.ravel()), ("boost factor, many randoms", manyb.B.ravel())): P(f"    {n:60s} {md(v)}"); RES["ratio"][n] = [float(np.median(v[IX])), float(v[IX].min()), float(v[IX].max())]
for g, (l, h) in {"0.08-0.13": (0.08, 0.13), "0.15-0.25": (0.15, 0.25), "0.28-0.45": (0.28, 0.45), "0.5-1.1": (0.5, 1.1), "1.3-2.7": (1.3, 2.7)}.items(): k = np.array([i for i in IX if l <= RR[i % 15] <= h]); P(f"    {g:10s} Mpc: RAW11 jk/pub {np.median(base.jk[k] / sP[k]):.2f}; jk no randoms / counted W10 {np.median(w0.jk[k] / w0.sh[k]):.2f}, B {np.median(eB.jk[k] / eB.sh[k]):.2f}; jk many randoms / counted W10 {np.median(many.jk[k] / w0.sh[k]):.2f}, B {np.median(bm.jk[k] / eB.sh[k]):.2f}")
sc = bm.jk / eB.sh; J = [abs(np.median((sP / np.sqrt(W2K2.ravel()) * WK2.ravel() * BIAS.ravel())[IX]) - 1) < 0.15, abs(np.median((sP / eB.sh)[IX]) - 1) <= 0.15, np.median((w0.jk / w0.sh)[IX]) <= 1.25, np.median(sc[IX]) <= 1.25, np.median((eB.jk / eB.sh)[IX]) > 1.25]; RES["tests"] = [bool(x) for x in J]
P(f"\n  published within 15% of its own wk2: {J[0]}; of our count for list B: {J[1]}; rebuilt jackknife without the randoms' noise within 25% of shape noise: W10 {J[2]}, B {J[3]}; jackknife without randoms above 1.25 (B): {J[4]}")
W2 = "PUBLISHED ERRORS TOO SMALL" if J[4] and not J[2] else "REBUILT ERRORS TOO LARGE" if J[0] and J[1] and J[2] else "BOTH FAIR" if J[2] else "NOT DECIDED"; RES["word2"] = W2; P(f"  SECOND WORD: {W2}")
json.dump(RES, open(os.path.join(H, "nwt30_a.json"), "w"), indent=1); open(os.path.join(H, "nwt30_a.out"), "w").write("\n".join(OUT) + "\n")
