#!/usr/bin/env python3
"""DOR1 recomputation 3: does any spread-out cold lump stand beside the law on ordinary matter in ALL of NWT33's rows, once the lens masses (NWT32R), the lens list's own neighbours (NWT32) and the KiDS cluster shear (LSC1) are put right?
Shape tried (post hoc, by hand, after dor1_lensfloor.py): below 1000 km/s escape speed a share s of the counted lump, its radii stretched by p; above 1700 km/s NWT33's one-step share, not stretched; straight in ln v between.
Rows are NWT33's own functions. G11a on each repaired setting's matrix (dor1_lensfloor.py writes them to scratch). Beside them: Li et al.'s lenses with NWT29's matrix (15 points, line 30.58), the raw KiDS stack is left out (its grader fits free levels).
    nice -n 10 python3 -B dor1_rows.py -> dor1_rows.out / .json     Known answers: law alone 0.0541 / 0.0537, 127.0 / 95.1, Li et al. 74.0 / 58.7; NWT33's best curve 96.0 / 100.6. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); NWT = os.path.abspath(os.path.join(HERE, "..", "..", "closure_2026_12_21", "NWT_new_ways_to_a_theory")); W33 = os.path.join(NWT, "NWT33_wanted_share"); TMP = os.environ.get("DOR1_TMP", os.path.join(HERE, "cache")); sys.path.insert(0, W33)
import numpy as np, nwt33_emu as E, nwt33_lib as L
O = []; P = lambda s="": (print(s, flush=True), O.append(s)); SH = E.Shear(); J = json.load(open(os.path.join(W33, "nwt33_curve.json"))); SETS = [k for k in ("stored", "A", "B", "gas32", "nb32", "A_own", "B_own", "A_own-0.1", "A_own+0.1") if os.path.exists(os.path.join(TMP, f"resp_{k}_alt.npz"))]
GID = {k[2:]: L.Z[k] for k in L.Z.files if k.startswith("G_")}
RS = {(k, f): dict(np.load(os.path.join(TMP, f"resp_{k}_{f}.npz"))) for k in SETS for f in L.FEET}; Li = np.load(os.path.join(NWT, "NWT29_joint_lenses", "cache", "li.npz")); PLi = np.linalg.inv(Li["C1"][np.ix_(Li["ALL"], Li["ALL"])]) * (64 - len(Li["ALL"]) - 2) / 63; ok = True


def dM(lg, keep, f): M = 10 ** np.asarray(lg, float); return np.array([np.diff(L.base(m, L.RG * 1e3, f, True) * np.ones(len(L.RG)) + (0 if keep is None else L.ev(keep, ll, np.maximum(L.RG, 1e-9) * 1e3, "lens") * L.lump(ll, L.RG * 1e3, 0.3)), prepend=0.0) for m, ll in zip(M, L.lump_gal(M))])
def gate(m):
    """the gate's own second test: largest distance, in errors, of a radius group's level from 1 (five groups, line 2)"""
    z = []
    for ix in GID.values(): C = np.linalg.inv(L.COV[np.ix_(ix, ix)]); u = m[ix]; w = u @ C @ u; z.append((u @ C @ L.DK[ix] / w - 1) * math.sqrt(w))
    return float(z[int(np.argmax(np.abs(z)))])
def vec(k, f, add=None, law=True):
    """add(M_b, r in Mpc) = cold mass inside r, on a setting's own matrix"""
    R = RS[k, f]; M = 10 ** R["lga"]; m = R["m0"].copy()
    if not law: m -= np.einsum("aik,ak->i", R["R60"], np.array([np.diff(L.base(x, L.RG * 1e3, f, True) - x, prepend=0.0) for x in M]))
    return m if add is None else m + np.einsum("aik,ak->i", R["R60"], np.array([np.diff(add(x, L.RG), prepend=0.0) for x in M]))
def lumpy(keep): return lambda Mb, r: L.ev(keep, L.lump_gal(Mb), np.maximum(r, 1e-9) * 1e3, "lens") * L.lump(L.lump_gal(Mb), r * 1e3, 0.3)
def fair(wall=None):
    """5.41 M_b of cold in an ordinary halo of 6.41 M_b (DCS1's), no denser than wall x critical density inside any radius (NWT7's)"""
    def f_(Mb, r): c, R = L.pars(6.41 * Mb, 0.3); u = 5.41 * Mb * L.mn(np.minimum(r * 1e3, R) * c / R) / L.mn(c); return u if wall is None else np.minimum(u, wall * L.RC(0.0) * 4 / 3 * math.pi * (r * 1e3) ** 3)
    return f_
def g11(k, f, keep): return L.krr(vec(k, f, None if keep is None else lumpy(keep)))
def li(f, keep, c="A"):
    w1, w2 = Li["W1_" + c], Li["W2_" + c]; i1, i2 = np.where(w1 > 0)[0], np.where(w2 > 0)[0]; m = np.einsum("a,ak,ik->i", w1[i1], dM(Li["u1"][i1], keep, f), Li["TL"]) + 0.013 * np.einsum("a,aik,ak->i", w2[i2], Li["TH"][i2], dM(Li["u2"][i2] + math.log10(3), keep, f)); r = (Li["D1"] - m)[Li["ALL"]]; return float(r @ PLi @ r)
def curve(s, p, hi):
    def u(M, k): return np.clip(np.log(L.vesc(np.asarray(M, float), k) / 1000) / math.log(1.7), 0, 1)
    def keep(M, r, k):
        x_ = u(M, k); sh = s + (hi(M, k) - s) * x_; q = np.exp(math.log(p) * (1 - x_)); c, R = L.pars(M, L.ZT[k]); t = L.CUT.get(k, 1.0); x = np.maximum(r, 1e-12) / R; return sh * L.mn(np.minimum(x / q, t) * c) / L.mn(np.minimum(x, t) * c)
    return keep, (lambda M, k: s + (hi(M, k) - s) * u(M, k))
PUB4 = L.mw()["R"].published(); PUB7 = PUB4 + [json.load(open(os.path.join(HERE, "..", "..", "closure_2026_12_21", "SWP1_every_paper_since_gaia_dr4", f"swp1_brooks_cut{i}.json"))) for i in (1, 2, 3)]
def milky(keep, f):
    """word with the four published lists of 21 December, then with Brooks et al.'s 50 kpc mass as well (ALL17, D1); L.milkyway reads L.mw()['pub']"""
    o = []
    for pub in (PUB4, PUB7): L.mw()["pub"] = pub; o.append(L.milkyway(keep, f, True))
    return o
def disc(keep, f): return L.rms_disc(0.0 if keep is None else L.ev(keep, L.S_["L"], L.S_["R"][:, None], "disc") * L.GC1, f)


OUTJ = {}
for i, f in enumerate(L.FEET):
    a = (disc(None, f), L.krr(L.RESP[f + "0"][True]), li(f, None)); w = ((0.0541, 127.03, 74.0), (0.0537, 95.08, 58.7))[i]; c = abs(a[0] - w[0]) < 1e-4 and abs(a[1] - w[1]) < 0.1 and abs(a[2] - w[2]) < 0.3; ok &= c; P(f"[{f}] known answer, law alone: G10a {a[0]:.4f} ({w[0]}), G11a {a[1]:.2f} ({w[1]}), Li et al. {a[2]:.1f} ({w[2]}): {'PASS' if c else 'FAIL'}")
    G = lambda b, x0, n: (lambda M, k: b + (1 - b) / (1 + np.exp(np.clip(n * (x0 - np.log(L.vesc(np.asarray(M, float), k))), -80, 80)))); rec = J[f + "|law|v"]["b"]["0"]["rec"]; hi = G(rec[2], rec[3], rec[4]); kp = L.puffed(hi, 1.0); c = abs(L.krr(L.lens_vec(L.ev(kp, L.LL[:, None], np.maximum(L.RG, 1e-9)[None] * 1e3, "lens") * L.COLDF * L.LUMPL, f)) - (96.0, 100.6)[i]) < 0.15; ok &= c; P(f"[{f}] known answer, NWT33's best curve on stored masses: {'PASS' if c else 'FAIL'}; on the repaired settings " + ", ".join(f"{k} {g11(k, f, kp):.1f}" for k in SETS) + f"; Li et al. {li(f, kp):.1f}")
    one = L.puffed(lambda M, k: 1.0, 1.0); P(f"[{f}] other cold parts, G11a chi2 (worst radius group in errors, line 2) on {', '.join(SETS)}:"); SHOW = [("law alone", None, True), ("law + fair share, ordinary halo (stored 130.7 / 149.1)", fair(), True)] + [(f"law + fair share, no denser than {w} critical", fair(w), True) for w in (30, 60, 70, 100, 300)] + [("no law, whole counted lump (the like-for-like rival)", lumpy(one), False), ("no law, counted lump, radii x 1.5", lumpy(L.puffed(lambda M, k: 1.0, 1.5)), False)]
    for nm, ad, lw in SHOW: v = [vec(k, f, ad, lw) for k in SETS]; P(f"    {nm}: " + " | ".join(f"{L.krr(m):.1f} ({gate(m):+.1f})" for m in v))
    m0, m1 = milky(L.puffed(lambda M, k: 0.0, 1.0), f); P(f"[{f}] Milky Way, law alone: {m0['word']}, with Brooks {m1['word']} (against: {'; '.join(m1['against'])})")
    P(f"[{f}] galaxies hold a share s of the counted lump, radii stretched p: G10a (0.0660) | G11a (73.68) on {', '.join(SETS)} | Li et al. (30.58) | Milky Way"); best = []
    for p in (2.5, 3.0, 3.5, 4.0, 5.0):
        for s in (0.6, 0.8, 1.0):
            k_, _ = curve(s, p, hi); g = disc(k_, f); vv = [vec(k, f, lumpy(k_)) for k in SETS]; q = [L.krr(m) for m in vv]; gt = [gate(m) for m in vv]; l = li(f, k_); mw, mb = milky(k_, f); best.append((s, p, g, q, l, bool(mw["ok"]), gt, bool(mb["ok"]))); P(f"    s {s:.1f} p {p:<3g}: {g:.4f} | " + " ".join(f"{x:.1f} ({y:+.1f})" for x, y in zip(q, gt)) + f" | {l:5.1f} | {'not FAILS' if mw['ok'] else 'FAILS'}, with Brooks {'not FAILS' if mb['ok'] else 'FAILS'}")
    OUTJ[f] = dict(sets=SETS, rows=best)
    for k, j in ((k, SETS.index(k)) for k in SETS):
        z = [b for b in best if b[2] <= 0.066 and b[3][j] <= 73.68 and b[5]]; P(f"[{f}] {k}: {len(z)} of {len(best)} settings meet G10a, G11a's chi2 and the Milky Way together, {sum(abs(b[6][j]) <= 2 for b in z)} of them also the gate's five radius groups, {sum(b[7] for b in z)} still with Brooks et al. at 50 kpc" + (f"; least G11a {min(z, key=lambda b: b[3][j])[3][j]:.1f} at s {min(z, key=lambda b: b[3][j])[0]}, p {min(z, key=lambda b: b[3][j])[1]:g}; least Li et al. among them {min(b[4] for b in z):.1f}" if z else ""))
    z = [b for b in best if b[2] <= 0.066 and b[5]]; j = SETS.index("A_own") if "A_own" in SETS else 0; s, p = min(z, key=lambda b: b[3][j])[:2]; k_, sh = curve(s, p, hi); F = E.Fast(f, True, SH); x = float(np.log10(F.xo / (F.xb + sh(F.XM, "cluster") * F.xl[1.0])).mean()); gm, ge, go = F.groups(sh(F.GMs, "group"), 1.0, True); zz = SH.Z(f, lambda M: sh(M, "cluster_shear"), 1.0, True, 2, 1.056); zm = SH.Z(f, lambda M: sh(M, "cluster_shear"), 1.0, True, 1, 1.056)
    P(f"[{f}] the whole curve with s {s}, p {p:g} below 1000 km/s and NWT33's step above: X-COP {x:+.3f} (0.05) | groups {gm:+.3f} +- {ge:.3f} {'FOLLOW' if go else 'fails'} | G13a calibrated {zz[0]:+.2f}, {zz[1]:+.2f} (2); its middle third, no row, {zm[0]:+.2f}, {zm[1]:+.2f}")
P("Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED."); open(os.path.join(HERE, "dor1_rows.out"), "w").write("\n".join(O) + "\n"); json.dump(OUTJ, open(os.path.join(HERE, "dor1_rows.json"), "w"), indent=1); sys.exit(0 if ok else 1)
