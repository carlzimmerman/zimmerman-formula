#!/usr/bin/env python3
"""SLQ1, beside the word (DEPARTURES.md D2; written after AX was seen, before any shear number): the law's extra mass inside R_end stays (OVL1's reading ii), and AX for a law with no end.
    nice -n 10 python3 -W ignore -B slq1_after.py rows | shear     -> slq1_after_rows.json/.out, slq1_after_shear.json/.out       (shear: after slq1_count.py and slq1_shear.py known)
Shear count: the extra mass of a lump now also counts in the two-lump term. No end: the own-web solve with AX. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; STEP = sys.argv[1]; sys.argv = [sys.argv[0]]
from slq1_lib import *
import slq1_lib as S
OUT = []; ENDS = (500, 1000, 3000)
def P(s=""): print(s, flush=True); OUT.append(str(s))
RK = np.maximum(L.RG, 1e-9)[None] * 1e3; FULL = {f: extra(L.LMB[:, None], RK, f) for f in FEET}
def stay(f, Re): return np.where(RK <= Re, FULL[f], extra(L.LMB, float(Re), f)[:, None])
if STEP == "rows":
    from scipy.optimize import lsq_linear
    X0 = json.load(open(os.path.join(HERE, "slq1_ax.json"))); caps = {}; W = L.mw(); PUB = list(W["pub"]); BR = [json.load(open(os.path.join(REPO, "closure_2026_12_21", "SWP1_every_paper_since_gaia_dr4", f"swp1_brooks_cut{i}.json"))) for i in (1, 2, 3)]
    CAP = {"canonical": {1: .02, 2: .06, 3: .12, 4: .22, 5: .33}, "alt": {1: .64, 2: 1., 3: 1., 4: 1., 5: 1.}}                          # slq1_ax.out, rounded down where it matters: the word is read again below
    LMW = float(np.mean(L.lump_gal(W["Mb"]))); C = np.linalg.cholesky(L.PK).T; BAND = np.abs(np.log10(L.LL / LMW)) < 0.3; RES, AXS = {}, {}
    for f in FEET:
        for Re in ENDS + (None,):
            m0 = L.lens_vec(0 * RK * L.LMB[:, None] if Re is None else stay(f, Re) - FULL[f], f); best = None; row = []
            for p, cap in CAP[f].items():
                a = L.ev(L.puffed(lambda M, k: 1.0, float(p)), L.LL[:, None], RK, "lens") * CF * L.LUMPL; V = np.einsum("aik,ak->ai", L.RESP[f], np.diff(a, prepend=0.0, axis=1)); c = []
                for h in (np.ones(len(V)), np.where(BAND, cap, 1.0)): o = lsq_linear(C @ V[:, L.IX].T, C @ (L.DK - m0)[L.IX], (0, h), tol=1e-10); c.append(L.krr(m0 + o.x @ V))
                row.append(f"{p}: {c[0]:.1f} / {c[1]:.1f}")
                if best is None or c[1] < best["G11a"]: best = dict(G11a=c[1], p=p, cap=cap, lgM=np.log10(L.LL).tolist(), s=o.x.tolist())
            AXS[f"{f}|{Re}"] = best; P(f"[{f}] extra mass stays, law to {Re or 'no end'}: least G11a by puff, free / Milky Way held: " + "; ".join(row))
    json.dump(AXS, open(os.path.join(HERE, "slq1_after_ax.json"), "w")); S.ax = lambda f, Re: AXS[f"{f}|{Re}"]
    for f in FEET:
        for n in NAMES[f]:
            m = None
            for Re in ENDS + ((None,) if n == "AX" else ()):
                for pl in ("W",) if n == "AF" else ("N", "W"):
                    k = keep_of(n, f, pl, Re); v = L.lens_vec(L.ev(k, L.LL[:, None], RK, "lens") * CF * L.LUMPL + (0 if Re is None else stay(f, Re) - FULL[f]), f); g = A.g11a(v); R = L.S_["R"][:, None]; q = dict(G11a=float(g["chi2"]), worst=float(g["worst"]), second=float(L.raw(v)[0]), G10a=L.rms_disc(L.ev(k, L.S_["L"], R, "disc") * L.GC1, f))
                    if m is None or (n == "AX" and pl == "N"):
                        m = {}
                        for t, pub in (("with", PUB + BR), ("without", PUB)): W["pub"] = pub; m[t] = L.milkyway(k, f)["word"]
                        W["pub"] = PUB
                    q["MW"] = m; RES[f"{f}|{n}|{pl}|{Re}"] = q; P(f"[{f}] {n:3s} {pl} stays, reach {str(Re):>4s}: G11a {q['G11a']:.1f} (worst group {q['worst']:.1f}), second {q['second']:.1f}, G10a {q['G10a']:.4f}, MW {m['with']} (without Brooks {m['without']})")
    json.dump(RES, open(os.path.join(HERE, "slq1_after_rows.json"), "w"), indent=0, default=float); open(os.path.join(HERE, "slq1_after_rows.out"), "w").write("\n".join(OUT) + "\n")
else:
    Q = json.load(open(os.path.join(HERE, "slq1_after_rows.json"))); AXS = json.load(open(os.path.join(HERE, "slq1_after_ax.json"))); S.ax = lambda f, Re: AXS[f"{f}|{Re}"]; K = []
    for f in FEET:
        for w in ("with", "without"):
            c = [(k, v) for k, v in Q.items() if k.startswith(f + "|") and not k.endswith("None")]; good = [k for k, v in c if v["G11a"] <= 73.68 and v["G10a"] <= 0.066 and v["MW"][w] != "FAILS"]; pick = good or [k for k, v in sorted(c, key=lambda t: t[1]["G11a"])[:3]]; P(f"[{f}] extra mass stays, Milky Way {w} Brooks et al.: pairs that meet G11a, rotation and Milky Way: {good or 'none; lowest G11a: ' + ', '.join(pick)}"); K += [k for k in pick if k not in K]
    sys.argv = ["x"]; import slq1_count as T; T.sp.__globals__["ax"] = S.ax
    def lawS(f, m, z, Re, rule="add", hot=False):
        R, c = T.R200(m, z), T.conc(m, z); r = np.geomspace(1e-3, Re, 500); Mc = float(central(m)); x = r * 1e3 / (2.8 * (Mc / 1e10) ** 0.3); return T.shells(extra(Mc * (1 - (1 + x) * np.exp(-x)) + float(sats(m)) * mn(np.minimum(r, R) * c / R) / mn(c), r * 1e3, f), r, z)
    T.lawT = lawS; C = dict(k=T.KH.tolist(), z=list(T.ZN), T={}, web={})
    for k in K: f, n, pl, Re = k.split("|"); C["T"]["stay|" + k] = T.power(n, f, int(Re), pl)[0].tolist()
    old = T.sp; T.sp = lambda n, f, M, z, Re=None: old("AX", f, M, z, None) if n == "A1" else old(n, f, M, z, Re); w = T.web(); C["web"] = {f"{f}|AXnoend|web": w[f"{f}|A1|web"] for f in FEET}; OUT += ["own web, below 'A1' stands for AX with no end:"] + T.OUT
    sys.argv = ["x", "after"]; import slq1_shear as H; H.C.clear(); H.C.update(C); R = H.run(list(C["T"]) + list(C["web"]))
    for k, v in R.items(): P(H.line(k, v))
    json.dump(R, open(os.path.join(HERE, "slq1_after_shear.json"), "w"), indent=0); open(os.path.join(HERE, "slq1_after_shear.out"), "w").write("\n".join(OUT) + "\n")
