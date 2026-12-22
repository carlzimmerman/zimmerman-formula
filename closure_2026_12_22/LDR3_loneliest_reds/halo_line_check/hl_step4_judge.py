#!/usr/bin/env python3
"""LDR3 halo-line check, step 4: how often the lane's judge gives each word when ordinary halos follow another source's line, with the lane's own halo line and with a softer one. Skies are the lane's invented ones (law; UniverseMachine's halos moved by 'source less UniverseMachine' in level and slope), 4,000 each, canonical, B and C together. python3 -W ignore -B hl_step4_judge.py -> hl_step4_judge.out. The real result is not read here. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys, json, glob; HC = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HC)); import numpy as np; import ldr3_judge as J; from scipy.stats import chi2; CA = os.path.join(HC, "cache")
R = {}
for f in glob.glob(os.path.join(CA, "s3_*.json")): R[os.path.basename(f)[3:-5]] = json.load(open(f))
U = next(r for n, r in R.items() if n.startswith("UniverseMachine")); key = lambda s: next(r for n, r in R.items() if n.startswith(s) and "own_sp" not in n and "own_s" not in n)
LINES = {(n, no): J.simline(n, "canonical", no) for n in "BC" for no in ("0", "0.1")}; W0 = ("ONE CURVE OF THE LAW", "ORDINARY HALOS' LINE", "CANNOT TELL", "NEITHER")
def judge(v, C, db=0., da=0., SH=0., SA=J.SA):
    """the lane's judge for many skies at once, v = (a B, b B, a C, b C); the halo line moved by db and da, and one more error of slope SH for the halos alone"""
    K = np.zeros((4, 4)); ub, ua = np.tile([0., 1.], 2), np.tile([1., 0.], 2); f = lambda x, A: ((x @ A) * x).sum(1)
    for i, n in enumerate("BC"): K[2 * i:2 * i + 2, 2 * i:2 * i + 2] = C[n]
    Kl = np.linalg.inv(K + J.SB ** 2 * np.outer(ub, ub)); l = np.clip(v @ Kl @ ua / (ua @ Kl @ ua), J.LO, J.HI); a = f(v - l[:, None] * ua, Kl); best = []
    for no in ("0", "0.1"):
        m, Q = np.zeros(4), K + (J.SB ** 2 + SH ** 2) * np.outer(ub, ub) + SA ** 2 * np.outer(ua, ua)
        for i, n in enumerate("BC"): h, c = LINES[n, no]; m[2 * i:2 * i + 2] = h + np.array([da, db]); Q[2 * i:2 * i + 2, 2 * i:2 * i + 2] += c
        best.append(f(v - m, np.linalg.inv(Q)))
    h = np.minimum(*best); d = h - a; pl, ph = chi2.sf(a, 3), chi2.sf(h, 4); return np.where((pl < .01) & (ph < .01), W0[3], np.where((d >= 9) & (pl > .01), W0[0], np.where((d <= -9) & (ph > .01), W0[1], W0[2]))), d
if __name__ == "__main__":
    O = []; P = lambda s="": (print(s, flush=True), O.append(s)); P(__doc__.split("python3")[0]); C = {n: J.mockcov(n) for n in "BC"}; rng = np.random.default_rng(11); N = 4000
    SRC = [r for n, r in R.items() if "own_s" not in n and "kcorrect" not in n]; mv = lambda r, no: {n: np.array(r[f"{n}{no}"]) - np.array(U[f"{n}{no}"]) for n in "BC"}; zero = {n: np.zeros(2) for n in "BC"}
    T = [("the law, level 0.76, slope 0", "law", "0", [zero]), ("UniverseMachine's halos", "halo", "0", [zero]), ("the same, 0.1 dex more noise", "halo", "0.1", [zero])] + [(lab + x, "halo", no, [mv(key(k), no)]) for k, lab in (("Wojtak", "Wojtak & Mamon 2013 halos"), ("Bilicki", "Bilicki+ 2021 halos"), ("Mandelbaum__2016_lensing__red__MPA", "Mandelbaum+ 2016 halos"), ("Zhang", "Zhang+ 2022 halos (derived by us)")) for x, no in (("", "0"), (", 0.1 dex more noise", "0.1"))] + [("any of the 13 sources, by lot", "halo", "0", [mv(r, "0") for r in SRC]), ("the same, 0.1 dex more noise", "halo", "0.1", [mv(r, "0.1") for r in SRC])]
    V = [("the lane's halo line", {}), ("moved by -0.4 in slope, one more slope error of 0.40 for halos, level error 0.20", dict(db=-.4, SH=.4, SA=.2)), ("moved by -0.4 in slope only", dict(db=-.4)), ("the flattest published lines: moved by -0.7 in slope", dict(db=-.7))]
    t = np.array([np.concatenate([J.mocks(n, "halo")[rng.integers(len(J.mocks(n, "halo")))] - np.array([0, d]) for n in "BC"]) for d in rng.uniform(0, 1.8, 200)]); w = judge(t, C)[0]; P(f"check: the lane's judge and this one give the same word on {sum(J.judge(dict(B=x[:2], C=x[2:]), C, 'canonical')['word'] == y for x, y in zip(t, w))} of 200 skies")
    for lab, kw in V:
        P(); P(f"{lab}: share of skies called " + " / ".join(x.lower() for x in W0) + "; middle D")
        for t, tr, no, mvs in T:
            M = {n: J.mocks(n, tr, no) for n in "BC"}; u = np.c_[rng.normal(0, J.SA if tr == "halo" else .05, N), rng.normal(0, J.SB, N)]; k = rng.integers(len(mvs), size=N); v = np.concatenate([M[n][rng.integers(len(M[n]), size=N)] + u + np.array([m[n] for m in mvs])[k] for n in "BC"], 1); q, D = judge(v, C, **kw); w = {x: (q == x).sum() for x in W0}
            P(f"   truth {t:58s} " + " / ".join(f"{100 * w[x] / N:5.1f}" for x in W0) + f"   {np.median(D):+.1f}")
    open(os.path.join(HC, "hl_step4_judge.out"), "w").write("\n".join(O) + "\n")
