#!/usr/bin/env python3
"""NWT12R step 2b: LIP1's word against the mass shift, and how robust SEVERAL NEEDED is. NWT12's own functions and cache,
read only; nothing is written in its folder.
nice -n 10 python3 -I -B check_sets.py -> check_sets.out"""
import contextlib, io, itertools, json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.join(HERE, "..", "NWT12_lens_samples"); GF = os.path.join(LANE, "nwt12_grade.py"); s = open(GF).read()
N = {"__file__": GF, "__name__": "g"}; sys.argv = [GF]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s[:s.index("# ---------------- controls\n")], GF, "exec"), N)
import numpy as np
from scipy.stats import chi2 as CHI2
OUT = []
def P(x=""): OUT.append(str(x)); print(x, flush=True)
compare, amps, c2, GS, GN = N["compare"], N["amps"], N["c2"], N["GS"], N["GN"]; ALLS = N["ALLS"]; FOOTS = N["FOOTS"]; DM0 = N["DM"]
def word(d, C, m):                                          # LIP1's frozen rule
    h = lambda n: (64 - n - 2) / 63
    a, c = amps(d, m, C, GS); e = np.sqrt(np.diag(c)); pa = CHI2.sf(c2(d, m, C, ALLS, h(len(ALLS))), len(ALLS)); INN = np.concatenate([GS["G100"], GS["G200"]]); OU = np.concatenate([GS[g] for g in GN[2:]])
    Ci = np.linalg.inv(C[np.ix_(INN, INN)]); k = (m[INN] @ Ci @ d[INN]) / (m[INN] @ Ci @ m[INN]); b, cb = amps(d / k, m, C / k ** 2, GS); eb = np.sqrt(np.diag(cb)); ps = CHI2.sf(c2(d / k, m, C / k ** 2, OU, h(len(OU))), len(OU))
    ga, gb = np.abs(a - 1) <= 2 * e, np.abs(b - 1) <= 2 * eb; both = [GN[i] for i in (2, 3, 4) if not ga[i] and not gb[i]]
    w = "PASSES" if ga.all() and pa >= .01 and gb[2:].all() and ps >= .01 else "FAILS" if both or (pa < .01 and ps < .01) else "SPLIT"
    return f"A(0.5-1.1) {a[3]:.3f}+-{e[3]:.3f} A(1.3-2.7) {a[4]:.2f} p {pa:.1e}/{ps:.2g} {w}{' ' + ','.join(both) if both else ''}"
P("(1) LIP1's word against the total shift on DESI masses (early +0.15 kept), 1-Mpc sample; then the 2-Mpc sample")
for f in FOOTS:
    for sh in (.095, .028, .01, -.01, -.03, -.05, -.063):
        N["_m"].clear(); N["DM"] = sh - .095
        P(f"  [{f}] {sh:+.3f}: {word(N['DS1'], N['CS1'], N['modelS'](f, frozenset({'MASS'})))}   || 2-Mpc: {word(N['DS2'], N['CS2'], N['modelS'](f, frozenset({'MASS', 'CUT'})))}")
    # early type by EMR1's own definition: 10 % more lenses early (drawn at random among the star-forming)
    q = N["POP"]["r1_q"].copy(); rng = np.random.default_rng(1); qq = q | ((~q) & (rng.random(len(q)) < .106 / (1 - q.mean()))); N["POP"]["r1_q"] = qq; N["_m"].clear(); N["DM"] = -.105
    P(f"  [{f}] -0.010, early fraction raised by 0.106 (u - r > 2 instead of QUIESCENT): {word(N['DS1'], N['CS1'], N['modelS'](f, frozenset({'MASS'})))}"); N["POP"]["r1_q"] = q
N["_m"].clear(); N["DM"] = DM0
CA = N["CAUSES"]; ALLOWED = [c for k in range(1, 14) for c in itertools.combinations(CA, k) if not ("LEAK" in c and "SAT" in c)]
line = lambda q: "D(0.5-1.1) %+.3f (%+.1f) D(1.3-2.7) %+.3f (%+.1f) p %.3f" % (q["D"][3], q["D"][3] / q["sD"][3], q["D"][4], q["D"][4] / q["sD"][4], q["p"])
def smallest(f, always=(), ban=(), top=6):
    us = [c for c in CA if c not in always and c not in ban]; n = 0
    for k in range(0, len(us) + 1):
        good = []
        for cc in itertools.combinations(us, k):
            on = tuple(always) + cc
            if "LEAK" in on and "SAT" in on: continue
            n += 1; q = compare(f, on)
            if q["carries"]: good.append((cc, q))
        if good: return k, n, sorted(good, key=lambda x: -x[1]["p"])
    return None, n, []
P("\n(2) Smallest carrying sets when the mass error is repaired first (it is an error in LIP1, not an optional cause)")
for f in FOOTS:
    for tag, dm in (("NWT12's 0.067", DM0), ("GAMA direct, 0.105", -.105)):
        N["_m"].clear(); N["DM"] = dm
        for t2, ban in (("all switches", ()), ("no LEAK", ("LEAK",)), ("no LEAK, no COV", ("LEAK", "COV")), ("measured central ones only, no LEAK", ("LEAK", "COV", "SHEAR", "ZERR", "HOT", "SAT", "RADII", "NB"))):
            k, n, good = smallest(f, ("MASS",), ban); P(f"  [{f}] MASS {tag}, {t2}: " + (f"smallest = {k} more ({len(good)} sets): " + "; ".join("+".join(c) + " " + line(q) for c, q in good[:3]) if good else f"NONE of {n}"))
    k_ = N["CLEAK"]; N["CLEAK"] = k_ * 0
    for tag, dm in (("NWT12's 0.067", DM0), ("GAMA direct, 0.105", -.105)):
        N["_m"].clear(); N["DM"] = dm; k, n, good = smallest(f, ("MASS",)); P(f"  [{f}] MASS {tag}, LEAK's shift without its error: " + (f"smallest = {k} more ({len(good)} sets): " + "; ".join("+".join(c) + " " + line(q) for c, q in good[:3]) if good else f"NONE of {n}"))
    N["CLEAK"] = k_
N["_m"].clear(); N["DM"] = DM0
P("\n(3) How easily does the rule say SEVERAL? The real gap replaced by a random one of the same size (same T, random direction in the five groups), and each set's measured step applied to it")
f = "canonical"; b0 = compare(f, ()); rows = [compare(f, c) for c in ALLOWED]; D = np.array([r["D"] for r in rows]); sD = np.array([r["sD"] for r in rows]); step = D - np.array(b0["D"])
def cov(on):
    on = frozenset(on); dK, CK = N["dataK"](f, on); mK = N["modelK"](f, on); mS = N["modelS"](f, on); dS, CS = (N["DS2"], N["CS2"]) if "CUT" in on else (N["DS1"], N["CS1"])
    if "MIX" in on: J = np.kron(N["mixf"](on), np.eye(15)); aK, cK = amps(J @ dK, J @ mK, J @ CK @ J.T, N["GK1"])
    else: aK, cK = amps(dK, mK, CK, N["GK"])
    aS, cS = amps(dS, mS, CS, GS); a, b = np.diag(1 / (aK * N["LN10"])), np.diag(1 / (aS * N["LN10"])); return a @ cK @ a + b @ cS @ b
CI = np.array([np.linalg.inv(cov(c)) for c in ALLOWED]); size = np.array([len(c) for c in ALLOWED]); Lc = np.linalg.cholesky(cov(())); rng = np.random.default_rng(12); L15 = CHI2.isf(.01, 5)
def run(cond, scale, n=400):
    hit = two = 0; k = 0; mn = []
    while k < n:
        u = rng.normal(size=5); d0 = Lc @ (u / np.linalg.norm(u)) * math.sqrt(b0["T"] * scale)
        if not cond(d0): continue
        k += 1; x = d0 + step; T = np.einsum("ni,nij,nj->n", x, CI, x); ok = (np.abs(x[:, 3]) <= 2 * sD[:, 3]) & (np.abs(x[:, 4]) <= 2 * sD[:, 4]) & (T <= L15); hit += ok.any(); mn.append(size[ok].min() if ok.any() else 99); two += mn[-1] <= 2
    return hit / n, two / n
x = step + np.array(b0["D"]); T = np.einsum("ni,nij,nj->n", x, CI, x); P(f"  check: the real gap gives {int(((np.abs(x[:, 3]) <= 2 * sD[:, 3]) & (np.abs(x[:, 4]) <= 2 * sD[:, 4]) & (T <= L15)).sum())} carrying sets of {len(ALLOWED)}")
for t, c in (("any direction", lambda d: True), ("outer two groups both positive, as seen", lambda d: d[3] > 0 and d[4] > 0), ("outer positive, inner three within 2 sigma", lambda d: d[3] > 0 and d[4] > 0 and np.all(np.abs(d[:3]) < 2 * b0["sD"][:3]))):
    for sc in (1.0, 2.0): h, w2 = run(c, sc, 200); P(f"  {t}, T x {sc:.0f}: some set carries in {h:.2f} of 200; a set of two or fewer in {w2:.2f}")
open(os.path.join(HERE, "check_sets.out"), "w").write("\n".join(OUT) + "\n")
