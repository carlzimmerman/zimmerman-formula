#!/usr/bin/env python3
"""WBM16 step 0b: what the comparison stars can decide. Uses the stored made-up skies of WBM15's second program, WBM15's counts (already read) and wbm16_who.py. No visit file is opened.
python3 -B wbm16_plan.py -> wbm16_plan.out"""
import glob, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); O2 = os.path.join(ROOT, "_external_data/wbm15_second"); LINE = 13.8
W = dict(np.load(os.path.join(ROOT, "_external_data/wbm16/who.npz"))); ED = np.array([13.8, 20, 30, 50, 100, 200, 1e9]); H = lambda D, w=None: np.histogram(D, ED, weights=w)[0]
real_pairs = np.array([72, 19, 7, 8, 4, 1]); ch_m, ch_t = np.array([29.6, 2.3, .1, 0, 0, 0]), np.array([46., 5.2, .8, .1, 0, 0]); NP, NS, NF = 7105, 14210, 20000; up = NF / NS
print("ladder of D                                   ", " ".join("%7g" % x for x in ED[:-1]))
print("our pair stars left in the catalogue, per 20,000", (real_pairs * up).round(0)); print("   of these by chance, matched noise / sign turns", (ch_m * up).round(0), (ch_t * up).round(0))
SK = {}
for k in ("none", "C", "slow30", "LO", "HI"):
    f = [np.load(x) for x in sorted(glob.glob(os.path.join(O2, "sky_%s_[0-9]*.npz" % k)))]; SK[k] = {n: np.concatenate([x[n] for x in f]) for n in ("s", "has", "D", "P")}
n0 = np.mean([(s[0] > 1.2).sum() for s in SK["none"]["s"]]); c0 = np.mean([H(d.ravel()) for d in SK["none"]["D"]], 0)
print("made-up stars that hide one, chance off, per 20,000, before Gaia's lists take any:")
M = {}
for k in ("C", "slow30", "LO", "HI"): M[k] = (np.mean([H(d.ravel()) for d in SK[k]["D"]], 0) - c0) * up; print("   %-8s" % k, M[k].round(0), " above 30: %.0f" % M[k][2:].sum())
acc = (W["fk"] == 1).sum(); left = (real_pairs - ch_m)[2:].sum() * up; print("expected in the field above 30: about %.0f not on a list + up to %d accelerations = %.0f; error by counting %.0f" % (left, acc, left + acc, np.sqrt(left + acc)))
print("each mix as amount a = (field above 30) / (made up above 30):", "  ".join("%s %.2f +- %.2f" % (k, (left + acc) / M[k][2:].sum(), np.sqrt(left + acc) / M[k][2:].sum()) for k in M))
print("\nH without a fitted cut: put back the pairs the lists took out. Share of fast pairs that bend and fast pairs made per bending one, before the lists:")
R = {}
for k in ("C", "slow30", "LO", "HI"):
    s, d = SK[k]["s"][:, 0], SK[k]["D"].max(2); f = s > 1.2; b = d > LINE; ps = (b & (s < .8)).sum() / (s < .8).sum(); nf, nb = f.sum(1).mean(), (f & b).sum(1).mean(); R[k] = (nf - n0) / (nb - ps * nf); print("   %-8s fast %.0f, bending %.0f, made per bending fast pair %.2f; share of slow pairs that bend %.3f; of pairs above 30, fast %.2f" % (k, nf, nb, R[k], ps, (f & (d > 30)).sum() / (d > 30).sum()))
sc = NP / 7416; NG = len(W["gk"]); a = (W["gk"] == 1).any(1); o = ((W["gk"] == 3) | (W["gk"] == 2)).any(1) & ~a; fa, fo, fx = ((W["gv"] > 1.2) & a).sum() * sc, ((W["gv"] > 1.2) & o).sum() * sc, ((W["gv"] > 1.2) & ~a & ~o).sum() * sc
print("fast pairs taken out: with an acceleration %.1f, with a short orbit %.1f, other %.1f; kept: 266, of which 30 bend; Newton alone %.1f" % (fa, fo, fx, n0))
kept = 30 - .014 * 266
for lab, sa, so in (("every acceleration bends, 0.2 of the orbits", 1., .2), ("0.9 and 0.0", .9, 0.), ("1.0 and 0.6", 1., .6)):
    nb = kept + sa * fa + so * fo; nf = 266 + fa + fo + fx; ps = (.0125 * 5514 + sc * ((sa * a + so * o) * (W["gv"] < .8)).sum()) / (5514 + sc * (W["gv"] < .8).sum()); nb = nb + .014 * 266 - ps * nf; ex = nf - n0 * (NP + NG * sc) / NP; e = np.sqrt(32 + sa * fa + so * fo) / nb; h = {k: nb * R[k] / ex for k in R}; print("   %-46s bending fast %.0f more than slow ones do, of %.0f; H by mix %s; U (3 to 200 years, times 2.8) %.2f; counting error %.2f" % (lab, nb, nf, {k: round(v, 2) for k, v in h.items()}, 2.8 * nb / ex, e * h["C"]))
print("\nchance: one half of a star's visits over the line, not on a list, slow or middling pairs of WBM15: 83 cases in 27,360 halves, 0.27 to 0.35 of the bend found again"); n = 83 / 27360 * 2 * (W["fk"] == 0).sum(); r = .30; print("   field: about %.0f cases, chance part %.0f +- %.0f, as a share of halves %.5f +- %.5f; the two recipes for a whole star: %.4f and %.4f (or 0.0033 / 0.0037 as printed there)" % (n, n * (1 - r), np.sqrt(n), (1 - r) * n / 2 / (W["fk"] == 0).sum(), np.sqrt(n) / 2 / (W["fk"] == 0).sum(), ch_m.sum() / NS, ch_t.sum() / NS))
print("\nWhich hidden stars make pairs fast without a bend? Skies of the record's mix, HI and LO together, pairs that hide exactly one star, by the length of its orbit")
print("   years            pairs per sky of C   share fast   share that bends   fast ones per bending fast one (Newton's share off)")
s = np.concatenate([SK[k]["s"][:, 0] for k in ("C", "HI", "LO")]); d = np.concatenate([SK[k]["D"].max(2) for k in ("C", "HI", "LO")]); h = np.concatenate([SK[k]["has"] for k in ("C", "HI", "LO")]); P = np.concatenate([SK[k]["P"].max(2) for k in ("C", "HI", "LO")]); one = h.sum(2) == 1; base = np.mean(SK["none"]["s"][:, 0] > 1.2); nC = len(SK["C"]["s"]); PC, oC = P[:nC], one[:nC]; tab = {}
for lo, hi in ((0, 3), (3, 10), (10, 30), (30, 100), (100, 300), (300, 1000), (1000, 1e9)):
    m = one & (P > lo) & (P <= hi); f, b = (s > 1.2) & m, (d > LINE) & m; r = (f.sum() - base * m.sum()) / max((f & b).sum(), 1); tab[lo] = r; print("   %5g to %-7g %8.0f %18.3f %14.3f %20.1f" % (lo, hi, ((PC > lo) & (PC <= hi) & oC).sum() / nC, f.sum() / m.sum(), b.sum() / m.sum(), r))
print("\nfiner, and all of 3 to 300 years together:", end=" ")
for lo, hi in ((3, 200), (3, 300), (100, 150), (150, 200), (200, 300)): m = one & (P > lo) & (P <= hi); f = (s > 1.2) & m; fb = (f & (d > LINE)).sum(); r = (f.sum() - base * m.sum()) / fb; print("%g to %g: %.1f +- %.1f" % (lo, hi, r, r / np.sqrt(fb)), end="; ")
print("\nmiddle RUWE of made-up bending stars before Gaia's lists, D 30 to 100:", end=" ")
for k in ("C", "slow30", "LO", "HI"):
    q = [np.load(x) for x in sorted(glob.glob(os.path.join(O2, "sky_%s_[0-9]*.npz" % k)))]; dd, rr = np.concatenate([x["D"].ravel() for x in q]), np.concatenate([x["ruwe"].ravel() for x in q]); print(k, "%.3f" % np.median(rr[(dd > 30) & (dd <= 100)]), end="  ")
print()
k0 = 113 / 14210 * 1e3; put = sum(((W["gk"] == i).sum() * x) for i, x in ((1, 1.), (3, .2), (2, .2), (4, .05), (5, .008), (0, .008))) * sc; q0 = (113 + put) / (14210 + 2 * NG * sc) * 1e3; print("3a at the line 13.8: pair stars %.1f per thousand, of which kept ones %.1f; field on a list about %.1f (known), on none unknown: ALIKE needs it between about %.0f and %.0f" % (q0, 113 / (14210 + 2 * NG * sc) * 1e3, (95 + .2 * 189 + .05 * 74) / 20, q0 / 1.24 - (95 + .2 * 189 + .05 * 74) / 20, q0 / .76 - (95 + .2 * 189 + .05 * 74) / 20))
