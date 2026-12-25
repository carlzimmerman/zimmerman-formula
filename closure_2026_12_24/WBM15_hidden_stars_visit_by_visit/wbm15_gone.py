#!/usr/bin/env python3
"""WBM15, added after the count (no vote, see DEPARTURES): how many bending pairs had Gaia's own lists taken out before we looked, and what follows for A and H?
python3 -B wbm15_gone.py -> wbm15_gone.out
1. The 560 near pairs taken out only because a star is on Gaia's lists of bent paths (accelerations) or orbits: which list, and how many are fast.
2. A cut that follows the real ladder: in every step of D, keep the share of made-up bending pairs that is really there. Then: how many pairs would the lists have taken out, how many fast pairs are left, how many of them bend."""
import csv
from wbm15_count import *
REL = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"); rd = lambda f: [r for r in csv.DictReader(open(os.path.join(REL, f)))]
cat, rung = rd("wide_binaries_dr4.csv"), rd("nss_off_rung_dr4.csv"); key = lambda r: (r["source_id1"], r["source_id2"]); have_ = {key(r) for r in cat}; gone = [r for r in rung if key(r) not in have_]
N12 = dict(np.load(os.path.join(ROOT, "real_research/data/widebinaries/dr4ea1/nss_p1p2.npz"))); ids = np.array([[int(r["source_id1"]), int(r["source_id2"])] for r in gone], np.int64); acc, orb = np.isin(ids, N12["p1"]).any(1), np.isin(ids, N12["p2"]).any(1)
sp = lambda R: np.array([float(r["v_perp_kms"]) / (29.7847 * np.sqrt((float(r["M1_msun"]) + float(r["M2_msun"])) / (float(r["sep_kAU"]) * 1e3))) for r in R]); v0, v1 = sp(cat), sp(gone)
print("catalogue %d pairs, %.3f fast (above 1.2). Taken out by Gaia's lists alone: %d pairs, %.3f fast" % (len(v0), (v0 > 1.2).mean(), len(v1), (v1 > 1.2).mean()))
for lab, m in (("accelerations only", acc & ~orb), ("orbits only", orb & ~acc), ("both", acc & orb), ("neither (other lists)", ~acc & ~orb)): print("   %-22s %4d pairs, %.3f fast, median speed %.2f" % (lab, m.sum(), (v1[m] > 1.2).mean() if m.any() else 0, np.median(v1[m]) if m.any() else 0))
sc = len(VREAL) / len(cat); K = W.level(F, F["bin"], F["used"]); D = K["D1"][A2].max(1); C = W.chance(F, F["bin"], F["used"], tuple(ED[:-1])); c = np.array([sum(C[B2[:, j], i].sum() for j in (0, 1)) for i in range(6)]); ch = c - np.r_[c[1:], 0]; real = np.maximum(ladder(D) - ch, 0); nf = (VREAL > 1.2).sum(); bf = ((VREAL > 1.2) & (D > LINE)).sum(); E = np.r_[-1, ED]
print("scaled to our %d pairs: lists took out %.0f (accelerations, with or without orbit: %.0f). Real bends by step, chance off: %s" % (len(VREAL), len(gone) * sc, acc.sum() * sc, real.round(1)))
cf = (C[B2].sum(1)[:, 0] * (VREAL > 1.2)).sum()                      # chance among the fast
def steps(k):
    v, d, _ = skies(k); a = []
    for i in range(len(v)): M = d[i].max(1); q = np.digitize(M, E) - 1; a.append([np.bincount(q, minlength=7)[:7], np.bincount(q[v[i] > 1.2], minlength=7)[:7]])
    return np.mean(a, 0)
n0 = steps("none")
print("made-up mix, amount: kept share by step of D | taken out | fast pairs left (real %d) | of these bend (real %d, by chance %.1f) | carried share of the fast excess" % (nf, bf, cf))
for k in KINDS:
    m = steps(k) - n0
    for a in (.33, .5, .75, 1., 1.25):
        s = np.r_[1., np.minimum(1, real / np.maximum(a * m[0, 1:], 1e-9))]; left = n0[1].sum() + a * (m[1] * s).sum(); out = a * (m[0, 1:] * (1 - s[1:])).sum(); bend = a * (m[1, 1:] * s[1:]).sum() + cf; print("   %-4s %.2f: %s | %4.0f | %4.0f | %4.1f | %.2f" % (k, a, " ".join("%.2f" % x for x in s[1:]), out, left, bend, (left - n0[1].sum()) / (nf - n0[1].sum())))
