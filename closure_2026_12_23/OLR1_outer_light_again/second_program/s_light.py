"""OLR1 second program, step 3: the light and the cross shear round the places themselves, per bin and ring, with errors from leaving out patches; printed before any repaired score.
python3 -W ignore -B s_light.py LANE ... ; for each: the lane's old random points, places with the rule, plain places, and the differences. Units Msun/pc^2, with the lane's own calibration. No light of a lens is read.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from s_common import *
from scipy.stats import chi2
import glob
OUT = []; NV = 11; NR = 12; GR = (("60-250", range(9)), ("250-400", (9,)), ("400-630", (10,)), ("630-1000", (11,)))
def P(s=""): print(s, flush=True); OUT.append(s)
def cal(z, k): L = np.load(os.path.join(EXT, "lvm1", "light.npz")); return np.interp(z, L["GR"], L[k])
def load(LANE, kind):
    """[tangential, cross, weight] per lens and ring, halves added; patch; bin"""
    D = os.path.join(WORK, f"sums_{LANE}_{kind}"); ED_ = os.path.join(WORK, "old")
    if LANE == "clf5b":
        Z = np.load(os.path.join(EXT, "clf5_blind", "lens.npz")); fs = sorted(glob.glob(os.path.join(ED_ + "/clf5_blind" if kind == "old" else D, "sum_r2_*.npy"))); assert len(fs) == 10; R = sum(np.load(f)[:, :3] for f in fs); R[:, :2] *= cal(Z["z"], "cal")[:, None, None]; return R, np.load(os.path.join(EXT, "clf5_blind", "patch.npz"))["pat"], np.digitize(Z["lm"], BE) - 1
    if LANE == "clf5":
        Z = np.load(os.path.join(EXT, "clf5", "lenses.npz")); q = np.load(os.path.join(ED_, "clf5_sums.npz"))
        if kind == "old": R = q["R0.2"].sum(0)[:, :3].copy()
        else: fs = sorted(glob.glob(D + "/R0.2_*.npy")); assert len(fs) == 10; R = sum(np.load(f).sum(0)[:, :3] for f in fs)
        for b in range(4): k = Z["b"] == b; R[k, :2] *= cal(np.median(Z["z"][k]), "cal")
        return R, q["pt"], Z["b"]
    sys.path.insert(0, os.path.join(WORK, "t", "tree", "closure_2026_12_22", "KWH2B_blind_light_on_a_second_sky")); import kwh2b_lib as K
    Z = np.load(os.path.join(EXT, "kwh2b", "lens.npz")); I = K.bend(Z["z"])
    if kind == "old": q = np.load(os.path.join(ED_, "kwh2b_sums.npz"))["R"].sum(0)[:, :, :3]
    else: fs = sorted(glob.glob(D + "/R_*.npy")); assert len(fs) == 10; q = sum(np.load(f).sum(0)[:, :, :3] for f in fs)
    R = np.zeros((len(Z["z"]), 3, NR))
    for b in range(4): s = (I[b] * (K.ZM[b] > Z["z"] + .2))[:, None]; R[:, 0] += q[b, :, 0] * s; R[:, 1] += q[b, :, 1] * s; R[:, 2] += q[b, :, 2] * s ** 2
    return R, Z["pt"], Z["b"]
def jack(A, pt, cols):
    """A: list of [T, X, W] sets; returns per set the mean of column `cols` over W per ring, and left-out-one values"""
    ids, p = np.unique(pt, return_inverse=True); n = len(ids); o = []
    for R in A: s = np.array([[np.bincount(p, R[:, c, r], n) for r in range(R.shape[2])] for c in (cols, 2)]); t = s.sum(2); o.append((t[0] / t[1], ((t[0][:, None] - s[0]) / (t[1][:, None] - s[1])).T))
    return o, n
def cov(j): n = len(j); j = j - j.mean(0); return (n - 1) / n * j.T @ j
def group(R): return np.stack([R[:, :, list(g)].sum(2) for _, g in GR], 2)
f1 = lambda v, d=2: " ".join(f"{x:+.{d}f}" for x in v)
R2 = "rule2" in sys.argv; KD = ("rule2", "rule") if R2 else ("rule", "plain", "old"); LANES = [a for a in sys.argv[1:] if a != "rule2"]      # with the word rule2: the second draw of places with the rule, against the first
for LANE in LANES:
    S = {k: load(LANE, k) for k in KD}; pt, b = S[KD[0]][1:]; P(f"==== {LANE}: {len(pt):,} lenses, 40 points each; rings from 60 to 1000 kpc, 12; the last has no vote")
    for kind in KD:
        R = S[kind][0]; P(f"-- {dict(rule='places with the rule', rule2='places with the rule, second draw', plain='plain places', old='the old random points')[kind]}"); tot = 0; worst = 0
        for m in range(4):
            k = b == m
            for c, nm in ((0, "light"), (1, "cross")):
                (a,), n = jack([R[k]], pt[k], c); C = cov(a[1]); e = np.sqrt(np.diag(C)); h = (n - NV - 2) / (n - 1); x = float(a[0][:NV] @ np.linalg.inv(C[:NV, :NV]) @ a[0][:NV] * h); P(f"   bin {m} {nm}: {f1(a[0])}\n        errors  {' '.join(f'{v:5.2f}' for v in e)}   chi-square {x:.1f} for 11, p {chi2.sf(x, 11):.3f}")
                if c: tot += x; worst = max(worst, np.abs(a[0] / e).max())
        P(f"   cross shear, all bins: chi-square {tot:.1f} for 44, p {chi2.sf(tot, 44):.3f}; largest single ring {worst:.1f} errors of 48 rings")
        for c, nm in ((0, "light"), (1, "cross")): (a,), n = jack([group(R)], pt, c); e = np.sqrt(np.diag(cov(a[1]))); P(f"   all bins, by ring group, {nm}: " + ", ".join(f"{g} kpc {v:+.3f} +- {s:.3f} ({v / s:+.1f})" for (g, _), v, s in zip(GR, a[0], e)))
    for x, y in ((("rule2", "rule"),) if R2 else (("rule", "plain"), ("rule", "old"), ("plain", "old"))):
        P(f"-- light, {x} less {y}"); w = 0
        for m in range(4): k = b == m; (a, d), n = jack([S[x][0][k], S[y][0][k]], pt[k], 0); e = np.sqrt(np.diag(cov(a[1] - d[1]))); w = max(w, np.abs((a[0] - d[0]) / e).max()); P(f"   bin {m}: {f1(a[0] - d[0])}\n        errors  {' '.join(f'{v:5.2f}' for v in e)}")
        (a, d), n = jack([group(S[x][0]), group(S[y][0])], pt, 0); e = np.sqrt(np.diag(cov(a[1] - d[1]))); P(f"   all bins: " + ", ".join(f"{g} kpc {v:+.3f} +- {s:.3f} ({v / s:+.1f})" for (g, _), v, s in zip(GR, a[0] - d[0], e)) + f"; largest single ring {w:.1f} errors")
    P()
open(os.path.join(HERE, "s_light_" + "_".join(LANES + ["rule2"] * R2) + ".out"), "w").write("\n".join(OUT) + "\n")
