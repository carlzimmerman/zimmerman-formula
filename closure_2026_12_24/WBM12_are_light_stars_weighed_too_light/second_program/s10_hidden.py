"""step 10 (no vote): what a hidden star does to excess, and what a planted share of hidden stars does to b_pairs when redness is NOT mass"""
from s1_lib import *
import partA as A
np.seterr(all="ignore"); P = load_pairs(); C = Colours(P); D, _, _ = load_systems()
print("a star with an unseen twin (light ratio 1, .5, .2): excess at the brightness seen, and ln(true mass / formula mass)")
for m in (5.5, 6.5, 7.5):
    o = []
    for dm in (0, .753, 1.75): m2 = m + 2.5 * np.log10(1 + 10 ** (-.4 * dm)); o.append("%+.3f %+.3f" % (C.together(m2, m2 + dm) - C.line(m), np.log((mass_of_MG(m2) + mass_of_MG(m2 + dm)) / mass_of_MG(m))))
    print("  M_G %.1f: " % m, "   ".join(o))
S = np.load(os.path.join(EXT, "wbm5/sky_nohidden.npz")); W = np.load(os.path.join(EXT, "wbm11/wide_sky7_00.npy")).astype(float); cN = np.load(os.path.join(EXT, "wbm7/close_sky7.npy"), mmap_mode="r"); g = np.random.default_rng(8)
print("planted: redness has nothing to do with mass (b = 0), but a share h of the stars redder than 0.10 hides a near twin (mass x 1.6, inner motion added as a normal push of 0.5 of the circular speed in each direction)")
for h in (0., .3, .6):
    r = []
    for k in range(3):
        Q = {}
        for l in LISTS:
            p = dict(P[l]); s = S[l + "|N"][k].astype(float) if l[-1] != "N" else (W[k] if l == "N" else np.array(cN[k])); f = [(np.nan_to_num(C.excess(p["MG" + n], p["c" + n])) > .10) & (g.random(len(s)) < h) for n in "12"]; m = (p["M1"] * np.where(f[0], 1.6, 1) + p["M2"] * np.where(f[1], 1.6, 1)) / p["M"]; push = .5 * np.sqrt(f[0].astype(float) + f[1]); s = np.hypot(s * np.sqrt(m) + push * g.normal(size=len(s)), push * g.normal(size=len(s))); p["v"] = s * p["vc"]; Q[l] = p
        T = A.table(Q, C); U = T[np.abs(T[:, 1]) < .1]; r.append([A.b_pairs(T), A.b_pairs(T, "shape"), A.b_pairs(U), A.b_pairs(U, "shape")])
    print("  h = %.1f: b_pairs middle %.2f shape %.2f; excess below 0.1 only: middle %.2f shape %.2f" % (h, *np.mean(r, 0)))
T = A.table(P, C); print("slope of ln mass per magnitude the pairs ask for, M_G 4.5 to 8.5: middle %.3f +- %.3f, shape %.3f +- %.3f" % tuple(v for t in ("middle", "shape") for v in (A.b_pairs(T, t, True)[1], np.std(boot(lambda i: A.b_pairs(T[i], t, True)[1], len(T), 40))))); x = np.arange(4.5, 8.51, .5); from partB import r_of; print("BMS1's steps over the same range, straight line: %.3f per magnitude" % np.polyfit(x, r_of(x), 1)[0])
