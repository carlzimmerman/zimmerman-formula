"""step 6 (no vote): how far can the measured masses be trusted?"""
from s1_lib import *
import partA as A
from partB import MID, MU, r_of
np.seterr(all="ignore"); P = load_pairs(); C = Colours(P); D, _, ALL = load_systems(); d = A.pick(D); e, MG, lnr, sig = A.orbit_xy(d, C); n = len(e)
def show(t, x, y, w=None, B=400):
    f = lambda i: np.array([middle_reg(y[i], x[i]), np.linalg.lstsq(x[i], y[i], rcond=None)[0]]); a = f(np.arange(len(y))); s = np.std([f(i) for i in np.random.default_rng(1).integers(0, len(y), (B, len(y)))], 0); print("  %-46s middle %.2f +- %.2f   plain mean %.2f +- %.2f" % (t, a[0][1], s[0][1], a[1][1], s[1][1]))
print("1. b_orbit read other ways (114 systems)"); o = np.ones(n)
show("brightness = light together", np.stack([o, e, MG - 6.5], 1), lnr); show("brightness = first star", np.stack([o, e, d["MG1"] - 6.5], 1), lnr); show("brightness = mean of the two", np.stack([o, e, (d["MG1"] + d["MG2"]) / 2 - 6.5], 1), lnr); show("brightness of both stars free", np.stack([o, e, d["MG1"] - 6.5, d["MG2"] - 6.5], 1), lnr); show("no brightness", np.stack([o, e], 1), lnr)
b, sc = orbit_fit(e, MG, lnr, sig, True); r = lnr - b[0] - b[1] * e - b[2] * (MG - 6.5); print("  leftover in units of stated error: 5/16/50/84/95", np.quantile(r / sig, [.05, .16, .5, .84, .95]).round(1), "; in ln mass", np.quantile(r, [.05, .16, .5, .84, .95]).round(3))
for lo, hi in ((0, .05), (.05, .1), (.1, .15), (.15, .4)): q = (sig >= lo) & (sig < hi); print("  stated error %.2f-%.2f: n %3d, middle ln r %.3f, spread (half of 16 to 84) %.3f, middle stated error %.3f" % (lo, hi, q.sum(), np.median(lnr[q]), np.diff(np.quantile(lnr[q], [.16, .84]))[0] / 2, np.median(sig[q])))
q = np.abs(r) < .35; print("  without the", (~q).sum(), "systems off by more than 0.35: b = %.2f +- %.2f" % (orbit_fit(e[q], MG[q], lnr[q], sig[q])[1], np.std(boot(lambda i: orbit_fit(e[q][i], MG[q][i], lnr[q][i], sig[q][i])[1], q.sum(), 400))))
print("2. first and second star of all systems with a light ratio, ln(measured / formula), middle +- error, n")
l1, l2 = np.log(D["m1"] / D["F1"]), np.log(D["m2"] / D["F2"]); med = lambda x: "%+.3f +- %.3f (%3d)" % (np.median(x), 1.2533 * np.std(np.clip(x - np.median(x), -.4, .4)) / max(len(x), 1) ** .5, len(x)) if len(x) > 4 else "too few (%d)" % len(x)
for a in range(3, 10): print("  M_G %d-%d   first %s   second %s" % (a, a + 1, med(l1[(D["MG1"] >= a) & (D["MG1"] < a + 1)]), med(l2[(D["MG2"] >= a) & (D["MG2"] < a + 1)])))
i1, i2 = (D["MG1"] > 4.5) & (D["MG1"] < 8.5), (D["MG2"] > 4.5) & (D["MG2"] < 8.5); y = np.concatenate([l1[i1], l2[i2]]); x = np.stack([np.ones(len(y)), np.r_[np.zeros(i1.sum()), np.ones(i2.sum())], np.r_[D["MG1"][i1], D["MG2"][i2]] - 6.5], 1); idx = np.r_[np.where(i1)[0], np.where(i2)[0]]; g = np.random.default_rng(2)
def fs(w): X = x * w[:, None]; k = w > 0; return np.linalg.lstsq(x[k] * w[k, None] ** .5, y[k] * w[k] ** .5, rcond=None)[0], middle_reg(y[k], x[k], w[k])
c0 = fs(np.ones(len(y))); bs = np.array([fs(np.bincount(g.integers(0, len(D["G"]), len(D["G"])), minlength=len(D["G"]))[idx].astype(float)) for _ in range(300)]).std(0); print("  second minus first at equal brightness: mean %.3f +- %.3f, middle %.3f +- %.3f; slope with M_G then: mean %.3f +- %.3f, middle %.3f +- %.3f" % (c0[0][1], bs[0][1], c0[1][1], bs[1][1], c0[0][2], bs[0][2], c0[1][2], bs[1][2]))
for nm, s in (("first stars", i1), ("second stars", i2)): X = np.stack([np.ones(s.sum()), (D["MG1"] if nm[0] == "f" else D["MG2"])[s] - 6.5], 1); show("slope with M_G, " + nm, X, (l1 if nm[0] == "f" else l2)[s])
print("3. ratio of the two masses: ln(m2/m1) minus ln(formula ratio): 16/50/84", np.quantile(l2 - l1, [.16, .5, .84]).round(3)); k = d["how"] == "ORBITAL_SB2"
print("4. by kind of orbit, one factor for the system from its light together (needs no light ratio; BMS1's second estimator)"); al = ALL; al["c"] = al["c"]; mg, lr, sg, ix = B1.system_light(al); hw = al["how"][ix]
for h in np.unique(hw):
    q = hw == h; m = q & (mg > 4.5) & (mg < 8.5); b_ = q & (mg <= 4.5); print("  %-22s all n %3d middle %.3f | first star M_G 4.5-8.5: n %3d %s | brighter: n %3d %s" % (h, q.sum(), np.median(lr[q]), m.sum(), med(lr[m]), b_.sum(), med(lr[b_])))
print("5. does ln r of the system go with things it should not know? (114 systems, plain and middle slopes, brightness and excess free)")
for nm, v in (("ln distance", np.log(100 / d["plx"] * 10)), ("light ratio", d["fr"]), ("stated error", sig), ("ln stated light-ratio error", np.log((d["fru"] - d["frl"]) / 2 / d["fr"]))): show(nm, np.stack([o, v, e, MG - 6.5], 1), lnr)
