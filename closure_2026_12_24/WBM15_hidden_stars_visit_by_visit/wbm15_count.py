#!/usr/bin/env python3
"""WBM15, parts A, B, C: the count.   python3 -B wbm15_count.py fake KIND SKY    a made-up sky read as if it were real (test)
python3 -B wbm15_count.py real                                               -> wbm15_count.json"""
import glob, json, os, sys
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k_] = "1"
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import fisher_exact
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); EXT = os.path.join(ROOT, "_external_data"); sys.path[:0] = [HERE, os.path.join(HERE, "..", "WBM6_who_are_the_fast_pairs")]
import wbm15_find as W
from wbm6_fast import twins, props
LINE = 13.816; ED = np.array([LINE, 20, 30, 50, 100, 200, 1e12]); KINDS = ("C", "slow", "LO", "HI"); CUTS = ("", "_L200", "_L100", "_L50", "_L30"); O = os.path.join(EXT, "wbm15"); MED = 2 * np.log(2)
P = dict(np.load(os.path.join(O, "plan.npz"))); F = dict(np.load(os.path.join(O, "found.npz"))); G = dict(np.load(os.path.join(O, "geometry.npz"))); Z = np.load(os.path.join(EXT, "wbm_shared/pairs.npz")); S = np.load(os.path.join(EXT, "wbm6/signs.npz")); at = P["at"]; have = (at >= 0).all(1); A2 = at[have]; B2 = F["bin"][A2]; PR = props(Z, S, "U")[have]
z = lambda k: Z["U_main|%s" % k][have]; VREAL = z("v_perp_kms") / (29.7847 * np.sqrt((z("M1_msun") + z("M2_msun")) / (z("sep_kAU") * 1e3))); ru = S["U_ruwe"][have]; GM = S["U_phot_g_mean_mag"][have]; dirty = S["U_dirty_2"][have]


def cal(D):
    """divide by the noise factor of the ten brightness bins, as for the real stars"""
    k = np.array([np.median(D[B2 == i]) / MED for i in range(10)]); return D / k[B2]


SK = {}
def skies(k):
    if k not in SK:
        z_ = [np.load(f) for f in sorted(glob.glob(os.path.join(O, "skyr_%s_[0-9][0-9][0-9].npz" % k)))]; v, D, D2 = (np.concatenate([q[n] for q in z_])[:, have] for n in ("v", "D1", "D2")); SK[k] = (v, np.array([cal(d) for d in D]), np.array([cal(d) for d in D2]))
    return SK[k]


def ladder(M): return np.array([((M > a) & (M <= b)).sum() for a, b in zip(ED, ED[1:])], float)


def model(k, line=LINE, fast=1.2, slow=.8, use=None, both=False):
    """per sky: ladder of pair bends; number of fast pairs; fast pairs that bend less the share of their slow neighbours (4 nearest, may repeat); share of slow, fast that bend"""
    key = (k, line, fast, slow, both, None if use is None else use.tobytes())
    if key in MO: return MO[key]
    v, D, D2 = skies(k); u = np.ones(v.shape[1], bool) if use is None else use; r = []
    for i in range(len(v)):
        M = D[i].max(1); b = (M > line) | (both & (D2[i].max(1) > line)); f = np.flatnonzero((v[i] > fast) & u); s = np.flatnonzero((v[i] < slow) & u); _, j = cKDTree(PR[s]).query(PR[f], k=4); r.append(np.r_[ladder(M[u]), len(f), b[f].sum() - b[s][j].mean(1).sum(), b[s].mean(), b[f].mean()])
    MO[key] = np.mean(r, 0); return MO[key]


MO = {}


def fitcut(n, ch):
    """for each kind: amount F, line of the catalogue's own cut, share it takes, from the whole ladder; all choices within 1 of the best chi square (Poisson)"""
    none = model("none")[:6]; out = {}
    for k in KINDS:
        full = model(k)[:6] - none; T = []
        for c in CUTS[1:]:
            cut = model(k + c)[:6] - none
            for q in np.linspace(0, 1, 21):
                t = np.maximum((1 - q) * full + q * cut, 0)
                for f in np.geomspace(.02, 4, 160): m = np.maximum(ch + f * t, .05); T.append((2 * (m - n + n * np.log(np.maximum(n, 1e-9) / m)).sum(), f, c, q))
        x = np.array([a[0] for a in T]); b = T[int(x.argmin())]; out[k] = dict(chi=float(b[0]), F=float(b[1]), cut=b[2][2:], share=float(b[3]), near=[(t[2], t[3]) for t in T if t[0] < x.min() + 1])
    return out


def rate(v, bend, fast=1.2, slow=.8, use=None, seed=3):
    """fast pairs that bend against 4 slow twins each"""
    u = np.ones(len(v), bool) if use is None else use; f = np.flatnonzero((v > fast) & u); s = np.flatnonzero((v < slow) & u); T = twins(f, s, PR); a, t = bend[f].astype(float), bend[T].mean(1); g = np.random.default_rng(seed); i = g.integers(0, len(f), (4000, len(f))); e = (a - t)[i].mean(1).std(); e = max(e, np.sqrt(1. / len(f) ** 2)); return dict(n=len(f), fast=float(a.mean()), twins=float(t.mean()), E=float((a - t).mean()), err=float(e), X=float((a - t).sum()), p=float(fisher_exact([[a.sum(), len(f) - a.sum()], [bend[T].sum(), bend[T].size - bend[T].sum()]])[1])), f, T


def carry(r, fits, nfast, line=LINE, fast=1.2, slow=.8, use=None, both=False):
    """H: share of the excess of fast pairs that hidden stars carry, by kind; error from counting, from the cut's fit, from the kinds"""
    n0 = model("none", line, fast, slow, use, both)[6]; H, sp, fore = {}, {}, {}
    for k in KINDS:
        a = model(k, line, fast, slow, use, both); w = []
        for c, q in set(fits[k]["near"]) | {("_L" + fits[k]["cut"], fits[k]["share"])}: m = (1 - q) * a + q * model(k + c, line, fast, slow, use, both); w.append((m[6] - n0) / m[7])
        q = fits[k]["share"]; m = (1 - q) * a + q * model(k + "_L" + fits[k]["cut"], line, fast, slow, use, both); H[k] = r["X"] * (m[6] - n0) / m[7] / (nfast - n0); sp[k] = (max(w) - min(w)) / 2 / ((m[6] - n0) / m[7]); fore[k] = float(m[7] / m[6])
    h = float(np.mean(list(H.values()))); e = h * np.sqrt((r["err"] * r["n"] / max(r["X"], 1e-9)) ** 2 + nfast / (nfast - n0) ** 2 + np.mean(list(sp.values())) ** 2 + ((max(H.values()) - min(H.values())) / 2 / max(h, 1e-9)) ** 2) if r["X"] > 0 else r["err"] * r["n"] * 3 / (nfast - n0); return h, float(e), {k: round(float(v), 3) for k, v in H.items()}, fore, float(n0)


def words(r, rf, h, e, fore):
    seen = r["E"] > 4 * r["err"] and rf["E"] > 4 * rf["err"]; no = r["E"] < 2 * r["err"] and r["E"] + 3 * r["err"] < fore["C"]; w = "SEEN" if seen else "NOT SEEN" if no else "CANNOT TELL"; return w, ("MOST" if h - 2 * e > .5 else "A PART" if h + 2 * e < .5 and seen else "HOW MUCH CANNOT BE TOLD")


def go(v, D, D2, firm, ch, real):
    M = D.max(1); n = ladder(M); none = model("none")[:6]; J = dict(pairs=len(v), ladder=n.tolist(), chance=ch.round(1).tolist(), made_up_C=model("C")[:6].round(1).tolist()); print("pairs with both stars %d; D of 13.8-20, -30, -50, -100, -200, more: %s; by chance %s" % (len(v), n.astype(int), ch.round(1))); fits = fitcut(n, ch)
    for k in KINDS: f = fits[k]; print("   %-4s F %.2f, cut at %s takes %.2f, chi square %.1f (6 numbers, 3 fitted); its own ladder %s" % (k, f["F"], f["cut"], f["share"], f["chi"], model(k)[:6].round(0).astype(int)))
    fc = fits["C"]; t = (1 - fc["share"]) * model("C")[:2] + fc["share"] * model("C_L" + fc["cut"])[:2] - none[:2]; lo, cl = n[:2].sum(), ch[:2].sum(); FF = (lo - cl) / t.sum(); eF = np.sqrt((np.sqrt(max(lo, 1)) / t.sum()) ** 2 + (cl / 3 / t.sum()) ** 2 + .15 ** 2 * max(FF, .3) ** 2); w = "FEWER" if FF + 3 * eF < 1 else "MORE" if FF - 3 * eF > 1 else "AS MANY" if abs(FF - 1) < 2 * eF else "CANNOT TELL"; J["A"] = dict(F=FF, err=eF, word=w, pairs_low=lo, chance_low=cl, made_up=t.sum(), fits={k: {a: b for a, b in f.items() if a != "near"} for k, f in fits.items()}); print("A: F = %.2f +- %.2f  %s   (seen %d, by chance %.0f, the mix would give %.0f; hidden in %.3f of the pairs)" % (FF, eF, w, lo, cl, t.sum(), FF * .243))
    b = M > LINE; r, f, T = rate(v, b); rf, _, _ = rate(v, firm); h, e, H, fore, n0 = carry(r, fits, r["n"]); w = words(r, rf, h, e, fore); J["B"] = dict(bends=r, firm=rf, H=h, H_err=e, H_by_kind=H, foretold=fore, newton=n0, words=w); print("B: fast pairs %d (Newton %.0f). bend: fast %.3f (%d), twins %.3f, E = %.3f +- %.3f (p %.0e); firm: %.3f, %.3f, E = %.3f +- %.3f; foretold E %s" % (r["n"], n0, r["fast"], b[f].sum(), r["twins"], r["E"], r["err"], r["p"], rf["fast"], rf["twins"], rf["E"], rf["err"], {k: round(x, 3) for k, x in fore.items()})); print("   H = %.2f +- %.2f %s   %s" % (h, e, H, " / ".join(w)))
    pc = (b & (v > 1.2)).sum() - ch.sum() / len(v) * r["n"]; print("   of the pairs that truly bend, fast: %.3f +- %.3f (mix 0.26, slow orbits 0.48)" % (pc / (b.sum() - ch.sum()), np.sqrt((b & (v > 1.2)).sum()) / (b.sum() - ch.sum()))); J["B"]["fast_of_bending"] = pc / (b.sum() - ch.sum())
    if not real: return J
    e2 = lambda x: np.concatenate([np.add.reduceat(x.astype(float), G["off"][:-1])]) / np.diff(G["off"]); two = e2(G["two"] | G["blend"])[A2]; rows = [("firm bends only", dict(bend=firm), {}), ("line at 20", dict(bend=M > 20), dict(line=20)), ("line at 20.7 (gate 3)", dict(bend=M > 1.5 * LINE), dict(line=1.5 * LINE)), ("change of bend also counted", dict(bend=b | (D2.max(1) > LINE)), dict(both=True)), ("fast from 1.4", dict(bend=b, fast=1.4), dict(fast=1.4)), ("both RUWE below 1.1", dict(bend=b, use=(ru < 1.1).all(1)), dict(use=(ru < 1.1).all(1))), ("both brighter than 15", dict(bend=b, use=(GM < 15).all(1)), dict(use=(GM < 15).all(1))), ("no two-peaked or blended visit", dict(bend=b, use=(two == 0).all(1)), dict(use=(two == 0).all(1))), ("twins from all pairs below 1.0", dict(bend=b, slow=1.0), dict(slow=1.0))]; J["rows"] = {}; frag = []
    for name, a, m in rows:
        q, _, _ = rate(v, **a); hh, ee, _, fo, _ = carry(q, fits, q["n"], **m); w2 = words(q, q, hh, ee, fo); J["rows"][name] = dict(q, H=hh, H_err=ee, words=w2); frag += [name] if w2 != w else []; print("   %-32s fast %3d: %.3f, twins %.3f, E = %.3f +- %.3f; H = %.2f +- %.2f  %s" % (name, q["n"], q["fast"], q["twins"], q["E"], q["err"], hh, ee, " / ".join(w2)))
    J["B"]["fragile"] = frag; print("   rows that change a word:", frag or "none")
    c = ~dirty; q, f, T = rate(v, b, use=c); left = lambda x: ((x > 1.2) & c).sum(-1); lb = (v > 1.2) & c & ~b; J["C"] = dict(q, left=int(lb.sum()), newton=float(left(skies("none")[0]).mean()), law=[float(left(skies(k)[0]).mean()) for k in ("lawc", "lawa")]); print("C: clean fast pairs %d: %.3f bend, clean twins %.3f, E = %.3f +- %.3f; left without any sign %d; Newton makes %.0f, the law %.0f / %.0f" % (q["n"], q["fast"], q["twins"], q["E"], q["err"], lb.sum(), J["C"]["newton"], *J["C"]["law"])); q, _, _ = rate(v, b, use=dirty); J["C"]["dirty"] = q; print("   fast pairs with a sign %d: %.3f bend, twins %.3f" % (q["n"], q["fast"], q["twins"])); return J


if __name__ == "__main__":
    if sys.argv[1] == "fake":
        k, i = sys.argv[2], int(sys.argv[3]); v, D, D2 = skies(k); print("== a made-up sky read as real:", k, i); go(v[i], D[i], D2[i], D[i].max(1) > LINE, model("none")[:6], False)
    else:
        K = W.level(F, F["bin"], F["used"]); C = W.chance(F, F["bin"], F["used"], tuple(ED[:-1])); c = np.array([sum(C[B2[:, j], i].sum() for j in (0, 1)) for i in range(6)]); ch = c - np.r_[c[1:], 0]; D, D2 = K["D1"][A2], K["D2"][A2]; firm = ((D > LINE) & (F["low"][A2] / K["kD1"][B2] > 9.21)).any(1); J = go(VREAL, D, D2, firm, ch, True); json.dump(J, open(os.path.join(HERE, "wbm15_count.json"), "w"), indent=1, default=float)
