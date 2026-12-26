"""STW1, the reader's check of STW1: a0 of the wide samples, its climb, by own means on the old and the mended list. Writes nothing."""
import sys, math, json, os
sys.dont_write_bytecode = True
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
sys.path.insert(0, ROOT + "/closure_2026_12_25/PLG1_does_the_law_come_out_by_itself/READER")
import numpy as np, pandas as pd, one_scale as O
ST = ROOT + "/_external_data/stw1/"; LN = ROOT + "/closure_2026_12_25/STW1_same_discs_two_ways/"; PL = ROOT + "/closure_2026_12_25/PLG1_does_the_law_come_out_by_itself/"
EF = np.array([9.6, 9.9, 10.2, 10.4, 10.6, 10.9, 11.2])
def wmed(x, w):
    o = np.argsort(x); c = np.cumsum(w[o]); return x[o][np.searchsorted(c, .5 * c[-1])]
class L:
    """one list of discs, each disc once with its weight; H=None: catalogue distances; else FASHI from Hf, others from 70, to H"""
    def __init__(s, name, halo, H=None, Hf=74.):
        S = pd.read_pickle(ST + f"list_{name}.pkl"); S["n_"] = 1; k = S.groupby(["kind", "k"], sort=False).n_.sum(); S = S.drop_duplicates(["kind", "k"]).set_index(["kind", "k"]); S["w"] = k.reindex(S.index).values; S = S.reset_index()
        s.S = S; s.rad = (S.kind == "radio").values; hi = S.lmhi.astype(float).fillna(9.).values; f = np.ones(len(S)) if H is None else np.where(s.rad & (S.tel == "F").values, Hf, 70.) / H; s.f = f
        ms, md, mg, h = S.lms.values.astype(float), S.lmd.values.astype(float), S.lmg.astype(float).fillna(9.).values, S.h.astype(float).fillna(3.).values
        r = np.where(s.rad, .55 * 10 ** (.506 * hi - 3.293), S.rk.astype(float).fillna(5.).values); lv = np.where(s.rad, S.lv.astype(float), S.lvo.astype(float))
        W = dict(rad=s.rad, r=r, hi=hi, ms=ms, md=md, h=h, mg=mg, lv=lv); own = O.wide_own(W) * f; r = r * f; s.r, s.own, s.lv = r, own, lv; s.gn = own / r; s.w = S.w.values.astype(float); l2 = 2 * np.log10(f); s.ms, s.hi, s.md, s.lh = ms + l2, hi + l2, md + (0. if H is None else 2 * math.log10(70. / H)), np.log10(h * f)
        s.mb = np.where(s.rad, np.log10(10 ** ms + 1.33 * 10 ** hi), np.log10(10 ** ms + 10 ** mg)) + l2; s.y = {"measured": 2 * lv - np.log10(r)}
        for n, (A, B) in halo.items():
            for t, sq in (("bare", 0), ("squ", 1)):
                v = O.halo_v2(A + B * (s.md - 10.4), r); v = v * (.45 + .38 * (5.41 * own / v + 1.16) ** .53) if sq else v; s.y[n, t] = np.log10((own + v) / r)
    def a0(s, key, sets):
        """log a0; sets: list of index arrays, each half counts alike"""
        if key != "measured" and not isinstance(key, tuple): return (s.a0((key, "bare"), sets) + s.a0((key, "squ"), sets)) / 2
        y = s.y[key]; lo, hi = -12.5, -8.5
        for _ in range(28):
            m = (lo + hi) / 2; lo, hi = (m, hi) if sum(wmed(y[j] - O.law(s.gn[j], m), s.w[j]) for j in sets) > 0 else (lo, m)
        return (lo + hi) / 2
def halos(kind):
    q = {"same": ("plg1_real_both.json", "plg1_real.json"), "all": ("stw1_a1_part_all_both.json", "stw1_a1_part_all.json")}[kind]; o = {}
    for t, f in zip(("three", "frozen"), q):
        j = json.load(open((PL if kind == "same" else LN) + f)); h = j["main"]["halo"] if "main" in j else j["halo"]; o[t] = (h["A"], h["B"])
    return o
def classes(l, x, E): c = np.digitize(x, E) - 1; return [[np.flatnonzero((c == i) & (x < E[-1]) & k) for k in (l.rad, ~l.rad)] for i in range(len(E) - 1)]
def climb(l, C, key, draw=None):
    if draw is not None: C = [[draw.choice(j, len(j)) for j in q] for q in C]
    x = np.array([np.mean([wmed(l.mb[j], l.w[j]) for j in q]) for q in C]); y = np.array([l.a0(key, q) for q in C]); return np.polyfit(x - x.mean(), y, 1)[0], y, x
if __name__ == "__main__":
    g = np.random.default_rng(1)
    for name in ("same", "all"):
        for H in (None, 67.4):
            l = L(name, halos(name), H); sets = [np.flatnonzero(l.rad), np.flatnonzero(~l.rad)]; e = lambda a: 10 ** (a + 10)
            print(f"\n{name}, {'catalogue distances' if H is None else '67.4, FASHI from 74'}: {len(sets[0])} radio discs (rows {l.w[sets[0]].sum():.0f}), {len(sets[1])} DESI; halo {halos(name)}")
            for k in ("measured", "three", "frozen"): print(f"   {k:9s} a0 both {e(l.a0(k, sets)):.3f}  radio {e(l.a0(k, sets[:1])):.3f}  DESI {e(l.a0(k, sets[1:])):.3f}")
            b = [l.a0("measured", [g.choice(j, len(j)) for j in sets]) for _ in range(60)]; print(f"   error by chance of the measured a0: {np.std(b, ddof=1):.3f} dex")
            C = classes(l, l.S.lmd.values.astype(float), EF)
            for k in ("measured", "three", "frozen"):
                c, y, x = climb(l, C, k); s = "" 
                if k == "measured": s = f" +- {np.std([climb(l, C, k, g)[0] for _ in range(60)], ddof=1):.3f}"
                print(f"   climb {k:9s} {c:+.3f}{s}   by class " + " ".join(f"{e(v):.2f}" for v in y) + "   x " + " ".join(f"{v:.2f}" for v in x))
            for t, j in (("radio", 0), ("DESI", 1)): print(f"   climb measured, {t} alone {climb(l, [[q[j]] for q in C], 'measured')[0]:+.3f}")
