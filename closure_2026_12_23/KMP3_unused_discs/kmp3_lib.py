"""KMP3: tables of discs never read, and the fit. Rules: FROZEN_CRITERIA.md, committed first. Law, forecast, terms, crowding and slope are KMP1B's (b_lib.py), lists and cuts KMP2's (kmp2.py), both unchanged.
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import os, sys, io, json, contextlib
sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(os.path.dirname(HERE)); K2 = os.path.join(TOP, "closure_2026_12_23", "KMP2_count_of_fresh_discs"); STORE = os.path.join(TOP, "_external_data", "kmp3")
sys.path[:0] = [os.path.join(TOP, "closure_2026_12_22", "KMP1B_blind_crowding"), K2]
import numpy as np, pandas as pd, b_lib as L, b_samples as B
from b_lib import A0, unit, demean, robust, takeout, dummies, perm, cubes
from scipy.spatial import cKDTree
NAMES = ("T1", "T2", "T3"); END = "Adopts nothing. kappa = 1/2 FITTED; not theory closed."

def build():
    """KMP2's lists made again, with the width, line shape and size of each disc beside them; kept outside git"""
    src = open(os.path.join(K2, "kmp2.py")).read(); src = src[:src.index("# ---------- cuts and expected error")].replace("__file__", repr(os.path.join(K2, "kmp2.py")))
    ns = {}
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, "kmp2", "exec"), ns)
    a, T, used = ns["a"], ns["T"], ns["used"]; f = ns["f"]; h = ns["h"]; both = ns["both"]; cf = ns["viz"]("cf4_tf.tsv"); D4 = ns["cmb"](cf._RA, cf._DE, cf.HRV) / 70
    t1 = B.tsv("alfalfa_sdss_durbala2020_t1.tsv").drop_duplicates("AGC").set_index("AGC"); link = pd.read_csv(B.P("_external_data/fashi_dr2_2026_10_18/fashi_alfalfa.csv")).drop_duplicates("FASHI_ID"); agc = link.AGCNr.astype(str).str.strip().str.lstrip("0"); agc.index = link.FASHI_ID; ba = pd.Series(t1["b/a"])
    def src_f(g): return dict(id=g.fashi_id.astype(str), ra=g.ra, dec=g.dec, cz=g.v_opt, D=g.distance, lmhi=g.mass, W=g.W_50, W20=g.W_20, rel=g.W_50_err / g.W_50, snr=g.snr, egas=g.mass_err, i_sdss=B.tilt(g.fashi_id.map(agc).map(ba).values.astype(float))), 90, 180, True, "F"
    def src_a(g): return dict(id="A" + g.AGC, ra=g[ns["rc"]], dec=g[ns["dc"]], cz=g.Vhel, D=g.Dist, lmhi=g.logMHI, W=g.W50, W20=g.W20, rel=g.e_W50 / g.W50, snr=g.SNR, egas=.06 + 0 * g.W50, i_sdss=B.tilt(g.AGC.map(ba).values.astype(float))), 30, 180, False, "A"
    def src_c(g): return dict(id="P" + g.PGC.astype(int).astype(str), ra=g._RA, dec=g._DE, cz=g.HRV, D=D4, lmhi=ns["flux"](10 ** (.4 * (17.40 - g.m21)), D4), W=g.Wmx, W20=np.nan * g.Wmx, rel=g.e_Wmx / g.Wmx, snr=99. + 0 * g.Wmx, egas=.06 + 0 * g.Wmx, i_sdss=np.nan * g.Wmx), 30, 180, False, "C"
    ff, fa, h1 = f[f.fashi_id.isin(both)], f, h[h.HI == 1]; o = []
    for steep, lists in ((False, (src_f(ff), src_a(h1), src_c(cf))), (True, (src_f(fa), src_a(h1), src_c(cf)))):
        take = set(used)
        for c, rad, near, largest, tel in lists:
            d = pd.DataFrame({k: np.asarray(v) for k, v in c.items()}); d = d[np.isfinite(d[["ra", "dec", "cz", "D", "lmhi"]].astype(float)).all(axis=1)].sort_values("rel", kind="stable").reset_index(drop=True)
            if steep: d = d[(d.D >= 20) & (d.D <= 120) & (d.rel < .10) & (d.snr >= 10) & (d.lmhi > 7)].reset_index(drop=True)
            d["k"], d["nb"] = ns["partner"](d.ra, d.dec, d.cz, rad, near, largest); s = a.iloc[np.maximum(d.k.values, 0)].reset_index(drop=True); d["ra"], d["dec"] = s.ra, s.dec; d["inc"] = B.tilt(s.ba.values); d["lms"] = B.logms(s.r0.values, s.gr.values, d.D.values); d["mb"], d["x"] = B.mbx(d.lms, d.lmhi)
            d["size"] = np.log10(s.d26 * d.D); d["gr"], d["sersic"], d["ebv"], d["good"], d["tel"], d["steep"] = s.gr, s.sersic, s.ebv, s.good, tel, steep; d["z_mag"], d["w1"] = s.z_mag_sb26, s.flux_w1
            if not steep:      # KMP2's cuts, all worked out on the whole list, one disc for each atlas galaxy
                d = d[(d.k >= 0) & (d.D >= 20) & (d.D <= 120) & ~d.k.isin(take) & ~d.k.duplicated() & (d.inc >= 45) & (d.inc <= 80) & d.good & (d.ebv < .15) & (d.mb >= 9) & (d.mb <= 11.5) & (d.lmhi > 7) & (d.rel < .10) & (d.snr >= 10) & ~d.nb]
            else: d = d[(d.k >= 0) & ~d.nb & ~d.k.isin(take)].drop_duplicates("k"); d = d[(d.inc > 80) & d.good & (d.ebv < .15) & (d.mb >= 9) & (d.mb <= 11.5)]
            take |= set(d.k); o.append(d)
    d = pd.concat(o, ignore_index=True); d["shape"] = np.clip(np.log10(np.maximum(d.W20.astype(float).fillna(0), d.W) / d.W), 0, .6); d["table"] = np.where(d.tel == "C", "T3", np.where(d.steep, "T2", "T1")); d["own"] = np.where(d.tel == "C", d.steep, d.tel == "A").astype(float)
    os.makedirs(STORE, exist_ok=True); np.save(os.path.join(STORE, "used_rows.npy"), np.array(sorted(set(used) - {-1})))   # rows of the atlas table
    ; d.to_pickle(os.path.join(STORE, "discs.pkl")); return d
def discs():
    p = os.path.join(STORE, "discs.pkl"); d = pd.read_pickle(p) if os.path.exists(p) else build(); return {t: d[d.table == t].reset_index(drop=True) for t in NAMES}

NUM = L.NUM
def speed(d):
    """log V by each telescope's width rule; Cosmicflows-4: its own corrected width over 2 sin(tilt)"""
    w = np.log10(d.W.values.astype(float) / (2 * np.sin(np.radians(d.inc.values))) / 150.); o = np.empty(len(d))
    for t, p in (("F", NUM["width_fashi"]), ("A", NUM["width_alfalfa"]), ("C", dict(p0=0., p1=1.))): k = d.tel.values == t; o[k] = p["p0"] + p["p1"] * w[k]
    return np.log10(150.) + o + NUM["lean"] * d.x.values
class Tab(L.Prep):
    """one table prepared as KMP1B prepares a sample, with a level of its own for the second telescope (T3: for edge-on discs)"""
    def __init__(s, d, a0, big, own_dv=300., extra=(), dec2=False, how=("in", 3.), lv=None):
        s.d = d = d.reset_index(drop=True); s.tel = "F"; s.how = how; s.cut = 3.; s.D = d.D.values; s.use = np.ones(len(d), bool); s.big = big; s.pos = L.pos(d); s.g = L.groups(d); s.lv = speed(d) if lv is None else lv
        s.ll, s.S = L.forecast(d, "F", a0); s.e = s.lv - s.ll; X, s.k = L.design(d, d.x.values, extra=[d[c].values for c in extra if d[c].std() > 0], dec2=dec2); o = d.own.values; s.X = np.c_[X, o] if 0 < o.sum() < len(o) else X
        s.own = near_own(big, d, own_dv); s.N = big.count(unit(d.ra, d.dec), s.D, s.own); s.n, s.Nm = L.overmean(s.N, s.D, s.use); s.y = np.log10(1 + s.n); s.w = np.ones(len(d), bool); s.clean(s.e)
    def clean(s, e):
        """terms out; far misses pulled in, dropped or left; levels of the groups out"""
        s.b, r, s.s = robust(s.X, e, s.k); z = r / s.s; h, c = s.how; s.w = np.abs(z) <= c if h == "drop" else np.ones(len(z), bool); z = np.clip(z, -c, c) if h == "in" else z; s.u_ = np.zeros(len(z)); s.u_[s.w] = demean(z[s.w], s.g[s.w]); return s.u_
    def slope(s, use=None, y=None, u=None, draws=None, boot=True):
        k = s.w & (s.use if use is None else use); y = s.y if y is None else y; u = s.u_ if u is None else u
        return L.Slope(u[k], y[k], s.S[k], s.s[k], s.X[k], s.g[k], s.pos[k], boot=boot, draws=None if draws is None else [(c[k], C) for c, C in draws])
def near_own(big, d, dv):
    c = 2 * np.sin(np.radians(1 / 60.) / 2); return [[j for j in l if abs(big.cz[j] - v) <= dv] for l, v in zip(big.sky.query_ball_point(unit(d.ra, d.dec), c), d.cz.values)]
def joint(P, uses=None, ys=None, seed=5):
    """the tables' slopes joined, with the same cubes for all. Returns L.result's list, joined last"""
    n = np.cumsum([0] + [len(p.d) for p in P]); dr = cubes(np.concatenate([p.pos for p in P])); S = [p.slope(None if uses is None else uses[i], None if ys is None else ys[i], draws=[(c[n[i]:n[i + 1]], C) for c, C in dr]) for i, p in enumerate(P)]; return L.result(S, seed)
def word(q, e, old=-.133):
    z0, z1 = q / e, (q - old) / e; return ("SMALLER" if z1 >= 3 else "IT HOLDS") if z0 <= -3 else "GONE" if z1 >= 3 else "CANNOT TELL"
def flags(big, d):
    """lone: no big galaxy heavier than the disc within 1 Mpc across and 1,000 km/s; companion: one within 0.5 Mpc and 500 km/s. Own entry out to 1,000 km/s (OPC1's star masses for 2MRS)"""
    m = -.4 * (big.M - 3.28) - .2; p = unit(d.ra, d.dec); lone, comp = np.ones(len(d), bool), np.zeros(len(d), bool)
    for i, l in enumerate(big.sky.query_ball_point(p, 1. / d.D.values)):
        if not l: continue
        l = np.array(l); x = np.linalg.norm(big.u[l] - p[i], axis=1); dv = np.abs(big.D[l] - d.D.values[i]) * 70; g = ~((x < 60 / 206265) & (np.abs(big.cz[l] - d.cz.values[i]) < 1000)) & (m[l] > d.lms.values[i]); lone[i] = not (g & (dv < 1000)).any(); comp[i] = (g & (dv < 500) & (x * d.D.values[i] < .5)).any()
    return lone, comp
class Log:
    def __init__(s, name): s.f = open(os.path.join(HERE, name), "w")
    def __call__(s, *a): t = " ".join(map(str, a)); print(t, flush=True); print(t, file=s.f, flush=True)
    def close(s): s(END); s.f.close()
def line(r, names=NAMES): return "; ".join(f"{n} {o['q']:+.3f} +- {o['err']:.3f} ({o['n']})" for n, o in zip(names, r[:-1])) + f" | JOINED {r[-1]['q']:+.4f} +- {r[-1]['err']:.4f}, z {r[-1]['z']:+.2f}"
