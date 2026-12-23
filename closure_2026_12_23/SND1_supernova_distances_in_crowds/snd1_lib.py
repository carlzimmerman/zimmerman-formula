"""SND1 shared functions: supernovae of Pantheon+ on disk, their crowding on the discs' own scale, what the listed distances of FASHI say at their places, and one weighted slope."""
import os, sys; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "KMP3_fresh_radio_discs")); from kmp3_lib import *
from scipy.integrate import quad; import json; HERE = os.path.dirname(os.path.abspath(__file__)); OUT.clear(); C0 = 299792.458; DATA = os.path.join(TOP, "real_research/data_cache/PantheonPlusSH0ES.dat"); PUB = os.path.join(TOP, "_external_data/snd1"); LO, HI = 20., 120.; AP = B.unit(np.array([167.94]), np.array([-6.93]))[0]
def cmb(ra, dec, cz): return np.asarray(cz) + 369.8 * (B.unit(ra, dec) @ AP)
def gallat(ra, dec): return np.degrees(np.arcsin(np.clip(B.unit(ra, dec) @ B.unit(np.array([192.85948]), np.array([27.12825]))[0], -1, 1)))
zz = np.linspace(0, .06, 601); DC = np.array([quad(lambda q: 1 / np.sqrt(.3 * (1 + q) ** 3 + .7), 0, v)[0] for v in zz])
def table(lo=LO, hi=HI):
    """one row per supernova; no brightness is turned into a distance here"""
    t = pd.read_csv(DATA, sep=r"\s+"); t["key"] = t.CID.astype(str).str.lower(); t["w"] = t.m_b_corr_err_DIAG ** -2.; rows = []
    for k, g in t.groupby("key", sort=True):
        a = g.iloc[0]; w = g.w / g.w.sum(); h = a.HOST_RA > 0 and a.HOST_ANGSEP >= 0; rows.append(dict(key=k, ra=a.HOST_RA if h else a.RA, dec=a.HOST_DEC if h else a.DEC, zcmb=float((g.zCMB * w).sum()), zhel=float((g.zHEL * w).sum()), zhd=float((g.zHD * w).sum()), m=float((g.m_b_corr * w).sum()), err=float(g.m_b_corr_err_DIAG.min()), verr=float(g.m_b_corr_err_VPEC.min()), mass=float(g.HOST_LOGMASS.median()), cal=int(g.IS_CALIBRATOR.max()), c=float((g.c * w).sum()), x1=float((g.x1 * w).sum()), n=len(g)))
    s = pd.DataFrame(rows); s["D"] = C0 * s.zcmb / 70.; s["cz"] = C0 * s.zhel; s["b"] = gallat(s.ra, s.dec); return s[(s.D >= lo) & (s.D <= hi) & (abs(s.b) > 10)].reset_index(drop=True)
def rhub(m, zcmb, zhel): return (m - 5 * np.log10((1 + zhel) * np.interp(zcmb, zz, DC))) / 5.   # log10 of distance over cz distance, zero point free
def disc_curve():
    """mean number of big galaxies within 8 Mpc against distance, from the fresh discs placed at cz / 70: the scale on which the discs' y is made"""
    p = os.path.join(PUB, "curve.json")
    if os.path.exists(p): return np.array(json.load(open(p)))
    F = fresh(); d = pd.concat(list(F.values())).reset_index(drop=True); D = cmb(d.ra, d.dec, d.cz) / 70; k = (D > 15) & (D < 125); d = d[k]; N = BIG.count(B.unit(d.ra, d.dec), D[k], BIG.own(d.ra, d.dec, d.cz.values)); c = np.polyfit(D[k], N, 2); os.makedirs(PUB, exist_ok=True); json.dump(list(c), open(p, "w")); return c
def crowd(ra, dec, D, cz, big=None, R=8., arcmin=2., dv=400.):
    """log10(1 + n), n = big galaxies within 8 Mpc over the discs' mean; the host's own entry left out"""
    big = BIG if big is None else big; u = B.unit(ra, dec); x = u * np.asarray(D)[:, None]; n = np.zeros(len(x))
    for i, l in enumerate(big.tree.query_ball_point(x, R)):
        l = np.array(l, int); own = (big.u[l] @ u[i] > np.cos(np.radians(arcmin / 60))) & (abs(big.cz[l] - cz[i]) < dv) if len(l) else np.zeros(0, bool); n[i] = (~own).sum()
    return np.log10(1 + n / np.maximum(np.polyval(disc_curve(), D), .1))
def streams(ra, dec, D, near=6., kmin=3):
    """what FASHI's stream model says at a place: middle of log10(listed distance x 70 / cz) of its sources within 6 Mpc in redshift space"""
    p = os.path.join(PUB, "streams.npz")
    if not os.path.exists(p):
        f = pd.read_csv(B.P("_external_data/fashi_dr2_2026_10_18/fashi_dr2.csv")); f = f[np.isfinite(f.distance) & np.isfinite(f.v_opt)]; d = cmb(f.ra, f.dec, f.v_opt) / 70; k = ((d > 12) & (d < 135) & (f.distance > 5)).values; os.makedirs(PUB, exist_ok=True); np.savez(p, x=B.unit(f.ra[k], f.dec[k]) * np.asarray(d)[k][:, None], r=np.log10(f.distance.values[k] / np.asarray(d)[k]))
    q = np.load(p); T = cKDTree(q["x"]); r = q["r"]; o = np.full(len(D), np.nan)
    for i, l in enumerate(T.query_ball_point(B.unit(ra, dec) * np.asarray(D)[:, None], near)):
        if len(l) >= kmin: o[i] = np.median(r[l])
    return o
def terms(D, more=()): z = lambda v: (v - v.mean()) / (v.std() + 1e-12); l = z(np.log10(D)); return np.stack([np.ones(len(D)), l, l * l] + [z(np.asarray(v, float)) for v in more], 1)
def slope(r, x, s, D, pos, more=(), cut=3., nb=400, rng=None, two=False):
    """weighted slope of r on x with distance terms out; misses pulled in to 3 spreads; error = the larger of whole 40 Mpc cubes and shuffles"""
    rng = np.random.default_rng(7) if rng is None else rng; Z = terms(D, more); w = 1 / s; xs = np.atleast_2d(x.T).T; A = np.c_[xs, Z]; k = xs.shape[1]
    def clean(v):
        q = np.linalg.lstsq(Z * w[:, None], v * w, rcond=None)[0]; e = (v - Z @ q) * w
        for _ in range(3): sp = 1.4826 * np.median(abs(e - np.median(e))); g = np.clip(e, np.median(e) - cut * sp, np.median(e) + cut * sp); q2 = np.linalg.lstsq(Z * w[:, None], g, rcond=None)[0]; 
        return g - (Z @ q2) * w
    e = clean(r); f = lambda e_, i=slice(None): np.linalg.lstsq((A * w[:, None])[i], e_[i], rcond=None)[0][:k]; b = f(e); sh = np.array([f(e[rng.permutation(len(e))]) for _ in range(nb)]); G = []
    for t in range(4):
        c = np.floor(pos / 40. + rng.random(3)).astype(int); _, i = np.unique(c, axis=0, return_inverse=True); i = i.ravel(); m = i.max() + 1; members = np.split(np.argsort(i, kind="stable"), np.cumsum(np.bincount(i))[:-1])
        for _ in range(nb // 4): G.append(f(e, np.concatenate([members[q] for q in rng.integers(0, m, m)])))
    es, ec = sh.std(0), 1.4826 * np.median(abs(np.array(G) - np.median(G, 0)), 0); er = np.maximum(es, ec); return dict(b=b, err=er, shuffle=es, cubes=ec, n=len(e), spread=float(1.4826 * np.median(abs(e))))
def save(name): open(os.path.join(HERE, name), "w").write("\n".join(OUT) + "\n")
