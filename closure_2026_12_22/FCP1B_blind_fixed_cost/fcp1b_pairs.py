"""FCP1B step 4: the fall of lone pairs with a push that costs a fixed energy per volume. Main row: WGH1's published draw, weight 0.876 +- 0.127. Simulated pairs, background, halo mass inside a radius, rule 6's share, projection, widths and score are MGP1's and WGH1's, imported; the fall, the zones and the push are this program's own.
Force on the relative distance r: -G p r/((d^2 + 5^2) d) + 0.7 H0^2 r, p = m1 + m2 - left (Q1 h2/(1+h2) + Q2 h1/(1+h1)); m = halo mass inside d (never below the ordinary mass 1.3 x stars), Q = m less ordinary, h1 = min(rule 6's share, d sqrt(a0/(G Q2))). left = the two-body push of fcp1b_two.npz at d/(R1+R2) and share R1^2/(R1^2+R2^2); 0 beyond the distance where the zones part.
R: the outermost radius with G M_c(<R)/R^2 = D0 a0, D0 = y0/(1+y0).
Integrator: a fourth order splitting (Omelyan's PEFRL), 3.8 Gyr in blocks of 0.02 Gyr, each pair with its own number of substeps 2^k.
python3 -B fcp1b_pairs.py NAME [setting ...], a setting is FOOT:Y0[:key=value,...]. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP); EXT = os.path.join(REPO, "_external_data")
os.environ.setdefault("MGP1_SCRATCH", os.path.join(EXT, "ktp1", "sc")); os.environ.setdefault("WGH1_TREE", os.path.join(EXT, "kwh1", "tree", "closure_2026_12_22", "MGP1_many_galaxy_pairs"))
import numpy as np; np.seterr(all="ignore"); _a = sys.argv; sys.argv = ["x"]; sys.path[:0] = [os.path.join(UP, "WGH1_weighed_pairs"), os.environ["WGH1_TREE"]]; import mgp1_lib as ML; from wgh1_score import score; sys.argv = _a
END = "FCP1B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."; LOG = []; AL, ER = .876, .127; A_, S_ = .5 * math.log(AL), .5 * ER / AL; T8 = 3.8; EPS = 5.; LAM = ML.OL * ML.H0 ** 2
def P(s=""): print(s, flush=True); LOG.append(s)
_z = np.load(os.path.join(HERE, "fcp1b_two.npz")); TT = np.linspace(0, 1, 401); QQ = np.r_[_z["q"], 1.]; SC = np.r_[_z["sc"], 1.]; TB = np.ones((len(QQ), len(TT)))
for i in range(len(_z["q"])): k = np.isfinite(_z["push"][i]); TB[i] = np.interp(TT * SC[i], np.r_[0, _z["s"][k]], np.r_[1, _z["push"][i][k]])
def left(s, q, part=None):
    """push over the point rate; s = d/(R1+R2), q = share of the larger. part: the zones part at this s instead of where J crosses"""
    f = np.clip(np.interp(q, QQ, np.arange(len(QQ))), 0, len(QQ) - 1.0001); i = f.astype(int); w = f - i; sc = (1 - w) * SC[i] + w * SC[i + 1]; t = np.minimum(s / sc, 1) * (len(TT) - 1); j = np.minimum(t.astype(int), len(TT) - 2); u = t - j; g = lambda a: (1 - u) * TB[a, j] + u * TB[a, j + 1]; o = (1 - w) * g(i) + w * g(i + 1)
    if part and part > 1.09: o = np.where(s > .98, .5, o); sc = np.full(len(s), part)       # the page's fragile row
    elif part: sc = np.minimum(sc, part)
    return np.where(s < sc, o, 0.)
def zone(M, Rv, b, D):
    """outermost R (kpc) where the charge's own pull is D (km^2/s^2/kpc); 0 where it never gets there"""
    g = np.geomspace(.5, 3e4, 700); o = np.zeros(len(M)); f = lambda R, k: ML.G * np.maximum(ML.menc(M[k], Rv[k], R) - b[k], 0) / R ** 2 - D; last = np.full(len(M), -1); al = np.arange(len(M))
    for j, x in enumerate(g): last = np.where(f(np.full(len(M), x), al) > 0, j, last)
    k = np.flatnonzero((last >= 0) & (last < len(g) - 1)); lo, hi = g[last[k]], g[last[k] + 1]
    for _ in range(50): c = np.sqrt(lo * hi); p = f(c, k) > 0; lo, hi = np.where(p, c, lo), np.where(p, hi, c)
    o[k] = np.sqrt(lo * hi); o[last == len(g) - 1] = 1e9; return o
XI, LA, CH = 0.1786178958448091, -0.2123418310626054, -0.06626458266981849
def fall(T, foot=None, y0=None, scale=1., part=None, eta=.12, own=0, cap=0):
    """3.8 Gyr; y0 None: no push; 'never': a push that never ends. own: charge of a body beyond its own R is not pushed; cap: no more than 1/y0 times the ordinary mass is pushed (two other readings of the page)"""
    b1, b2 = 1.3 * 10 ** T["l1"], 1.3 * 10 ** T["l2"]; r, v = T["r"].copy(), T["v"].copy(); a0 = ML.A0[foot] if foot else 0; info = {}
    if y0 is not None:
        h1_, h2_ = ML.m6(b1, foot), ML.m6(b2, foot)
        if y0 != "never": D = y0 / (1 + y0) * a0; R1, R2 = scale * zone(T["M1"], T["Rv1"], b1, D), scale * zone(T["M2"], T["Rv2"], b2, D); RS = np.maximum(R1 + R2, 1e-9); Q_ = np.maximum(R1, R2) ** 2 / np.maximum(R1 ** 2 + R2 ** 2, 1e-18); info = dict(R1=R1, R2=R2, X=np.r_[np.maximum(ML.menc(T['M1'], T['Rv1'], R1) - b1, 0) / b1, np.maximum(ML.menc(T['M2'], T['Rv2'], R2) - b2, 0) / b2])
    def acc(r, k):
        d2 = (r * r).sum(1); d = np.sqrt(d2) + 1e-12; m1, m2 = np.maximum(ML.menc(T["M1"][k], T["Rv1"][k], d), b1[k]), np.maximum(ML.menc(T["M2"][k], T["Rv2"][k], d), b2[k]); p = m1 + m2
        if y0 is not None:
            c1, c2 = m1 - b1[k], m2 - b2[k]
            if own: c1, c2 = np.minimum(c1, info["X"][:len(b1)][k] * b1[k]), np.minimum(c2, info["X"][len(b1):][k] * b2[k])
            if cap: c1, c2 = np.minimum(c1, b1[k] / y0), np.minimum(c2, b2[k] / y0)
            h1, h2 = np.minimum(h1_[k], d * np.sqrt(a0 / (ML.G * np.maximum(c2, 1e6)))), np.minimum(h2_[k], d * np.sqrt(a0 / (ML.G * np.maximum(c1, 1e6)))); p = p - (1. if y0 == "never" else left(d / RS[k], Q_[k], part)) * (c1 * h2 / (1 + h2) + c2 * h1 / (1 + h1))
        q = ML.G * p / (d2 + EPS ** 2); return r * (LAM - q / d)[:, None], q, d
    nb = 190; H = T8 / nb * ML.GYR; al = np.arange(len(r)); steps = 0
    for _ in range(nb):
        _, q, d = acc(r, al); vv = np.sqrt((v * v).sum(1)); de = np.sqrt(d * d + EPS ** 2); lim = eta * np.minimum(de / (vv + 1e-9), np.sqrt(de / (np.abs(q) + 1e-12))); lev = np.clip(np.ceil(np.log2(np.maximum(H / lim, 1))), 0, 9).astype(int); lev = np.where(vv * H > d, np.maximum(lev, 5), lev)   # a pair that may pass close in this block gets at least 32 substeps
        for L in np.unique(lev):
            k = np.flatnonzero(lev == L); x, u, h = r[k], v[k], H / 2 ** L; steps += len(k) * 2 ** L
            for _ in range(2 ** L):
                x += XI * h * u; u += (1 - 2 * LA) * h / 2 * acc(x, k)[0]; x += CH * h * u; u += LA * h * acc(x, k)[0]; x += (1 - 2 * (CH + XI)) * h * u; u += LA * h * acc(x, k)[0]; x += CH * h * u; u += (1 - 2 * LA) * h / 2 * acc(x, k)[0]; x += XI * h * u
            r[k], v[k] = x, u
    return dict(T, r=r, v=v), info, steps / len(r)
wid = lambda q: np.array(ML.widths(ML.project(q, seed=5))[0][0])
if __name__ == "__main__":
    name, J = sys.argv[1], sys.argv[2:]; T = ML.truepairs(); z = np.load(os.path.join(EXT, "wgh1", "score.npz")); D = z["D"][0, 0]; pub = z["p"][:, 0, :, 0]; t0 = time.time(); T = {k: v.copy() if hasattr(v, "copy") else v for k, v in T.items()}
    P(f"Pairs, main row, {len(T['l1']):,} simulated pairs; ln A {A_:+.3f} +- {S_:.3f}; ln(DESI/simulated width) by ring {np.round(D[0], 3).tolist()} +- {np.round(D[1], 3).tolist()}"); N0 = score(D[0], D[1], np.zeros(4), A_, S_); P(f"score without slow fall {N0:.3f}"); out = {}
    q, _, n = fall(T); w0 = wid(q); P(f"no push: widths {np.round(w0, 2).tolist()} km/s, WGH1's stored {np.round(pub[0, 0], 2).tolist()}; {n:.0f} substeps a pair, {time.time() - t0:.0f} s")
    for j in J:
        a = j.split(":"); foot, y = a[0], a[1] if a[1] == "never" else float(a[1]); o = dict((k, float(v)) for k, v in (x.split("=") for x in a[2].split(","))) if len(a) > 2 else {}; q, inf, n = fall(T, foot, y, **o); w = wid(q); base = w0
        if "eta" in o: base = wid(fall(T, eta=o["eta"])[0])
        lp = np.log(w / base); s = score(D[0], D[1], lp, A_, S_); ex = math.sqrt(max(s * s - N0 * N0, 0)); out[j] = dict(score=s, excess=ex, lp=lp.tolist()); d0 = np.sqrt((T["r"] ** 2).sum(1)); d1 = np.sqrt((q["r"] ** 2).sum(1)); g = ""
        if inf: S = inf["R1"] + inf["R2"]; g = f"; R1 + R2 median {np.median(S):.0f} kpc (16 to 84 per cent {np.percentile(S, 16):.0f} to {np.percentile(S, 84):.0f}), bodies with no zone {np.mean(np.r_[inf['R1'], inf['R2']] == 0):.3f}, pairs inside a joined zone at start {np.mean(d0 < S):.2f}, at end {np.mean(d1 < S):.2f}; charge inside R over ordinary mass, median {np.median(inf['X']):.1f}, above 1/y0 in {np.mean(inf['X'] > 1 / y):.2f} of bodies"
        ref = f"; WGH1's stored widths give {np.round(np.log(pub[ML.FT.index(foot), 1] / pub[ML.FT.index(foot), 0]), 3).tolist()}" if y == "never" else ""
        P(f"{j}: ln width over no push {np.round(lp, 3).tolist()}{ref}; score {s:.2f}, EXCESS {ex:.2f}{g}; {time.time() - t0:.0f} s")
    P(END); json.dump(out, open(os.path.join(HERE, f"fcp1b_pairs_{name}.json"), "w"), indent=0); open(os.path.join(HERE, f"fcp1b_pairs_{name}.out"), "w").write("\n".join(LOG) + "\n")
