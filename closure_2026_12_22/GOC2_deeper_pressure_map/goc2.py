#!/usr/bin/env python3
"""GOC2 (FROZEN_CRITERIA.md 03c58b4b94, AMENDMENT_A1.md): is the gas share just outside light and medium clusters higher than inside? SPT-3G D1 pressure map.
    python3 goc2.py empty   -> work/empty.npz (ring means at places without regard to clusters; about 170 s)
    python3 goc2.py turned  -> work/turned.npz (the whole pattern of clusters turned to other sky, 10 times; about 170 s)
    python3 goc2.py models  -> work/models.npz (model pictures of every cluster through the same filter; the map is not read out; about 60 s)
    python3 goc2.py checks  -> goc2_checks.out (filter, mocks, null, power; no cluster is read)
    python3 goc2.py read    -> work/real.npz, moved.npz, halved.npz (the clusters; about 90 s)
    python3 goc2.py         -> goc2.out, goc2.json (fits, word, variations)"""
from goc2_lib import *; from multiprocessing import Pool; import json, time
C = catalogue(); IS = sample(C); OUT = []; T0 = time.time(); NW = 6; KE = 8; GR = (.5e14, 2.5e14); U = 1e-6                                    # the file holds y in units of 1e-6
def P(s=""): print(s, flush=True); OUT.append(s)
def start(prof=None): global F, BAD, PROF; F = Field(); BAD = bad_pixels(); PROF = prof
def fair(ra, de, th):
    """at least 90 % of the pixels of every ring count (tested on 24 directions x 3 radii per ring against the pixel list)"""
    f = np.arange(24) * 2 * np.pi / 24; r = np.concatenate([np.linspace(a, b, 5)[1:4] for a, b in zip(XE[:-1], XE[1:])])[:, None] * th / 60; d = de + r * np.sin(f); a = np.radians((ra + r * np.cos(f) / np.cos(np.radians(np.clip(d, -89, 89))) + 180) % 360 - 180); i = np.clip(np.searchsorted(-F.dec, -d), 0, len(F.dec) - 1); j = np.round((a - F.phi0[i]) / F.dphi[i]).astype(int); g = (j >= 0) & (j < F.len[i]) & (d < -40.6) & (d > -71.6); g[g] = np.asarray(BAD[(F.off[i] + j)[g]]) == 0; return min(g[3 * k:3 * k + 3].mean() for k in range(NB)) >= .9
def empties(n):
    """KE places for cluster n: same size, declination within 3 degrees, any azimuth, no regard to clusters"""
    i = IS[n]; rs = np.random.default_rng([20261222, 1, int(i)]); o = []; th = C["th"][i]
    for _ in range(400):
        if len(o) == KE: break
        r, d = rs.uniform(-52, 52), np.clip(C["de"][i] + rs.uniform(-3, 3), -70, -42)
        if fair(r, d, th): q = look(F, r, d, th, bad=BAD); o.append(np.concatenate([q[0][0], q[0][1], q[1][0].ravel(), [q[3], r, d]])) if q[2].min() >= .9 else None
    return np.array(o) if len(o) == KE else np.full((KE, 4 * NB + 3), np.nan)
def turned(n):
    """the whole pattern of clusters turned along right ascension by 5, 15 ... 95 degrees and wrapped inside the field: same declinations, same overlaps, other sky"""
    i = IS[n]; th = C["th"][i]; o = np.full((10, NB + 1), np.nan)
    for k in range(10):
        r = ((C["ra"][i] + 180) % 360 - 180 + 51 + 5 + 10 * k) % 102 - 51
        if fair(r, C["de"][i], th):
            q = look(F, r, C["de"][i], th, bad=BAD)
            if q[2].min() >= .9: o[k] = np.r_[q[0][0], q[3]]
    return o
def models(n):
    i = IS[n]; th = C["th"][i]
    if not fair(C["ra"][i], C["de"][i], th): return None
    q = look(F, C["ra"][i], C["de"][i], th, prof=smooth(PROF, SB2 / th), nbr=Neighbours(C["R5"][i] * (1 + C["z"][i]), C["DA"][i], C["z"][i]), bad=BAD, noy=True); return (q[2], q[4], q[5][0]) if q[2].min() >= .9 else None
def readone(a):
    """what = 0: at the cluster; 1: 1 to 3 degrees beside it; 2: at the cluster with y beyond R500 halved in the map"""
    n, what = a; i = IS[n]; r, d = C["ra"][i], C["de"][i]
    if what == 1:
        rs = np.random.default_rng([20261222, 2, int(i)]); r0, d0 = r, d
        for _ in range(60):
            t, s = rs.uniform(0, 2 * np.pi), rs.uniform(1, 3); d = d0 + s * math.sin(t); r = r0 + s * math.cos(t) / math.cos(math.radians(d))
            if fair(r, d, C["th"][i]): break
        else: return None
    q = look(F, r, d, C["th"][i], bad=BAD, fade=.5 if what == 2 else None); return q[0], q[1][0], q[3]
def means(): w = (C["A"][IS] * C["th"][IS]) ** 2 * ((C["M5"][IS] <= GR[1])); return float(np.average(C["M5"][IS], weights=w)), float(np.average(C["z"][IS], weights=w))
# ---------------------------------------------------------------- fits
NS8 = len(E8) - 1; SETI = {k: q * NS8 for q, k in enumerate(SETS)}; COMBO = {"adopted 0-.3-1-2-4": [[0, 1], [2], [3, 4], [5, 6]], "last shell 2-6": [[0, 1], [2], [3, 4], [5, 6, 7]], "five shells": [[0], [1], [2], [3, 4], [5, 6]]}
class Data:
    """stacks of a set of clusters: T ring means over P500 R500 (N, 15), X model pictures (N, 15, all profiles), w weights, x X-ray gas share inside R500, V expected covariance of each cluster's ring means (AMENDMENT_A1)"""
    def __init__(s, i, T, X, w, x, c5, V): s.i, s.T, s.X, s.w, s.x, s.c5, s.V = i, T, X, w, x, c5, V
    def take(s, g): return Data(s.i[g], s.T[g], s.X[g], s.w[g], s.x[g], s.c5, s.V[g])
GUESS = {True: (.41, .41, .76, .5), False: (.57, .57, .56, .35)}                                                                                               # shares used for the weights only: graded, heavy
def spread(i, X, which="own"):
    """covariance expected for each cluster's ring means: noise at its empty places on this map (8 at random, and 10 from the turned pattern for the adopted filter) and 40 % scatter of every gas shell"""
    e = np.load(os.path.join(WORK, "empty.npz")); t = np.load(os.path.join(WORK, "turned.npz")); pos = {int(a): k for k, a in enumerate(e["i"])}; ix = [pos[int(a)] for a in i]; E = e["r"][ix]; o = {"own": 0, "300-360": NB, "north-south": 2 * NB, "east-west": 3 * NB}[which]; L = [E[:, k, o:o + NB] for k in range(KE)] + ([t["r"][ix][:, k, :NB] for k in range(10)] if which == "own" else []); L = U * np.array(L) / C["A"][i][None, :, None]
    ok = np.isfinite(L[:, :, 0]); L = np.where(ok[..., None], L, 0); V = np.einsum("sij,sik->ijk", L, L) / ok.sum(0)[:, None, None]; B = design(X); a = np.array([GUESS[bool(m <= GR[1])] for m in C["M5"][i]]); return V + np.einsum("ijs,iks,is->ijk", B[..., :4], B[..., :4], (.4 * a) ** 2)
def weigh(V, w): v = (w / w.sum()) ** 2; return np.linalg.inv(np.einsum("i,ijk->jk", v, V))
def design(X, prof="base", shells="adopted 0-.3-1-2-4", rx=2.4): o = SETI[prof]; return np.stack([X[..., [o + q for q in c]].sum(-1) for c in COMBO[shells]] + [X[..., len(SETS) * NS8 + (0 if rx > 0 else 1)]], -1)     # (..., 15, shells + 1)
def solve2(d, Ci, X): F_ = np.einsum("...ri,rs,...sj->...ij", X, Ci, X); return np.linalg.solve(F_, np.einsum("...ri,rs,...s->...i", X, Ci, d)[..., None])[..., 0]
def fit2(D, n=1000, seed=7, prof="base", shells="adopted 0-.3-1-2-4", rx=2.4, r0=0, nonneg=False, eq=False, boot=None):
    """shares per shell, errors from resampled clusters; r0 = rings left out at the centre"""
    cf, m = SETS[prof].get("cf", 1.0), SETS[prof].get("m", 1.0); w = np.ones(len(D.w)) if eq else D.w; N = len(w); rng = np.random.default_rng(seed); K = rng.integers(N, size=(n, N)) if boot is None else boot; W = np.array([np.bincount(k, minlength=N) for k in K]) * w; W = W / W.sum(1)[:, None]; w1 = w / w.sum(); X = design(D.X, prof, shells, rx); X = X[:, r0:]; T = D.T[:, r0:]
    d, Xm = w1 @ T, np.tensordot(w1, X, 1); db, Xb = W @ T, np.tensordot(W, X, 1); Ci = weigh(D.V[:, r0:, r0:], w); a = solve2(d, Ci, Xm); ab = solve2(db, Ci, Xb)
    if nonneg:
        from scipy.optimize import nnls; L = np.linalg.cholesky(Ci).T; a = nnls(L @ Xm, L @ d)[0]; ab = np.array([nnls(L @ x, L @ t)[0] for x, t in zip(Xb, db)])
    c = COMBO[shells]; ed = np.array([E8[q[0]] for q in c] + [E8[c[-1][-1] + 1]], float); dm = np.diff(nfwm(ed, cf * D.c5)); nin = int(np.argmax(ed >= 1)); rd = lambda v: np.stack([(v[..., :nin] * dm[:nin]).sum(-1), v[..., nin], v[..., nin + 1], v[..., -1]], -1); r = d - Xm @ a
    q, b = rd(a), rd(ab); x, xb = w1 @ D.x / m, W @ D.x / m; return dict(q=q, b=b, x=x, xb=xb, S=q[1] - x, eS=(b[:, 1] - xb).std(), R=q[1] / x, Rb=b[:, 1] / xb, chi2=float(r @ Ci @ r), dof=len(d) - Xm.shape[1], N=N, neff=1 / (w1 ** 2).sum(), d=d, model=Xm @ a, e=db.std(0), K=K)
def rr(o, h): v = o["R"] / h["R"]; b = o["Rb"][: len(h["Rb"])] / h["Rb"][: len(o["Rb"])]; return v, b.std()
def tell(n, o, h=None):
    e = o["b"].std(0); t = f"  {n:34s} N {o['N']:4d}  s_in {o['q'][0]:.3f} +- {e[0]:.3f}  s_out {o['q'][1]:.3f} +- {e[1]:.3f}  s_far {o['q'][2]:+.2f} +- {e[2]:.2f}  X-ray {o['x']:.3f}  S {o['S']:+.3f} +- {o['eS']:.3f} ({o['S'] / o['eS']:+.1f} sigma)  R {o['R']:.2f} +- {o['Rb'].std():.2f}"
    if h is not None: v, ev = rr(o, h); t += f"  RR {v:.2f} +- {ev:.2f} ({(v - 1) / ev:+.1f} sigma)"
    P(t + f"  chi2 {o['chi2']:.1f}/{o['dof']}")
def word(o, h): v, e = rr(o, h); s = o["S"] / o["eS"]; return "SHORT ONLY INSIDE" if s >= 3 and (v - 1) / e >= 2 else "SHORT OUTSIDE TOO" if s < 2 and o["q"][1] <= .76 - 2 * o["b"][:, 1].std() else "UNDECIDED"
def base(flt=0):
    """models of the clusters kept: (index, X (N, 15, T) through filter flt, H (N, 2 halves, 15, T) through the own filter, mean mass, mean z); the neighbours' term is put over P500 R500 like the map"""
    m = np.load(os.path.join(WORK, "models.npz")); i = m["i"]; A = C["A"][i]; X = np.array(m["X"][:, flt], float); H = np.array(m["H"], float); k = len(SETS) * NS8; X[..., k:] /= A[:, None, None]; H[..., k:] /= A[:, None, None, None]; return i, X, H, float(m["M0"]), float(m["z0"])
# ---------------------------------------------------------------- mocks on this map's empty sky
def mocks(M, V, E, i, c5, ins, out, far, nb, n, seed):
    """n mock stacks: planted shares, 40 % scatter from cluster to cluster, noise of an empty place of the same size and declination with a random sign"""
    r = []; rng = np.random.default_rng(seed); A = C["A"][i]; th = C["th"][i]; B = design(M); truth = np.array([ins, ins, out, far, nb])
    for _ in range(n):
        k = rng.integers(KE, size=len(i)); s = rng.choice([-1.0, 1.0], len(i)); e = E[np.arange(len(i)), k]; T = (B[..., :4] @ truth[:4]) * rng.lognormal(-.08, .4, len(i))[:, None] + B[..., 4] * nb + (U * s / A)[:, None] * e[:, :NB]; o = fit2(Data(i, T, M, (A * th / e[:, 4 * NB]) ** 2, np.full(len(i), ins), c5, V), n=200, seed=int(rng.integers(1 << 30))); r.append((o["q"][0], o["q"][1], o["q"][2], o["S"], o["eS"], o["R"], o["Rb"].std(), o["chi2"]))
    return np.array(r)
# ---------------------------------------------------------------- the clusters
def real(kind="real", flt=0, half=None):
    """stack of the clusters kept, from work/<kind>.npz; flt 1 = the narrower own filter; half 0 / 1 = north-south / east-west halves of the rings"""
    i, X, H, M0, z0 = base(flt); z = np.load(os.path.join(WORK, kind + ".npz")); assert (z["i"] == i).all(); ok = np.isfinite(z["rms"]); T = U * (z["y"][:, flt] if half is None else z["h"][:, half]) / C["A"][i][:, None]; return Data(i, T, X if half is None else H[:, half], np.where(ok, (C["A"][i] * C["th"][i] / z["rms"]) ** 2, 0), C["Mg"][i] / C["M5"][i] / CB, c500(M0, z0), spread(i, X if half is None else H[:, half], ("own", "300-360")[flt] if half is None else ("north-south", "east-west")[half])).take(ok)
def tame(D):
    """GOC1's rule: ring means within 5 robust standard deviations of the stack, in every ring"""
    A = C["A"][D.i]; mu = (D.w[:, None] * D.T).sum(0) / D.w.sum(); r = A[:, None] * (D.T - mu) * (np.sqrt(D.w) / A)[:, None]; r -= np.median(r, 0); return (np.abs(r) < 5 * 1.4826 * np.median(np.abs(r), 0)).all(1)
def without5(D):
    """leaves out the 5 clusters whose removal lowers S most"""
    Ci = weigh(D.V, D.w); w = D.w; X = design(D.X); W = w.sum() - w; d = (w @ D.T - w[:, None] * D.T) / W[:, None]; Xm = (np.tensordot(w, X, 1) - w[:, None, None] * X) / W[:, None, None]; a = solve2(d, Ci, Xm); x = (w @ D.x - w * D.x) / W; S = a[:, 2] - x; k = np.argsort(S)[:5]; g = np.ones(len(w), bool); g[k] = False; return g, C["name"][D.i[k]]
def ratio(o): return o["q"][0] / o["x"], (o["b"][:, 0] / o["xb"])
def full(o, lab):
    """baryons inside 2 R500 over a full cosmic share: X-ray gas and stars inside, weighed gas and 0.012 / 0.156 of stars in the shell"""
    m2 = nfwm(2.0, c500(*means())); f = lambda x, so: (x * (1 + FSTAR[lab]) + (so + .012 / CB) * (m2 - 1)) / m2; return f(o["x"], o["q"][1]), f(o["xb"], o["b"][:, 1]).std()
if __name__ == "__main__":
    st = sys.argv[1] if len(sys.argv) > 1 else "fit"; M0, z0 = means()
    if st == "empty":
        with Pool(NW, start) as p: r = np.array(p.map(empties, np.argsort(-C["th"][IS]), chunksize=1))
        o = np.empty_like(r); o[np.argsort(-C["th"][IS])] = r; np.savez(os.path.join(WORK, "empty.npz"), i=IS, r=o); print(f"{np.isfinite(o[:, 0, 0]).sum()} of {len(IS)} sizes with {KE} places, {time.time() - T0:.0f} s")
    elif st == "turned":
        od = np.argsort(-C["th"][IS])
        with Pool(NW, start) as p: r = np.array(p.map(turned, od, chunksize=1))
        o = np.empty_like(r); o[od] = r; np.savez(os.path.join(WORK, "turned.npz"), i=IS, r=o); print(f"places kept per turn {np.isfinite(o[:, :, 0]).sum(0)}, {time.time() - T0:.0f} s")
    elif st == "models":
        od = np.argsort(-C["th"][IS])
        with Pool(NW, start, (allsets(c500(M0, z0)),)) as p: r = p.map(models, od, chunksize=1)
        k = [(n, x) for n, x in zip(od, r) if x is not None]; k.sort(key=lambda t: t[0]); np.savez(os.path.join(WORK, "models.npz"), i=IS[[n for n, _ in k]], good=np.array([x[0] for _, x in k]), X=np.array([x[1] for _, x in k], "f4"), H=np.array([x[2] for _, x in k], "f4"), M0=M0, z0=z0); print(f"{len(k)} of {len(IS)} clusters have 90 % good pixels in every ring; light {sum(C['M5'][IS[n]] < 1.5e14 for n, _ in k)}, medium {sum(1.5e14 <= C['M5'][IS[n]] <= 2.5e14 for n, _ in k)}, heavy {sum(C['M5'][IS[n]] > 2.5e14 for n, _ in k)}; {time.time() - T0:.0f} s")
    elif st == "checks":
        i, X, H, M0, z0 = base(); c5 = c500(M0, z0); e = np.load(os.path.join(WORK, "empty.npz")); pos = {int(a): k for k, a in enumerate(e["i"])}; E = e["r"][[pos[int(a)] for a in i]]; g = C["M5"][i] <= GR[1]; hv = ~g; V = spread(i, X)
        P(f"{g.sum()} graded clusters (light {(C['M5'][i] < 1.5e14).sum()}, medium {g.sum() - (C['M5'][i] < 1.5e14).sum()}) and {hv.sum()} heavy ones have 90 % good pixels in every ring; {(g & (C['de'][i] <= -61)).sum()} graded ones lie south of Dec -61. Concentration {c5:.2f} at M500 {M0:.2e}, z {z0:.3f}")
        P(f"Pixel scatter of the filtered map at empty places: {1e0 * np.nanmedian(E[:, :, 4 * NB]):.2f}e-6 (ACT map 5e-6)")
        P("Empty places, no regard to clusters: shares read at them (8 sets, weights as for the clusters)")
        for n_, m_ in (("graded", g), ("heavy", hv)):
            o = [fit2(Data(i[m_], U * E[m_, k, :NB] / C["A"][i[m_]][:, None], X[m_], (C["A"][i[m_]] * C["th"][i[m_]] / E[m_, k, 4 * NB]) ** 2, np.zeros(m_.sum()) + 1e-9, c5, V[m_]), n=300) for k in range(KE)]; q = np.array([x["q"] for x in o]); b = np.median([x["b"].std(0) for x in o], axis=0); P(f"  {n_:7s} mean of 8: s_in {q[:, 0].mean():+.3f} +- {q[:, 0].std(ddof=1) / 8 ** .5:.3f}, s_out {q[:, 1].mean():+.3f} +- {q[:, 1].std(ddof=1) / 8 ** .5:.3f}, s_far {q[:, 2].mean():+.3f} +- {q[:, 2].std(ddof=1) / 8 ** .5:.3f}; scatter {q[:, 0].std(ddof=1):.3f}, {q[:, 1].std(ddof=1):.3f}, {q[:, 2].std(ddof=1):.3f}, quoted {b[0]:.3f}, {b[1]:.3f}, {b[2]:.3f}; largest s_out in its own error {max(abs(x['q'][1] / x['b'][:, 1].std()) for x in o):.1f}")
        P("Mocks: planted shares come back (200 each); power for S"); R = {}
        for n_, m_, a in (("graded, lost gas", g, (.41, .76, .5)), ("graded, never had it", g, (.41, .41, .41)), ("graded, the law's own pull", g, (.41, .30, .30)), ("heavy", hv, (.57, .56, .35))):
            r = R[n_] = mocks(X[m_], V[m_], E[m_], i[m_], c5, *a, .0024, 200, 11); P(f"  {n_:27s} planted {a[0]:.2f}, {a[1]:.2f}, {a[2]:.2f}: median s_in {np.median(r[:, 0]):.3f}, s_out {np.median(r[:, 1]):.3f}, s_far {np.median(r[:, 2]):.2f}; s_out scatter {r[:, 1].std():.3f}, quoted {np.median(r[:, 4]):.3f}; S {r[:, 3].mean():+.3f} = {r[:, 3].mean() / r[:, 3].std():.1f} sigma; at 3 sigma or more in {100 * (r[:, 3] / r[:, 4] >= 3).mean():.0f} %, below 2 in {100 * (r[:, 3] / r[:, 4] < 2).mean():.0f} %; chi2 {r[:, 7].mean():.1f}/10; within 0.05: {'PASS' if abs(np.median(r[:, 0]) - a[0]) < .05 and abs(np.median(r[:, 1]) - a[1]) < .05 else 'FAIL'}")
        h = mocks(X[hv], V[hv], E[hv], i[hv], c5, .57, .56, .35, .0024, 200, 12); P("What the word rule would say (200 mocks each, graded and heavy drawn together; RR = rise of the graded sample over that of the heavy clusters)")
        for n_, a, ex in (("lost gas", (.41, .76, .5), 1.0), ("never had it", (.41, .41, .41), 1.0), ("the law's own pull", (.41, .30, .30), 1.0), ("lost gas, errors 1.5 x larger", (.41, .76, .5), 1.5)):
            r = mocks(X[g], V[g], E[g], i[g], c5, *a, .0024, 200, 13); q = (r[:, 5] / r[:, 5].mean() - 1) * (ex - 1) * r[:, 5].mean(); R_ = r[:, 5] + q; S_ = r[:, 3] + (r[:, 3] - r[:, 3].mean()) * (ex - 1); so = r[:, 1] + (r[:, 1] - r[:, 1].mean()) * (ex - 1); Rh = h[:, 5] + (h[:, 5] - h[:, 5].mean()) * (ex - 1); v = R_ / Rh; ev = ex * np.hypot(r[:, 6] / Rh, h[:, 6] * R_ / Rh ** 2); z1 = S_ / (ex * r[:, 4]); A_ = (z1 >= 3) & ((v - 1) / ev >= 2); B_ = ~A_ & (z1 < 2) & (so <= .76 - 2 * ex * r[:, 4]); P(f"  {n_:32s} S {z1.mean():+.1f} sigma, RR {np.median(v):.2f} ({np.median((v - 1) / ev):+.1f} sigma): SHORT ONLY INSIDE {100 * A_.mean():.0f} %, UNDECIDED {100 * (~A_ & ~B_).mean():.0f} %, SHORT OUTSIDE TOO {100 * B_.mean():.0f} %")
        f = os.path.join(WORK, "turned.npz")
        if os.path.exists(f):
            t = np.load(f); Tn = t["r"][[pos[int(a)] for a in i]]; P("The whole pattern of clusters turned to other sky, 10 times (same declinations and overlaps): shares read there")
            far = []
            for n_, m_ in (("graded", g), ("heavy", hv)):
                o = []
                for k in range(10): u = m_ & np.isfinite(Tn[:, k, 0]); o.append(fit2(Data(i[u], U * Tn[u, k, :NB] / C["A"][i[u]][:, None], X[u], (C["A"][i[u]] * C["th"][i[u]] / Tn[u, k, NB]) ** 2, np.zeros(u.sum()) + 1e-9, c5, V[u]), n=300))
                q = np.array([x["q"] for x in o]); b = np.array([x["b"].std(0) for x in o]); z = q / b; P(f"  {n_:7s} places per turn {min(x['N'] for x in o)} to {max(x['N'] for x in o)}; mean s_in {q[:, 0].mean():+.3f} +- {q[:, 0].std(ddof=1) / 10 ** .5:.3f}, s_out {q[:, 1].mean():+.3f} +- {q[:, 1].std(ddof=1) / 10 ** .5:.3f}, s_far {q[:, 2].mean():+.3f} +- {q[:, 2].std(ddof=1) / 10 ** .5:.3f}; scatter over quoted error: {z[:, 0].std(ddof=1):.2f}, {z[:, 1].std(ddof=1):.2f}, {z[:, 2].std(ddof=1):.2f}"); far += [abs(q[:, c].mean() / (q[:, c].std(ddof=1) / 10 ** .5)) for c in (0, 1)]
            P(f"3. Empty places: s_in and s_out within 3 sigma of 0 (largest {max(far):.1f}): {'PASS' if max(far) < 3 else 'FAIL'}")
        P(f"   [{time.time() - T0:.0f} s]"); open(os.path.join(HERE, "goc2_checks.out"), "w").write("\n".join(OUT) + "\n")
    elif st == "read":
        i = np.load(os.path.join(WORK, "models.npz"))["i"]; pos = {int(a): k for k, a in enumerate(IS)}; od = np.argsort(-C["th"][i])
        for what, name in ((0, "real"), (1, "moved"), (2, "halved")):
            with Pool(NW, start) as p: r = p.map(readone, [(pos[int(i[k])], what) for k in od], chunksize=1)
            y, h, rms = np.full((len(i), 2, NB), np.nan), np.full((len(i), 2, NB), np.nan), np.full(len(i), np.nan)
            for k, q in zip(od, r):
                if q is not None: y[k], h[k], rms[k] = q
            np.savez(os.path.join(WORK, name + ".npz"), i=i, y=y, h=h, rms=rms); print(f"{name}: {np.isfinite(rms).sum()} of {len(i)}, {time.time() - T0:.0f} s", flush=True)
    else:
        J = {}; D = real(); gm = lambda d: C["M5"][d.i] <= GR[1]; G, V = D.take(gm(D)), D.take(~gm(D)); P(f"SPT-3G D1 map, own filter m 230 to 290. Graded: M500 0.5 to 2.5e14, {len(G.w)} clusters; heavy: {len(V.w)}. Shares are in units of 0.156 of all mass. Concentration {D.c5:.2f}")
        go, ho = fit2(G), fit2(V); W0 = word(go, ho); tell("graded", go, ho); tell("heavy", ho); v, ev = rr(go, ho); P(f"  clusters that count (N eff): graded {go['neff']:.0f}, heavy {ho['neff']:.0f}"); P(f"  S of the graded sample less S of the heavy clusters: {go['S'] - ho['S']:+.3f} +- {math.hypot(go['eS'], ho['eS']):.3f} ({(go['S'] - ho['S']) / math.hypot(go['eS'], ho['eS']):+.1f} sigma; no word)"); P(f"WORD BEFORE LABELS: {W0}"); P("Ring means x 1000 over P500 R500, graded, data +- error | model"); P("  " + " ".join(f"{1e3 * a:+6.1f}" for a in go["d"])); P("  " + " ".join(f"{1e3 * a:6.1f}" for a in go["e"])); P("  " + " ".join(f"{1e3 * a:+6.1f}" for a in go["model"]))
        P(); P("Variations (the word may not change)"); V1 = {}
        def var(name, g, h, **k): a, b = fit2(g, **k), fit2(h, **k); V1[name] = word(a, b); tell(f"{name} [{V1[name]}]"[:60], a, b); J[name] = dict(s_out=a["q"][1], e=a["b"][:, 1].std(), S=a["S"], eS=a["eS"], RR=rr(a, b)[0], eRR=rr(a, b)[1], word=V1[name])
        var("no share below zero", G, V, nonneg=True); var("rings inside 0.5 R500 left out", G, V, r0=2); D1 = real(flt=1); var("own filter 300 to 360", D1.take(gm(D1)), D1.take(~gm(D1)))
        for k in ("c x 0.7", "c x 1.4", "mass 0.75", "mass 1.1", "turbulence"): var(k, G, V, prof=k)
        var("neighbours all the way in", G, V, rx=0); var("last shell 2 to 6", G, V, shells="last shell 2-6"); var("equal weights", G, V, eq=True)
        for nme, f in (("CTS500 above 50", lambda d: C["cts"][d.i] > 50), ("PCONT below 0.02", lambda d: C["pc"][d.i] < .02), ("more than 5 sigma off removed", tame)): var(nme, G.take(f(G)), V.take(f(V)))
        k5, nm = without5(G); var("without the 5 that raise S most", G.take(k5), V); P(f"    left out: {', '.join(nm)}"); FR = [k for k, x in V1.items() if x != W0]; P(f"Changes the word: {', '.join(FR) if FR else 'none'}")
        P(); P("Printed, no word"); LT = G.take(C["M5"][G.i] < 1.5e14); MD = G.take(C["M5"][G.i] >= 1.5e14); SO = G.take(C["de"][G.i] <= -61); NO = G.take(C["de"][G.i] > -61); sub_ = {}
        for nme, d in (("light, below 1.5e14", LT), ("medium, 1.5 to 2.5e14", MD), ("graded, south of Dec -61 (new)", SO), ("graded, north of it", NO)): sub_[nme] = o = fit2(d); tell(nme, o, ho); J[nme] = dict(s_out=o["q"][1], e=o["b"][:, 1].std(), S=o["S"], eS=o["eS"])
        e1 = go["b"][:, 1].std(); so = go["q"][1]; P(f"  s_out {so:.3f} +- {e1:.3f}: against 0.30 (B, the law's own pull) {(so - .3) / e1:+.1f} sigma; against 0.92 (full share, thermal part) {(so - .92) / math.hypot(e1, .24 * .92):+.1f} sigma with a 24 % mass-scale error, {(so - .92) / e1:+.1f} without; against GOC1's 0.76 +- 0.08 {(so - .76) / math.hypot(e1, .08):+.1f} sigma")
        rh, bh = ratio(ho)
        for nme, o in (("graded", go), ("light", sub_["light, below 1.5e14"]), ("medium", sub_["medium, 1.5 to 2.5e14"])): a, b = ratio(o); P(f"  gas weighed inside R500 over X-ray gas, {nme} {a:.2f} +- {b.std():.2f}, heavy {rh:.2f} +- {bh.std():.2f}, ratio {a / rh:.2f} +- {(b / bh).std():.2f} (C needs 1.38: {(a / rh - 1.38) / (b / bh).std():+.1f} sigma)")
        for nme, o in (("light", sub_["light, below 1.5e14"]), ("middle", sub_["medium, 1.5 to 2.5e14"]), ("heavy", ho)): a, b = full(o, nme); P(f"  baryons inside 2 R500 over a full share, {nme}: {a:.2f} +- {b:.2f} (thermal floor; above 1 by {(a - 1) / b:+.1f} sigma)")
        P(); P("Checks"); hN, hE = real(half=0), real(half=1); a, b = fit2(hN.take(gm(hN))), fit2(hE.take(gm(hE))); dd = (a["b"][:, 1] - b["b"][:, 1]).std(); P(f"  5. s_out from north-south halves {a['q'][1]:.3f} +- {a['b'][:, 1].std():.3f}, east-west halves {b['q'][1]:.3f} +- {b['b'][:, 1].std():.3f}: apart by {abs(a['q'][1] - b['q'][1]) / dd:.1f} sigma: {'PASS' if abs(a['q'][1] - b['q'][1]) < 2 * dd else 'FAIL'}")
        m = real("halved"); a, b = fit2(m.take(gm(m))), fit2(m.take(~gm(m))); w1 = word(a, b); P(f"  6. y beyond R500 halved in the map: s_out {a['q'][1]:.3f}, S {a['S']:+.3f} ({a['S'] / a['eS']:+.1f} sigma), {w1}: {'bites' if w1 != 'SHORT ONLY INSIDE' else 'DOES NOT BITE'}")
        m = real("moved"); g_ = gm(m)
        for nme, q in (("graded", g_), ("heavy", ~g_)): a = fit2(m.take(q)); e = a["b"].std(0); P(f"     moved by 1 to 3 degrees, {nme}: s_in {a['q'][0]:+.3f} +- {e[0]:.3f}, s_out {a['q'][1]:+.3f} +- {e[1]:.3f}: {'nothing, as it must' if abs(a['q'][0]) < 3 * e[0] and abs(a['q'][1]) < 3 * e[1] else 'SOMETHING: FAIL'}")
        P(); P(f"WORD: {W0}{' [FRAGILE]' if FR else ''}   ([DISPUTED] is decided by the blind program)   [{time.time() - T0:.0f} s]")
        J.update(word=W0, fragile=FR, graded=dict(s_in=go["q"][0], s_out=so, e_out=e1, s_far=go["q"][2], X=go["x"], S=go["S"], eS=go["eS"], R=go["R"], RR=v, eRR=ev, N=go["N"]), heavy=dict(s_in=ho["q"][0], s_out=ho["q"][1], e_out=ho["b"][:, 1].std(), X=ho["x"], S=ho["S"], eS=ho["eS"], R=ho["R"], N=ho["N"])); json.dump(J, open(os.path.join(HERE, "goc2.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "goc2.out"), "w").write("\n".join(OUT) + "\n")
