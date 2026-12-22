#!/usr/bin/env python3
"""GOC2, AMENDMENT_A2.md (after the word was read; changes no word): the same filter, ring weights and fit on the ACT map, and both telescopes together.
    python3 goc2_both.py act    -> work/act_clusters.npz (ring means and model pictures of GOC1's clusters; a few minutes)
    python3 goc2_both.py empty  -> work/act_empty.npz (4 empty places per cluster; a few minutes)
    python3 goc2_both.py plain  -> work/act_plain.npz (GOC1's border cut and its empty places, no filter; about 30 s)
    python3 goc2_both.py dust   -> work/act_dust.npz (the clusters on ACT's dust-cleaned map)
    python3 goc2_both.py sets   -> work/act_sets.npz (model pictures for other concentrations, masses and turbulence; many minutes)
    python3 goc2_both.py        -> goc2_both.out, goc2_both.json"""
import sys; STAGE = sys.argv[1] if len(sys.argv) > 1 else "fit"; sys.argv = [sys.argv[0], "none"]
from goc2 import *; import goc2_lib as L2; import goc1_edge as G1; from scipy import fft; from scipy.interpolate import CubicSpline; from scipy.spatial import cKDTree
OUT = []; T0 = time.time(); NRA = 8041; NWA = 5; KA_ = 4; FAR = 90.0
def P(s=""): print(s, flush=True); OUT.append(s)
import goc2; goc2.P = P                                                                      # tell() prints through this P, so that its lines are saved too
class Ystrip:
    """y of one stretch of one ring in 1e-6, azimuth growing, straight from the map on disk"""
    def __init__(s, m="ComptonY"): s.a = np.memmap(os.path.join(ACT, f"south_{m}.f32be"), ">f4", "r", shape=(3239, NX)); s.b = np.memmap(os.path.join(ACT, f"strip_{m}.f32be"), ">f4", "r", shape=(4802, NX))
    def row(s, r): return s.a[r] if r < 3239 else s.b[r - 3239]
    def __getitem__(s, q): r, j, n = NRA - 1 - q.start // NX, q.start % NX, q.stop - q.start; return np.nan_to_num(np.asarray(s.row(r)[NX - j - n:NX - j], "f8")[::-1]) * 1e6
class Bstrip:
    """1 where a pixel lies within 90 arcmin of a blank area (8 arcmin cells)"""
    def __init__(s, m): s.m = m
    def __getitem__(s, q): r, j, n = NRA - 1 - q.start // NX, q.start % NX, q.stop - q.start; return s.m[min(r // 16, len(s.m) - 1)][(NX - 1 - np.arange(j, j + n)) // 16]
class ActSky(L2.Field):
    def __init__(s, am, m): s.n = np.full(NRA, NX); s.dec = (np.arange(NRA)[::-1] - 7559.5) / 120; s.phi0 = np.full(NRA, math.radians(-21599 / 120)); s.dphi = np.full(NRA, math.radians(1 / 120)); s.off = np.arange(NRA) * NX; s.len = np.full(NRA, NX); s.sd, s.cd = np.sin(np.radians(s.dec)), np.cos(np.radians(s.dec)); s.am = am; s.y = Ystrip(); s.bad = Bstrip(m)
DUST = "ComptonY_deproj_cib_1.0_10.7"
def rowsft(a):
    y = Ystrip(*a[2:]); r = np.arange(a[0], a[1]); d = np.array([y[k * NX:(k + 1) * NX] for k in r], "f4"); return fft.rfft(d, axis=1)[:, :MM + 1] / NX * np.exp(-1j * np.arange(MM + 1) * math.radians(-21599 / 120))
def setup():
    """Fourier coefficients of every row, border mask, GOC1's border cut"""
    f = os.path.join(WORK, "act_sky.npz")
    if not os.path.exists(f):
        with Pool(NWA) as p: S, ra, de = G1.tree(p); am = np.concatenate(p.map(rowsft, [(k, min(k + 200, NRA)) for k in range(0, NRA, 200)]))
        bl = S < 1e-7; ii, jj = np.where(bl); BP = G1.xyz(ra[jj], de[ii]); g = np.stack(np.meshgrid(ra, de)); near = cKDTree(G1.xyz(g[0], g[1])[~bl].reshape(-1, 3)); BP = BP[near.query(BP)[0] < math.radians(.4)]; d = 2 * np.degrees(np.arcsin(np.clip(cKDTree(BP).query(G1.xyz(g[0], g[1]).reshape(-1, 3))[0] / 2, 0, 1))) * 60; np.savez(f, am=am.astype("c16"), m=((d.reshape(bl.shape) < FAR) | bl).astype("u1"), BP=BP)
    return np.load(f)
def begin(prof=None): global F, PR; z = np.load(os.path.join(WORK, "act_sky.npz")); F = ActSky(z["am"], z["m"]); PR = prof; G1.initw(z["BP"])
def clear(ra, de, th): r = (ra + 180) % 360 - 180; return (180 - abs(r)) * math.cos(math.radians(de)) * 60 > 8 * th + 1 and G1.good(ra, de, th)
def onecl(i):
    th = C["th"][i]
    if not clear(C["ra"][i], C["de"][i], th): return None
    q = look(F, C["ra"][i], C["de"][i], th, prof=smooth(PR, SB / th), nbr=Neighbours(C["R5"][i] * (1 + C["z"][i]), C["DA"][i], C["z"][i]), bad=F.bad); return (q[0][0], q[4][0], q[3]) if q[2].min() >= .9 else None
def begind(): begin(); F.y = Ystrip(DUST); F.am = np.load(os.path.join(WORK, "act_sky_dust.npz"))["am"]
def onedust(i): q = quick(C["ra"][i], C["de"][i], C["th"][i]); return q[0], q[2]
def onesets(i): th = C["th"][i]; return look(F, C["ra"][i], C["de"][i], th, prof=smooth(PR, SB / th), bad=F.bad, noy=True)[4][0]
_m291 = np.arange(291); _g0 = L2.GL[:291, 0]
def quick(ra, de, th):
    """ring means through the adopted filter only, map alone: what the filter takes off is smooth along a ring, so it is worked out every 0.05 degrees and joined by a cubic spline (against look(): below 1e-4 of the noise)"""
    s, n, t = np.zeros(NB), np.zeros(NB), np.zeros(NB); s2 = s1 = s0 = 0.0
    for i, j0, f, d, dy, p0 in F.rows(ra, de, 8 * th):
        k = np.minimum(np.searchsorted(XE, d / th, side="right") - 1, NB - 1); q = slice(F.off[i] + j0, F.off[i] + j0 + len(f)); y = F.y[q]; g = (y != 0) & (F.bad[q] == 0); short = len(f) < 13; fg = f if short else np.linspace(f[0], f[-1], max(12, int((f[-1] - f[0]) / math.radians(.05)) + 2)); E = np.empty((len(fg), 291), complex); E[:, 0] = 1; E[:, 1:] = np.exp(1j * fg)[:, None]; E = np.multiply.accumulate(E, axis=1); c = (E @ (_g0 * F.am[i][:291] * np.exp(1j * _m291 * p0))).real; yf = y - (c if short else CubicSpline(fg, c)(f))
        t += np.bincount(k, minlength=NB); n += np.bincount(k[g], minlength=NB); s += np.bincount(k[g], yf[g], NB); o = g & (k >= 11); s0 += o.sum(); s1 += yf[o].sum(); s2 += (yf[o] ** 2).sum()
    return s / np.maximum(n, 1), n / np.maximum(t, 1), math.sqrt(max(s2 / s0 - (s1 / s0) ** 2, 0)) if s0 > 50 else np.nan
def oneem(i):
    rs = np.random.default_rng([20261222, 3, int(i)]); th = C["th"][i]; o = []
    for _ in range(400):
        if len(o) == KA_: break
        r, d = rs.uniform(-179, 179), float(np.clip(C["de"][i] + rs.uniform(-3, 3), -61, 3))
        if clear(r, d, th):
            q = quick(r, d, th)
            if q[1].min() >= .9: o.append(np.r_[q[0], q[2]])
    return np.array(o) if len(o) == KA_ else np.full((KA_, NB + 1), np.nan)
def actdata():
    """the ACT clusters in the frozen mass range (M500 above 0.5e14; GOC1's selection has no lower limit)"""
    z, e = dict(np.load(os.path.join(WORK, "act_clusters.npz"))), np.load(os.path.join(WORK, "act_empty.npz")); g = C["M5"][z["i"]] > GR[0]; z = {k: v[g] for k, v in z.items()}; i = z["i"]; A = C["A"][i]; pos = {int(a): k for k, a in enumerate(e["i"])}; E = e["r"][[pos[int(a)] for a in i]]; X = np.full((len(i), NB, len(SETS) * NS8 + 2), np.nan); X[..., :NS8] = z["X"][..., :NS8]; X[..., -2:] = z["X"][..., -2:] / A[:, None, None]
    f = os.path.join(WORK, "act_sets.npz")
    if os.path.exists(f):
        s_ = np.load(f); at = {int(a): k for k, a in enumerate(s_["i"])}
        for k, a in enumerate(i):
            if int(a) in at and s_["done"][at[int(a)]]: assert np.allclose(X[k, :, :NS8], s_["X"][at[int(a)]][:, :NS8], atol=1e-5); X[k, :, NS8:len(SETS) * NS8] = s_["X"][at[int(a)]][:, NS8:]
    ok = np.isfinite(E[:, 0, 0]); T = U * np.where(ok[:, None, None], E[..., :NB], 0) / A[:, None, None]; V = np.einsum("isj,isk->ijk", T, T) / KA_; V[~ok] = V[ok].mean(0); B = design(X); a = np.array([GUESS[bool(m <= GR[1])] for m in C["M5"][i]]); V += np.einsum("ijs,iks,is->ijk", B[..., :4], B[..., :4], (.4 * a) ** 2)
    c5 = c500(*means()); D = Data(i, U * z["y"] / A[:, None], X, (A * C["th"][i] / z["rms"]) ** 2, C["Mg"][i] / C["M5"][i] / CB, c5, V); em = [Data(i[ok], T[ok, k], X[ok], (A * C["th"][i] / E[:, k, NB])[ok] ** 2, np.full(ok.sum(), 1e-9), c5, V[ok]) for k in range(KA_)]; return D, em
def joint(a, b):
    """two fits without a common cluster, by inverse variance of s_out; resamplings joined in the same way"""
    w = np.array([1 / o["b"][:, 1].var() for o in (a, b)]); w /= w.sum(); f = lambda k: w[0] * a[k] + w[1] * b[k]; o = dict(q=f("q"), b=f("b"), x=f("x"), xb=f("xb"), N=a["N"] + b["N"], chi2=a["chi2"] + b["chi2"], dof=a["dof"] + b["dof"]); o["S"] = o["q"][1] - o["x"]; o["eS"] = (o["b"][:, 1] - o["xb"]).std(); o["R"] = o["q"][1] / o["x"]; o["Rb"] = o["b"][:, 1] / o["xb"]; return o
SHELLS["goc2"] = [0, .3, 1, 2, 4]
def plainfit(S, R_, lev, free, seed=7, n=1000):
    """GOC1's stack without the filter: zero level taken off, or free; ring weights from its empty places"""
    A = C["A"][S.i]; D = Stack(C, S.i, S.T - (0 if free else lev) / A[:, None], S.w); c5 = c500(*means()); w = S.w / S.w.sum(); j = np.array([R_["pos"].get(int(i), -1) for i in S.i]); g = j >= 0; t = (R_["y"][j[g]] - lev) / A[g][:, None]; Cn = np.einsum("i,ij,ik->jk", w[g] ** 2, t, t) / w[g].sum() ** 2 * 1.0; kw = dict(shells="goc2", c5=c5); m = slice(None) if free else slice(0, -1); X = D.design(**kw)[m]; a_ = GUESS[bool(S.M <= GR[1])]; Cs = sum((.4 * a_[q]) ** 2 * np.outer(X[q], X[q]) for q in range(4)) * (w ** 2).sum(); Ci = np.linalg.inv(Cn + Cs); rs = np.random.default_rng(seed); K = [rs.integers(len(w), size=len(w)) for _ in range(n)]; dm = np.diff(nfwm(np.array(SHELLS["goc2"], float), c5)); rd = lambda a: np.array([(a[:2] * dm[:2]).sum(), a[2], a[3], a[4]]); a, x2 = solve(D.mean(), Ci, X); q = rd(a); b = np.array([rd(solve(D.mean(k), Ci, D.design(k, **kw)[m])[0]) for k in K]); x = float(w @ S.fx) / CB; xb = np.array([(S.w[k] @ S.fx[k]) / S.w[k].sum() for k in K]) / CB; return dict(q=q, b=b, x=x, xb=xb, S=q[1] - x, eS=(b[:, 1] - xb).std(), R=q[1] / x, Rb=b[:, 1] / xb, chi2=x2, dof=NB - len(a), N=len(w))
if __name__ == "__main__":
    IA = select(C); z = setup()
    if STAGE == "act":
        od = IA[np.argsort(-C["th"][IA])]
        with Pool(NWA, begin, (shells3d(c500(*means())),)) as p: r = p.map(onecl, od, chunksize=2)
        g = [k for k, x in enumerate(r) if x is not None]; np.savez(os.path.join(WORK, "act_clusters.npz"), i=od[g], y=np.array([r[k][0] for k in g]), X=np.array([r[k][1] for k in g]), rms=np.array([r[k][2] for k in g])); print(f"{len(g)} of {len(od)} clusters, {time.time() - T0:.0f} s")
    elif STAGE == "empty":
        k = np.load(os.path.join(WORK, "act_clusters.npz"))["i"]; od = k[np.argsort(-C["th"][k])]; r = np.full((len(od), KA_, NB + 1), np.nan); f = os.path.join(WORK, "act_empty_part.npz"); done = np.zeros(len(od), bool)                       # only the clusters kept; saved on the way
        if os.path.exists(f): z_ = np.load(f); r, done = z_["r"], z_["done"]
        with Pool(NWA, begin) as p:
            todo = np.where(~done)[0]
            for n, (q, x) in enumerate(zip(todo, p.imap(oneem, od[todo], chunksize=2))):
                r[q], done[q] = x, True
                if n % 100 == 99: np.savez(f, r=r, done=done)
        np.savez(os.path.join(WORK, "act_empty.npz"), i=od, r=r); print(f"places for {np.isfinite(r[:, 0, 0]).sum()} of {len(od)}, {time.time() - T0:.0f} s")
    elif STAGE == "dust":
        k = np.load(os.path.join(WORK, "act_clusters.npz"))["i"]; f = os.path.join(WORK, "act_sky_dust.npz")
        if not os.path.exists(f):
            with Pool(NWA) as p: np.savez(f, am=np.concatenate(p.map(rowsft, [(a, min(a + 200, NRA), DUST) for a in range(0, NRA, 200)])).astype("c16"))
        with Pool(NWA, begind) as p: r = p.map(onedust, k, chunksize=8)
        np.savez(os.path.join(WORK, "act_dust.npz"), i=k, y=np.array([x[0] for x in r]), rms=np.array([x[1] for x in r])); print(f"{len(k)} clusters on the dust-cleaned map, {time.time() - T0:.0f} s")
    elif STAGE == "sets":
        z_ = np.load(os.path.join(WORK, "act_clusters.npz")); k = z_["i"]; k = k[(C["M5"][k] > GR[0]) & ~np.isin(k, np.load(os.path.join(WORK, "models.npz"))["i"])]; od = k[np.argsort(-C["th"][k])]; f = os.path.join(WORK, "act_sets.npz"); r = np.full((len(od), NB, len(SETS) * NS8), np.nan, "f4"); done = np.zeros(len(od), bool)       # all six sets of model pictures, new clusters only; saved on the way
        if os.path.exists(f): q_ = np.load(f); r, done = q_["X"], q_["done"]
        with Pool(NWA, begin, (allsets(c500(*means())),)) as p:
            todo = np.where(~done)[0]
            for n, (q, x) in enumerate(zip(todo, p.imap(onesets, od[todo], chunksize=2))):
                r[q], done[q] = x, True
                if n % 100 == 99: np.savez(f, i=od, X=r, done=done)
        np.savez(f, i=od, X=r, done=done); print(f"sets for {done.sum()} of {len(od)}, {time.time() - T0:.0f} s")
    elif STAGE == "plain":
        with Pool(NWA, G1.initw, (z["BP"],)) as p: keep = np.array(p.map(G1.onplace, G1.IS, chunksize=40)); r = p.map(G1.empty, G1.IS, chunksize=20)
        g = [k for k, x in enumerate(r) if x is not None]; np.savez(os.path.join(WORK, "act_plain.npz"), keep=G1.IS[keep], i=G1.IS[g], y=np.array([r[k][0] for k in g])); print(f"kept {keep.sum()}, places {len(g)}, {time.time() - T0:.0f} s")
    else:
        P("After the word was read (AMENDMENT_A2.md). Changes no word."); D = real(); A_, em = actdata(); assert min(C["M5"][D.i].min(), C["M5"][A_.i].min()) > GR[0]; gr = lambda d: C["M5"][d.i] <= GR[1]; inA = np.isin(D.i, A_.i); inS = np.isin(A_.i, D.i); J = {}
        P(f"ACT map, same filter, weights and fit: {gr(A_).sum()} graded clusters and {(~gr(A_)).sum()} heavy ones; pixel scatter {np.median(np.sqrt((C['A'][A_.i] * C['th'][A_.i]) ** 2 / A_.w)):.1f}e-6. In both samples: {(gr(D) & inA).sum()} graded, {(~gr(D) & inA).sum()} heavy")
        P("Empty places on the ACT map (4 sets):"); bad_ = 0
        for n_, s_ in (("graded", True), ("heavy", False)):
            o = [fit2(e.take(gr(e) == s_), n=300) for e in em]; q = np.array([x["q"] for x in o]); e_ = np.median([x["b"].std(0) for x in o], axis=0) / 2; bad_ = max(bad_, *(abs(q[:, c].mean()) / e_[c] for c in (0, 1))); P(f"  {n_:7s} mean s_in {q[:, 0].mean():+.3f} +- {e_[0]:.3f}, s_out {q[:, 1].mean():+.3f} +- {e_[1]:.3f}, s_far {q[:, 2].mean():+.2f} +- {e_[2]:.2f}; single sets s_out " + " ".join(f"{x:+.2f}" for x in q[:, 1]) + f", quoted {2 * e_[1]:.3f}")
        P(f"  largest {bad_:.1f} sigma: {'PASS' if bad_ < 3 else 'FAIL'}"); P("(a) The same clusters on each map"); ok2 = True
        for n_, s_ in (("graded", True), ("heavy", False)):
            a = D.take((gr(D) == s_) & inA); b = A_.take((gr(A_) == s_) & inS); a = a.take(np.argsort(a.i)); b = b.take(np.argsort(b.i)); assert (a.i == b.i).all(); K = np.random.default_rng(9).integers(len(a.w), size=(1000, len(a.w))); b.w = a.w.copy(); x, y = fit2(a, boot=K), fit2(b, boot=K); tell(f"{n_}, SPT", x); tell(f"{n_}, ACT", y); d = x["q"] - y["q"]; e = (x["b"] - y["b"]).std(0); ok2 &= abs(d[1]) < 2 * e[1]; P(f"    SPT less ACT: s_in {d[0]:+.3f} +- {e[0]:.3f}, s_out {d[1]:+.3f} +- {e[1]:.3f} ({d[1] / e[1]:+.1f} sigma), s_far {d[2]:+.2f} +- {e[2]:.2f}")
        P(f"  the maps agree on the same clusters within 2 sigma: {'PASS' if ok2 else 'FAIL'}"); G, V_ = D.take(gr(D)), D.take(~gr(D)); go, ho = fit2(G), fit2(V_); Bg, Bh = A_.take(gr(A_) & ~inS), A_.take(~gr(A_) & ~inS); bo, bh = fit2(Bg, seed=8), fit2(Bh, seed=8); ag, ah = fit2(A_.take(gr(A_)), seed=8), fit2(A_.take(~gr(A_)), seed=8)
        P("(b) ACT clusters that are not in the SPT sample, and all ACT clusters"); tell("graded, ACT, new clusters", bo, bh); tell("heavy, ACT, new clusters", bh); tell("graded, ACT, all", ag, ah); tell("heavy, ACT, all", ah)
        P(f"    graded, SPT less ACT's new clusters: s_out {go['q'][1] - bo['q'][1]:+.3f} +- {math.hypot(go['b'][:, 1].std(), bo['b'][:, 1].std()):.3f}")
        f = os.path.join(WORK, "act_dust.npz")
        if os.path.exists(f):
            z_ = np.load(f); at = {int(a): k for k, a in enumerate(z_["i"])}; q_ = np.array([at[int(a)] for a in A_.i]); Du = Data(A_.i, U * z_["y"][q_] / C["A"][A_.i][:, None], A_.X, A_.w, A_.x, A_.c5, A_.V); K1 = np.random.default_rng(9).integers(gr(A_).sum(), size=(1000, gr(A_).sum())); x, y = fit2(A_.take(gr(A_)), boot=K1), fit2(Du.take(gr(A_)), boot=K1); d = y["q"] - x["q"]; e = (y["b"] - x["b"]).std(0); P(f"    ACT's dust-cleaned map (pixel scatter {np.median(z_['rms']):.1f}e-6), all graded clusters, same weights: s_out {y['q'][1]:.3f} +- {y['b'][:, 1].std():.3f}, S {y['S']:+.3f} +- {y['eS']:.3f}; dust-cleaned less usual map: s_out {d[1]:+.3f} +- {e[1]:.3f}, s_in {d[0]:+.3f} +- {e[0]:.3f}, s_far {d[2]:+.2f} +- {e[2]:.2f}")
        P("(c) Both telescopes together, no cluster twice"); jg, jh = joint(go, bo), joint(ho, bh); tell("graded, SPT", go, ho); tell("graded, both", jg, jh); tell("heavy, both", jh); P(f"    what the frozen rule would say, for information: {word(jg, jh)}; S graded less S heavy {jg['S'] - jh['S']:+.3f} +- {math.hypot(jg['eS'], jh['eS']):.3f} ({(jg['S'] - jh['S']) / math.hypot(jg['eS'], jh['eS']):+.1f} sigma)")
        for n_, d1, d2 in (("light", G.take(C["M5"][G.i] < 1.5e14), Bg.take(C["M5"][Bg.i] < 1.5e14)), ("medium", G.take(C["M5"][G.i] >= 1.5e14), Bg.take(C["M5"][Bg.i] >= 1.5e14))): o = J["both " + n_] = joint(fit2(d1), fit2(d2, seed=8)); tell(f"{n_}, both", o, jh)
        dm = np.diff(nfwm(np.array([1, 2, 4.]), D.c5))
        for n_, o in (("graded", jg), ("light", J["both light"]), ("medium", J["both medium"]), ("heavy", jh)): f = lambda v: (v[..., 1] * dm[0] + v[..., 2] * dm[1]) / dm.sum(); r1, r2 = o["q"][0] / o["x"], (o["b"][:, 0] / o["xb"]).std(); P(f"    {n_:7s} mean share from 1 to 4 R500 {f(o['q']):.2f} +- {f(o['b']).std():.2f}, X-ray gas inside {o['x']:.2f}; weighed over X-ray gas inside {r1:.2f} +- {r2:.2f}; weighed outside over weighed inside {o['q'][1] / o['q'][0]:.2f} +- {(o['b'][:, 1] / o['b'][:, 0]).std():.2f}")
        P("  against what each explanation predicts for 1 to 2 R500 (thermal pressure only)")
        for n_, o in (("SPT", go), ("both", jg)): s1, e1 = o["q"][1], o["b"][:, 1].std(); P(f"    {n_:5s} less 0.76 {(s1 - .76) / e1:+.1f} sigma; less 0.92 {(s1 - .92) / e1:+.1f}, with the 24 % of a mass-scale error {(s1 - .92) / math.hypot(e1, .24 * .92):+.1f}; less the X-ray gas inside {o['S'] / o['eS']:+.1f}; less 0.30 {(s1 - .3) / e1:+.1f}")
        lo_ = fit2(G.take(C["M5"][G.i] < 1.5e14)); h = lambda o: (o["q"][0] / o["x"], o["b"][:, 0] / o["xb"])
        for n_, a, b in (("SPT graded", go, ho), ("SPT light", lo_, ho), ("both graded", jg, jh), ("both light", J["both light"], jh)): (u, ub), (v, vb) = h(a), h(b); P(f"    weighed over X-ray gas inside R500, {n_} over heavy: {u / v:.2f} +- {(ub / vb).std():.2f}")
        for n_, o in (("SPT graded", go), ("SPT heavy", ho), ("both graded", jg), ("both light", J["both light"]), ("both medium", J["both medium"]), ("both heavy", jh)): u, ub = h(o); P(f"    if the weighing misses as much outside as inside, share from 1 to 2 R500, {n_}: {o['q'][1] / u:.2f} +- {(o['b'][:, 1] / ub).std():.2f}")
        for n_, o in (("SPT graded", go), ("SPT heavy", ho), ("both graded", jg), ("both heavy", jh)): d_ = o["b"][:, 1] - o["b"][:, 0]; P(f"    weighed outside less weighed inside, {n_}: {o['q'][1] - o['q'][0]:+.3f} +- {d_.std():.3f} ({(o['q'][1] - o['q'][0]) / d_.std():+.1f} sigma); outside over inside {o['q'][1] / o['q'][0]:.2f} +- {(o['b'][:, 1] / o['b'][:, 0]).std():.2f}")
        for n_, a, b in (("SPT", go, ho), ("both", jg, jh)): t = lambda o: (o["q"][1] / o["q"][0], o["b"][:, 1] / o["b"][:, 0]); (u, ub), (v, vb) = t(a), t(b); P(f"    the same rise, graded over heavy, {n_}: {u / v:.2f} +- {(ub / vb).std():.2f}")
        P("  all baryons over a full share: X-ray gas and stars inside R500, weighed gas and 0.077 of stars outside (a floor: thermal pressure only)"); m2, m4 = nfwm(2.0, D.c5), nfwm(4.0, D.c5); st_ = .012 / CB
        for n_, lab, o in (("light", "light", J["both light"]), ("medium", "middle", J["both medium"]), ("heavy", "heavy", jh)): f2 = lambda x, v: (x * (1 + FSTAR[lab]) + (v[..., 1] + st_) * (m2 - 1)) / m2; f4 = lambda x, v: (x * (1 + FSTAR[lab]) + (v[..., 1] + st_) * (m2 - 1) + (v[..., 2] + st_) * (m4 - m2)) / m4; P(f"    {n_:7s} inside R500 {o['x'] * (1 + FSTAR[lab]):.2f}, inside 2 R500 {f2(o['x'], o['q']):.2f} +- {f2(o['xb'], o['b']).std():.2f}, inside 4 R500 {f4(o['x'], o['q']):.2f} +- {f4(o['xb'], o['b']).std():.2f}")
        P("  variations of (c)"); V1 = {}
        if np.isfinite(Bg.X[:, 0, NS8]).all() and np.isfinite(Bh.X[:, 0, NS8]).all():
            for k in ("c x 0.7", "c x 1.4", "mass 0.75", "mass 1.1", "turbulence"): x = joint(fit2(G, prof=k), fit2(Bg, seed=8, prof=k)); y = joint(fit2(V_, prof=k), fit2(Bh, seed=8, prof=k)); V1[k] = word(x, y); tell(f"{k} [{V1[k]}]"[:60], x, y)
        else: P("    (concentration, mass and turbulence: model pictures not made yet: goc2_both.py sets)")
        for n_, k in (("no share below zero", dict(nonneg=True)), ("rings inside 0.5 R500 left out", dict(r0=2)), ("neighbours all the way in", dict(rx=0)), ("last shell 2 to 6", dict(shells="last shell 2-6")), ("equal weights", dict(eq=True))): x = joint(fit2(G, **k), fit2(Bg, seed=8, **k)); y = joint(fit2(V_, **k), fit2(Bh, seed=8, **k)); tell(f"{n_} [{word(x, y)}]"[:60], x, y)
        for n_, f in (("CTS500 above 50", lambda d: C["cts"][d.i] > 50), ("PCONT below 0.02", lambda d: C["pc"][d.i] < .02), ("more than 5 sigma off removed", tame)): x = joint(fit2(G.take(f(G))), fit2(Bg.take(f(Bg)), seed=8)); y = joint(fit2(V_.take(f(V_))), fit2(Bh.take(f(Bh)), seed=8)); tell(f"{n_} [{word(x, y)}]"[:60], x, y)
        P("(d) GOC1's own stacks, no filter, its border cut; ring weights from its empty places"); z_ = np.load(os.path.join(WORK, "act_plain.npz")); R_ = dict(pos={int(a): k for k, a in enumerate(z_["i"])}, y=z_["y"]); kp = np.zeros(len(C["ra"]), bool); kp[z_["keep"]] = True; LEV = -2.81e-7
        for n_, lab, kw in (("graded", "light", dict(lohi=GR)), ("heavy", "heavy", {})):
            S = G1.stack("real", lab, **kw); g = kp[S.i]; S = Stack(C, S.i[g], S.T[g], S.w[g])
            for m_, fr in (("level measured on empty places", False), ("level free", True)): o = plainfit(S, R_, LEV, fr); J[f"plain {n_} {m_}"] = o; tell(f"{n_}, {m_}", o)
        f = lambda o: dict(s_in=o["q"][0], s_out=o["q"][1], e_out=o["b"][:, 1].std(), s_far=o["q"][2], e_far=o["b"][:, 2].std(), X=o["x"], S=o["S"], eS=o["eS"], R=o["R"], eR=o["Rb"].std(), N=o["N"]); json.dump({k: f(o) for k, o in dict(spt_graded=go, spt_heavy=ho, act_new_graded=bo, act_new_heavy=bh, act_graded=ag, act_heavy=ah, both_graded=jg, both_heavy=jh, **J).items()}, open(os.path.join(HERE, "goc2_both.json"), "w"), indent=1, default=float); P(f"[{time.time() - T0:.0f} s]"); open(os.path.join(HERE, "goc2_both.out"), "w").write("\n".join(OUT) + "\n")
