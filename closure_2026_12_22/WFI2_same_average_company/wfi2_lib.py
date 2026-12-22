"""WFI2 library: classes by star mass and colour, their mean company and the speed of their companions. Law, halo and world formulas come from WFI1's library (read only).
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
import os, sys, pickle, tempfile
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
sys.dont_write_bytecode = True
import numpy as np
from scipy.special import erf
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), "WFI1_what_fell_in"))
import wfi1_lib as A                                    # nfw, lawmass, label
C = A.C; SM = ("near", "far", "deep"); ZR = dict(near=(.02, .09), far=(.09, .15), deep=(.15, .20)); LC = dict(near=9.5, far=10.0, deep=10.3); FT = ("canonical", "alt"); AREA, MEAS = 3833., .804
RED = np.array([10.3, 10.45, 10.6, 10.75, 10.9, 11.05, 11.2, 11.35, 11.5, 11.7]); BLUE = np.array([10.6, 10.9, 11.2, 11.7]); NR, NB = len(RED) - 1, len(BLUE) - 1
BASE = dict(iso=.15, rs=300., W=1500., dlc=0., pure=False, shift=0., flag0=False, mix=0.)
WORLDS = [("IN", "canonical", 0.)] + [("LAW", f, N) for f in FT for N in (2., 1.15)] + [("MAX", f, N) for f in FT for N in (2., 1.15)]
CACHE = os.environ.get("WFI_CACHE", tempfile.gettempdir())
def cat():
    from astropy.io import fits
    D = fits.open(os.path.join(REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data
    return [np.array(D[k]).astype(float) for k in ("RA", "DEC", "Z", "LOGMSTAR", "QUIESCENT", "Z_ASSIGNED_FLAG", "G_R", "APP_MAG_R")]
def dist(z):
    zz = np.linspace(0, .4, 4001); E = np.sqrt(.3 * (1 + zz) ** 3 + .7); return np.interp(z, zz, np.r_[0, np.cumsum(.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * C / 70
def data():
    ra, de, z, lm, q, fl, gr, ap = cat(); DA = dist(z) / (1 + z); u = np.c_[np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))]; ms = (fl == 0) | (fl == -1)
    H = np.flatnonzero(ms & (z > .02) & (z < .20) & (lm >= 10.15) & (lm < 11.85)); S = np.flatnonzero(ms & (z > .01) & (z < .22)); T = cKDTree(u[S]); I, J = [], []
    for a in range(0, len(H), 4000):
        nb = T.query_ball_point(u[H[a:a + 4000]], 1. / DA[H[a:a + 4000]], workers=4); n = np.array([len(x) for x in nb]); i = np.repeat(np.arange(a, a + len(n)), n); j = S[np.concatenate([np.array(x, int) for x in nb])]; k = (j != H[i]) & (np.abs(C * (z[j] - z[H[i]]) / (1 + z[H[i]])) < 1500) & (lm[j] > 9.45); I.append(i[k]); J.append(j[k])
    I, J = np.concatenate(I), np.concatenate(J); h = H[I]; un = np.flatnonzero(~ms); TU = cKDTree(u[un]); miss = np.array([ap[un[x]].min() if len(x) else 99. for x in TU.query_ball_point(u[H], .3 / DA[H], workers=4)]) - ap[H]
    return dict(lm=lm[H], blue=q[H] == 0, gr=gr[H], z=z[H], ok=miss > 0, f0=fl[H] == 0, I=I, R=np.sqrt(((u[J] - u[h]) ** 2).sum(1)) * DA[h] * 1e3, dv=C * (z[J] - z[h]) / (1 + z[h]), lmj=lm[J], f0j=fl[J] == 0)
DT = np.dtype([('id', 'i8'), ('descid', 'i8'), ('upid', 'i8'), ('flags', 'i4'), ('updist', 'f4'), ('pos', 'f4', 6), ('vmp', 'f4'), ('lvmp', 'f4'), ('mp', 'f4'), ('m', 'f4'), ('v', 'f4'), ('r', 'f4'), ('rank1', 'f4'), ('rank2', 'f4'), ('ra', 'f4'), ('rarank', 'f4'), ('A_UV', 'f4'), ('sm', 'f4'), ('icl', 'f4'), ('sfr', 'f4'), ('obs_sm', 'f4'), ('obs_sfr', 'f4'), ('obs_uv', 'f4'), ('empty', 'f4')])
def simcat():
    d = np.memmap(os.path.join(REPO, "_external_data", "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"), DT, "r"); g = []
    for i in range(0, len(d), 2000000): x = d[i:i + 2000000]; g.append(np.array(x[(x['obs_sm'] > 10 ** 9.5) & ((x['flags'] & 16) == 0)]))
    return np.concatenate(g)
def scales(g):
    """simulated star mass -> DESI's scale, per sample, by number of galaxies per volume (mean of all targets and of measured ones over the measured share)"""
    _, _, z, lm, _, fl, _, _ = cat(); ms = (fl == 0) | (fl == -1); a = np.sort(np.log10(g['obs_sm'].astype(float)))[::-1]; Vs = (250 / .678) ** 3; out = {}
    for s in SM:
        V = (dist(ZR[s][1]) ** 3 - dist(ZR[s][0]) ** 3) * AREA / 41253 * 4 * np.pi / 3; m = (z > ZR[s][0]) & (z < ZR[s][1]); t = np.arange(LC[s] - .1, 11.76, .05); n = np.array([np.sqrt((m & (lm > x)).sum() * (m & ms & (lm > x)).sum() / MEAS) for x in t]) / V * Vs; out[s] = (np.interp(n, np.arange(1, len(a) + 1), a), t)
    return out
def remap(x, sc): p, t = sc; return np.where(x < p[0], t[0] + (x - p[0]), np.where(x > p[-1], t[-1] + (x - p[-1]), np.interp(x, p, t)))
def mock(seed=1):
    g = simcat(); sc = scales(g); h, a, Om, BOX = .678, .842842, .307, 250.; VH = 100 * np.sqrt(Om / a ** 3 + 1 - Om) * a; kpc = 1e3 * a / h; lm = np.log10(g['obs_sm'].astype(float)); ss = np.log10(np.maximum(g['obs_sfr'], 1e-6)) - lm; P, V = g['pos'][:, :3], g['pos'][:, 3:]; ms = np.random.default_rng(seed).random(len(lm)) < MEAS; out = []
    for ax in range(3):
        o = [0, 1, 2]; o.remove(ax); X = P[:, o] % BOX; s = (P[:, ax] + V[:, ax] / VH) % BOX; rp = 1000. / kpc; k_ = rp / (1500. / VH); Lz = BOX * k_; Q = np.c_[np.minimum(X, BOX * (1 - 1e-6)), np.minimum(s * k_, Lz * (1 - 1e-6))]
        H = np.flatnonzero(ms & (lm >= 10.35)); S = np.flatnonzero(ms); T = cKDTree(Q[S], boxsize=[BOX, BOX, Lz]); I, J = [], []
        for i0 in range(0, len(H), 4000):
            nb = T.query_ball_point(Q[H[i0:i0 + 4000]], rp * 1.4143, workers=4); n = np.array([len(x) for x in nb]); I.append(np.repeat(np.arange(i0, i0 + len(n)), n)); J.append(S[np.concatenate([np.array(x, int) for x in nb])])
        I, J = np.concatenate(I), np.concatenate(J); hh = H[I]; dx = X[J] - X[hh]; dx -= BOX * np.round(dx / BOX); R = np.sqrt((dx ** 2).sum(1)) * kpc; dl = s[J] - s[hh]; dl -= BOX * np.round(dl / BOX); k = (J != hh) & (R < 1000) & (np.abs(dl * VH) < 1500); I, J, R, dv = I[k], J[k], R[k], dl[k] * VH; hh = H[I]
        dz = P[J, ax] - P[hh, ax]; dz -= BOX * np.round(dz / BOX); r3 = np.sqrt((dz * kpc) ** 2 + R ** 2)
        out.append(dict(lms=lm[H], ss=ss[H], I=I, R=R, dv=dv, lmjs=lm[J], r3=r3, vr=(V[J, ax] - V[hh, ax]).astype(float), dzh=dz * VH, same=(g['upid'][hh] == -1) & (g['upid'][J] == g['id'][hh]) & (r3 < 1.3 * g['r'][hh] * a / h), Mv=(g['m'][H] / h).astype(float), Rv=(g['r'][H] * a / h).astype(float), Vm=g['v'][H].astype(float), cen=g['upid'][H] == -1))
    return out, sc
def cached(name, f):
    p = os.path.join(CACHE, f"wfi2_{name}.pkl")
    if not os.path.exists(p): pickle.dump(f(), open(p + ".part", "wb"), 4); os.replace(p + ".part", p)
    return pickle.load(open(p, "rb"))
# ------------------------------------------------------------------ the fit on a histogram, all widths at once
GS = np.exp(np.linspace(np.log(50), np.log(800), 47))
def edges(W): return np.r_[np.arange(0, 1000, 20.), np.arange(1000, W + 1, 100.)]
def like(s, n, e, W):
    x = erf(e[None, :] / s[:, None] / np.sqrt(2)); g = np.diff(x, axis=1) / erf(W / s / np.sqrt(2))[:, None]; u = np.diff(e) / W; lo, hi = np.full(len(s), 1e-4), np.full(len(s), 1 - 1e-4)
    for _ in range(22): f = .5 * (lo + hi); p = ((g - u) * n / (f[:, None] * g + (1 - f[:, None]) * u)).sum(1) > 0; lo, hi = np.where(p, f, lo), np.where(p, hi, f)
    return (n * np.log(f[:, None] * g + (1 - f[:, None]) * u)).sum(1), f
def fith(n, W):
    if n.sum() < 5: return np.nan, np.nan
    e = edges(W); l, _ = like(GS, n, e, W); j = int(np.clip(l.argmax(), 1, len(GS) - 2)); s = np.exp(np.linspace(np.log(GS[j - 1]), np.log(GS[j + 1]), 25)); l, f = like(s, n, e, W); i = int(np.clip(l.argmax(), 1, 23)); d = np.clip(.5 * (l[i - 1] - l[i + 1]) / (l[i - 1] - 2 * l[i] + l[i + 1]), -1, 1); return float(np.exp(np.log(s[i]) + d * np.log(s[1] / s[0]))), float(f[i])
# ------------------------------------------------------------------ one sample of one catalogue, ready to be redrawn
def prep(T, smp, o, sc=None):
    I, n = T["I"], len(T["I"]); sim = sc is not None; lm, lmj = (remap(T["lms"], sc[smp]), remap(T["lmjs"], sc[smp])) if sim else (T["lm"], T["lmj"]); N = len(lm); lc = LC[smp] + o["dlc"]; near = np.zeros(N, bool); near[I[lmj - lm[I] > -o["iso"]]] = True
    ok = ~near & (lm >= 10.1); lim = (lmj > lc) & (np.abs(T["dv"]) < o["W"])
    if not sim:
        ok &= T["ok"] & (T["z"] > ZR[smp][0]) & (T["z"] < ZR[smp][1]); blue = T["blue"].copy()
        if o["flag0"]: ok &= T["f0"]; lim &= T["f0j"]
        if o["pure"]: ok &= np.where(blue, T["gr"] < .80, T["gr"] > .85)
        lm = lm + o["shift"] * blue
    K = np.bincount(I[lim & (T["R"] > 30) & (T["R"] < 500)], minlength=N).astype(float); F = np.bincount(I[lim & (T["R"] > 700)], minlength=N) * (500 ** 2 - 900) / (1000 ** 2 - 700 ** 2); q = np.flatnonzero(lim & (T["R"] > 30) & (T["R"] < o["rs"]) & ok[I]); e = edges(o["W"]); nb = len(e) - 1; bins = lambda dv: np.clip(np.searchsorted(e, np.abs(dv), "right") - 1, 0, nb)
    keep = np.flatnonzero(ok & (lm >= RED[0]) & (lm < RED[-1])); new = np.full(N, -1); new[keep] = np.arange(len(keep)); q = q[new[I[q]] >= 0]; l = lm[keep]
    P = dict(N=len(keep), lm=l, net=(K - F)[keep], F=F[keep], I=new[I[q]], nb=nb, W=o["W"], ib=np.searchsorted(BLUE, l, "right") - 1, ir=np.searchsorted(RED, l, "right") - 1)
    if not sim: P["blue"] = blue[keep]; P["b"] = [bins(T["dv"][q])]
    else:
        r = np.maximum(T["r3"][q], 30.); h = I[q]; ms = 10. ** lm; cs = np.bincount(I[T["same"]], 10. ** lmj[T["same"]], minlength=N); Mh = A.nfw(r, T["Mv"][h], T["Rv"][h], T["Vm"][h]) + ms[h]; P["b"] = []; sm = T["same"][q]
        for w, ft, Ns in WORLDS:
            if w == "IN": P["b"].append(bins(T["dv"][q])); continue
            Ml = A.lawmass(r, Ns * ms[h] + cs[h] * np.minimum(r / T["Rv"][h], 1.), A.A0K[ft]); f = np.sqrt((Ml if w == "LAW" else np.maximum(Ml, Mh)) / Mh); P["b"].append(bins(np.where(sm, T["dzh"][q] + T["vr"][q] * f, T["dv"][q])))
        x = lm - 11.; y = np.log10(T["Mv"]); cen = T["cen"]; res = y - np.polyval(np.polyfit(x[cen], y[cen], 2), x); P["res"] = (res / res[cen].std())[keep]; P["cen"] = cen[keep]; P["ss"] = T["ss"][keep].astype(float); P["host"] = keep
    return P
def label(P, x, seed):
    """x None: the simulation's own star formation; else blue = light halo at fixed star mass with strength x, satellites keep their own (WFI1's rule)"""
    if x is None: return P["ss"]
    g = np.random.default_rng(seed).standard_normal(P["N"]); return np.where(P["cen"], -x * P["res"] + np.sqrt(max(1 - x * x, 0)) * g, np.where(P["ss"] > -11, 9., -9.) + 1e-3 * g)
def colours(P, x, seed, share):
    """blue = the top share of the label in every 0.15 dex star-mass bin; share = the sky's"""
    v = label(P, x, seed); b = np.zeros(P["N"], bool)
    for i in range(NR):
        m = np.flatnonzero(P["ir"] == i); b[m[v[m] > np.quantile(v[m], 1 - share[i])]] = True
    return b
def table(PS, blues, mults, worlds, mix=0., keep=None):
    """company and speeds of all classes, summed over the parts PS (lines of sight). y: worlds x blue classes, offset from the red curve (MAX worlds: the red ones move in that world too); q: ln company blue / red of the same bin"""
    W, nb = PS[0]["W"], PS[0]["nb"]; rw = [w if WORLDS[w][0] == "MAX" else 0 for w in worlds]; ur = sorted(set(rw) | {0}); Hr = np.zeros((len(ur), NR, nb)); Hb, Hx = np.zeros((2, len(worlds), NB, nb)); kr, kb, kx = np.zeros((2, NR)), np.zeros((2, NB)), np.zeros((2, NB)); fr, fb = np.zeros(NR), np.zeros(NB)
    def add(H, c, b, w, n): H += np.bincount(c * (nb + 1) + b, w, n * (nb + 1)).reshape(n, nb + 1)[:, :nb]
    for P, b, m in zip(PS, blues, mults):
        r = ~b; u = P["ib"] >= 0; I = P["I"]; mn, mf = m * P["net"], m * P["F"]
        kr[0] += np.bincount(P["ir"][r], mn[r], NR); kr[1] += np.bincount(P["ir"][r], m[r], NR); fr += np.bincount(P["ir"][r], mf[r], NR); k = np.flatnonzero(r[I]); h = I[k]
        for j, w in enumerate(ur): add(Hr[j], P["ir"][h], P["b"][w][k], m[h], NR)
        for c, K, H, red in ((b, kb, Hb, False), (~b, kx, Hx, True)):
            s = u & c; K[0] += np.bincount(P["ib"][s], mn[s], NB); K[1] += np.bincount(P["ib"][s], m[s], NB)
            if red and not mix: continue
            if not red: fb += np.bincount(P["ib"][s], mf[s], NB)
            k = np.flatnonzero(s[I]); h = I[k]
            for i, w in enumerate(worlds): add(H[i], P["ib"][h], P["b"][rw[i] if red else w][k], m[h], NB)
    Kr, Kb, Kx = (k[0] / np.maximum(k[1], 1e-9) for k in (kr, kb, kx))
    if mix: Hb = (1 - mix) * Hb / kb[1][None, :, None] + mix * Hx / kx[1][None, :, None]; Hb *= kb[1][None, :, None]; Kb = (1 - mix) * Kb + mix * Kx
    g = (Kr > .02) if keep is None else keep; lk = np.log(np.maximum(Kb, 1e-3)); sr = np.array([[fith(h, W)[0] if g[i] else np.nan for i, h in enumerate(H)] for H in Hr]); sb = np.array([[fith(h, W)[0] for h in H] for H in Hb]); lr = np.log(np.maximum(Kr, 1e-3)); n = Hr[0].sum(1); y = np.full(sb.shape, np.nan); cur = []
    for j in range(len(ur)): k = g & np.isfinite(sr[j]); cur.append(np.polyfit(lr[k], np.log(sr[j][k]), 2, w=np.sqrt(np.maximum(n[k], 1.))))
    for i in range(len(worlds)): y[i] = np.log(sb[i]) - np.polyval(cur[ur.index(rw[i])], lk)
    return dict(y=y, q=lk - np.log(np.maximum(Kx, 1e-3)), Kr=Kr, sr=sr[0], Kb=Kb, sb=sb, p=cur[0], g=g, nr=kr[1], nbl=kb[1], fr=fr / np.maximum(kr[1], 1e-9), fb=fb / np.maximum(kb[1], 1e-9), pr=n, pb=Hb[0].sum(1), Kx=Kx)
