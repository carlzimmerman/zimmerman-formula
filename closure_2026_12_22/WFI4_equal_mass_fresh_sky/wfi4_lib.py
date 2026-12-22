"""WFI4 library: speeds of companions at equal star mass on the SDSS sky outside DESI, against UniverseMachine seen the same way. The speed fit, the law's step and the halo profile are WFI2's and WFI1's (read only).
One distance scale: the box is seen by an observer who takes H0 = 70, as the sky's catalogue does. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
import os, sys, pickle; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), "WFI2_same_average_company")); import wfi2_lib as L
XD = os.path.join(REPO, "_external_data", "wfi4"); C = 299792.458; SM = ("near", "mid", "far"); ZR = dict(near=(.02, .05), mid=(.05, .08), far=(.08, .11)); LC = dict(near=9.8, mid=10.3, far=10.5); MC = np.array([10.6, 10.9, 11.2, 11.7]); NB = 3; VOL = ((9.8, .05), (10.3, .08), (10.5, .11))      # star mass from which a galaxy is seen, and out to which redshift
AREA = dict(fresh=5600., old=2200.); CODE = dict(fresh=1, old=2); BASE = dict(iso=.15, W=1500., R0=30., R1=300., col=55., got=.45, meas=.895, first=False, drop=False, verr=20., noise=0., area=1., h=.70, warn=False, native=False, dlc=0., shift=0.)
E = L.edges(1500); nb = len(E) - 1; vb = lambda dv: np.clip(np.searchsorted(E, np.abs(dv), "right") - 1, 0, nb - 1); HB, AS, OM = .678, .842842, .307
zz = np.linspace(0, .4, 4001); _e = np.sqrt(.3 * (1 + zz) ** 3 + .7); DC = np.r_[0, np.cumsum(.5 * (1 / _e[1:] + 1 / _e[:-1]) * np.diff(zz))] * C / 70; dc = lambda z: np.interp(z, zz, DC); U = lambda ra, de: np.c_[np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))]
DEF = (dict(ZR), dict(LC))
def shells(o):
    """other shells and companion limits for a trial row; the graded ones otherwise"""
    z, l = o.get("shells") or DEF; ZR.update(z); LC.update(l)
# ---------------------------------------------------------------- the sky
def skycat(nm, o):
    """amendment A1: star masses on DESI's scale by matching distributions of the same galaxies (wfi4_scale.py); first=True gives the first run's scale and numbers back; desi = the group catalogue's own measured galaxies"""
    if nm == "desi": d = np.load(os.path.join(XD, "desi.npz")); return {k: d[k] for k in ("ra", "dec", "z", "lm", "red", "miss")}
    d = np.load(os.path.join(XD, "sky.npz")); k = d["sky"] == CODE[nm]; k = k & (d["warn"] == 0) if o["warn"] else k; lm = d["lw"] - .15 if o["native"] else d["lm"] if o["first"] else np.load(os.path.join(XD, "scale.npz"))["lm"]; return dict(ra=d["ra"][k], dec=d["dec"][k], z=d["z"][k], lm=lm[k], red=d["red"][k])
def density(S, nm, o):
    """number per volume (H0 = 70) above a star mass, from every shell where that mass is seen, on the grid t; the survey's share of measured galaxies is put back"""
    if not (o["first"] or o["native"]): q = np.load(os.path.join(XD, "density.npz")); return q["t"], q["n"] / o["area"]
    t = np.arange(9.6, 11.81, .05); n = np.zeros(len(t) - 1); A = AREA[nm] * o["area"]
    for i in range(len(n)):
        zm = max([z for m, z in VOL if t[i] >= m - 1e-6] or [.04]); V = (dc(zm) ** 3 - dc(.02) ** 3) * A / 41252.96 * 4 * np.pi / 3; n[i] = ((S["lm"] >= t[i]) & (S["lm"] < t[i + 1]) & (S["z"] > .02) & (S["z"] < zm)).sum() / V
    return t[:-1], np.cumsum(n[::-1])[::-1] / .94
def patches(ra, dec, n=40):
    """n patches of nearly equal numbers: stripes in declination cut in right ascension"""
    q = np.argsort(np.argsort(dec)) * 5 // len(dec); p = np.zeros(len(ra), int)
    for s in range(5): k = np.flatnonzero(q == s); p[k] = s * (n // 5) + np.argsort(np.argsort(ra[k])) * (n // 5) // len(k)
    return p
def skypairs(nm, o):
    shells(o); S = skycat(nm, o); zt, lt = max(z[1] for z in ZR.values()), min(LC.values()) - .1; u = U(S["ra"], S["dec"]); DA = dc(S["z"]) / (1 + S["z"]); H = np.flatnonzero((S["z"] > .02) & (S["z"] < zt) & (S["lm"] >= MC[0]) & (S["lm"] < MC[-1])); T = cKDTree(u); I, J = [], []
    for a in range(0, len(H), 5000):
        x = T.query_ball_point(u[H[a:a + 5000]], 1. / DA[H[a:a + 5000]], workers=3); n = np.array([len(y) for y in x]); i = np.repeat(np.arange(a, a + len(n)), n); j = np.concatenate([np.array(y, int) for y in x]); k = (j != H[i]) & (np.abs(C * (S["z"][j] - S["z"][H[i]]) / (1 + S["z"][H[i]])) < 1500 + abs(o["shift"])) & (S["lm"][j] > lt); I.append(i[k]); J.append(j[k])
    I, J = np.concatenate(I), np.concatenate(J); h = H[I]; th = np.sqrt(((u[J] - u[h]) ** 2).sum(1)); dv = C * (S["z"][J] - S["z"][h]) / (1 + S["z"][h])
    return dict(lm=S["lm"][H], z=S["z"][H], red=S["red"][H], blk=patches(S["ra"][H], S["dec"][H]), miss=S["miss"][H] if "miss" in S else np.zeros(len(H), bool), I=I, R=th * DA[h] * 1e3, th=th * 206265, dv=dv, lmj=S["lm"][J], n=len(H)), density(S, nm, o)
# ---------------------------------------------------------------- the box
def simcat():
    p = os.path.join(XD, "um.npy")
    if not os.path.exists(p):
        d = np.memmap(os.path.join(REPO, "_external_data", "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"), L.DT, "r"); g = []
        for i in range(0, len(d), 2000000): x = d[i:i + 2000000]; g.append(np.array(x[(x["obs_sm"] > 10 ** 9.1) & ((x["flags"] & 16) == 0)][["id", "upid", "pos", "m", "v", "r", "obs_sm", "obs_sfr"]]))
        np.save(p + ".part.npy", np.concatenate(g)); os.replace(p + ".part.npy", p)
    return np.load(p)
def simpairs(den, o, seed, axes=(0, 1, 2)):
    """the box seen along each axis: star masses matched to the sky by number per volume, pairs, redshift errors"""
    shells(o); g = simcat(); r = np.random.default_rng(seed); lm = np.log10(g["obs_sm"].astype(float)); lm = lm + o["noise"] * r.standard_normal(len(lm)); a = np.sort(lm)[::-1]; Vb = (250 / o["h"]) ** 3; t, n = den; p = np.interp(n * Vb, np.arange(1, len(a) + 1), a); lim = p[0]; lm = L.remap(lm, (p, t)); k = lm > min(LC.values()) - .15; g, lm = g[k], lm[k]; ss = np.log10(np.maximum(g["obs_sfr"], 1e-6)) - np.log10(g["obs_sm"]); BOX = 250.; VH = 100 * np.sqrt(OM / AS ** 3 + 1 - OM) * AS; kpc = 1e3 * AS / o["h"]; true = 1e3 * AS / HB; P, V = g["pos"][:, :3].astype(float), g["pos"][:, 3:].astype(float); out = []
    for ax in axes:
        q = [0, 1, 2]; q.remove(ax); X = P[:, q] % BOX; ve = o["verr"] * r.standard_normal(len(lm)); s = (P[:, ax] + (V[:, ax] + ve) / VH) % BOX; rp = 1000. / kpc; kk = rp / (1500. / VH); Lz = BOX * kk; Q = np.c_[np.minimum(X, BOX * (1 - 1e-6)), np.minimum(s * kk, Lz * (1 - 1e-6))]; H = np.flatnonzero((lm >= MC[0]) & (lm < MC[-1])); T = cKDTree(Q, boxsize=[BOX, BOX, Lz]); I, J = [], []
        for i0 in range(0, len(H), 5000): x = T.query_ball_point(Q[H[i0:i0 + 5000]], rp * 1.4143, workers=3); m = np.array([len(y) for y in x]); I.append(np.repeat(np.arange(i0, i0 + len(m)), m)); J.append(np.concatenate([np.array(y, int) for y in x]))
        I, J = np.concatenate(I), np.concatenate(J); h = H[I]; w = lambda d: d - BOX * np.round(d / BOX); dx = w(X[J] - X[h]); R = np.sqrt((dx ** 2).sum(1)); dl = w(s[J] - s[h]) * VH; k = (J != h) & (R * kpc < 1000) & (np.abs(dl) < 1500); I, J, R, dl = I[k], J[k], R[k], dl[k]; h = H[I]; dz = w(P[J, ax] - P[h, ax]); r3 = np.sqrt(dz ** 2 + R ** 2) * true; oc = (np.floor(X[H] / BOX * 3).astype(int) @ [1, 3] + 9 * np.floor(P[H, ax] / BOX * 3).astype(int))
        out.append(dict(lm=lm[H], ss=ss[H], cen=g["upid"][H] == -1, Mv=g["m"][H] / HB, Rv=g["r"][H] * AS / HB, Vm=g["v"][H].astype(float), blk=np.clip(oc, 0, 26), I=I, idh=H, J=J, R=R * kpc, dv=dl, lmj=lm[J], r3=r3, vr=V[J, ax] - V[h, ax], vh=dz * VH, ver=ve[J] - ve[h], same=(g["upid"][h] == -1) & (g["upid"][J] == g["id"][h]) & (r3 < 1.3 * g["r"][h] * AS / HB), n=len(H)))
    return out, lim
def see(T, smp, o, r):
    """the survey's losses at one shell: every host of the box gets a redshift of the shell; of a pair closer than 55 arcsec one member is lost 55 times in 100, whichever; 10.5 in a hundred are lost anywhere (wfi4_loss.py; amendment A1). drop: hosts with an unseen heavier neighbour within 300 kpc are thrown out, as DESI's targets allow"""
    z = np.interp(r.random(T["n"]), *(lambda q: ((dc(q) ** 3 - dc(q[0]) ** 3) / (dc(q[-1]) ** 3 - dc(q[0]) ** 3), q))(np.linspace(*ZR[smp], 200))); th = T["R"] / (dc(z) / (1 + z) * 1e3)[T["I"]] * 206265; c = th < o["col"]; x = c & (T["lmj"] > LC[smp] - .1) & (r.random(len(c)) > o["got"]); first = r.random(len(c)) < .5; lost = np.zeros(T["n"], bool); lost[T["I"][x & first]] = True; gone = (x & ~first) | (r.random(len(c)) > o["meas"]); h_ = T["I"][gone & (T["lmj"] > T["lm"][T["I"]]) & (T["R"] < 300)] if o["drop"] else []; lost[h_] = True; return z, th, ~lost, ~gone
# ---------------------------------------------------------------- lone hosts, their pairs and the tables
def prep(T, smp, o, seen=None):
    lc = LC[smp] + o["dlc"]; I = T["I"]; n = T["n"]; th, okh, okp = (T["th"], ~T["miss"] & (T["z"] > ZR[smp][0]) & (T["z"] < ZR[smp][1]), np.ones(len(I), bool)) if seen is None else seen[1:]
    near = np.zeros(n, bool); near[I[(T["lmj"] - T["lm"][I] > -o["iso"]) & okp & (np.abs(T["dv"]) < o["W"])]] = True; ok = okh & ~near; dv = T["dv"] - o["shift"]; lim = okp & (T["lmj"] > lc) & (T["lmj"] <= T["lm"][I] - o["iso"]) & (np.abs(dv) < o["W"]); far = lim & (T["R"] > 700); K = np.bincount(I[lim & (T["R"] > 30) & (T["R"] < 500) & (th > o["col"])], minlength=n) - np.bincount(I[far], minlength=n) * (500 ** 2 - 900) / (1000 ** 2 - 700 ** 2)
    k = np.flatnonzero(lim & (T["R"] > o["R0"]) & (T["R"] < o["R1"]) & (th > o["col"]) & ok[I]); return dict(ok=ok, ib=np.searchsorted(MC, T["lm"], "right") - 1, K=K, k=k, I=I[k], b=vb(dv[k]), blk=T["blk"], n=n)
def hist(P, sel, NK, b=None, w=None):
    """pairs by block, star-mass class and speed; hosts and net company by block and class"""
    s = sel & P["ok"]; k = s[P["I"]]; I = P["I"][k]; Hh = np.bincount((P["blk"][I] * NB + P["ib"][I]) * nb + (P["b"] if b is None else b)[k], None if w is None else w[k], NK * NB * nb).reshape(NK, NB, nb).astype(float); c = P["blk"][s] * NB + P["ib"][s]; return Hh, np.bincount(c, minlength=NK * NB).reshape(NK, NB).astype(float), np.bincount(c, P["K"][s], NK * NB).reshape(NK, NB)
fit = lambda h: np.log(L.fith(h, 1500.)[0]) if h.sum() > 20 else np.nan
def jack(H):
    """ln speed by class, and with each block left out"""
    t = H.sum(0); return np.array([fit(x) for x in t]), np.array([[fit(t[c] - H[j, c]) for c in range(NB)] for j in range(len(H))])
def colour(T, P, m, share, r):
    """blue = the top share of the label at each star mass (0.15 dex): m None the simulation's own star formation, else light halo at equal star mass with strength m; satellites keep their own"""
    lm = T["lm"]; x = lm - 11; y = np.log10(T["Mv"]); c = T["cen"]
    if m is None: v = T["ss"].astype(float)
    else: d = y - np.polyval(np.polyfit(x[c], y[c], 2), x); v = np.where(c, -m * d / d[c].std() + np.sqrt(1 - m * m) * r.standard_normal(T["n"]), np.where(T["ss"] > -11, 9., -9.) + 1e-3 * r.standard_normal(T["n"]))
    b = np.zeros(T["n"], bool); j = np.clip(((lm - MC[0]) / .1).astype(int), 0, len(share) - 1)
    for i in range(len(share)): k = np.flatnonzero((j == i) & P["ok"]); b[k[v[k] > np.quantile(v[k], 1 - share[i])]] = True
    return b
def blueshare(T, P): j = np.clip(((T["lm"] - MC[0]) / .1).astype(int), 0, 10); return np.bincount(j[P["ok"]], ~T["red"][P["ok"]], 11) / np.maximum(np.bincount(j[P["ok"]], minlength=11), 1)
def lawbin(T, P, foot, N, o):
    """companions of the host's own halo moved as the law fed by N star masses plus the companions' stars would move them (WFI1's step)"""
    k = P["k"]; h = T["I"][k]; ms = 10. ** T["lm"]; r = np.maximum(T["r3"][k], 30.); sm = T["same"]; cs = np.bincount(T["I"][sm], 10. ** T["lmj"][sm], T["n"]); Mh = L.A.nfw(r, T["Mv"][h].astype(float), T["Rv"][h].astype(float), T["Vm"][h]) + ms[h]; f = np.sqrt(L.A.lawmass(r, N * ms[h] + cs[h] * np.minimum(r / T["Rv"][h], 1.), L.A.A0K[foot]) / Mh); dv = np.where(sm[k], T["vh"][k] + T["vr"][k] * f + T["ver"][k], T["dv"][k]) - o["shift"]; return vb(dv), (np.abs(dv) < 1500).astype(float)
