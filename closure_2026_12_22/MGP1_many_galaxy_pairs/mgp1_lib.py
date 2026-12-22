"""MGP1 library (FROZEN_CRITERIA.md, 57eb8ea79b): pairs in DESI and in the simulated universe, the speed fit, the replay with and without the clock's push. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, numpy as np; sys.dont_write_bytecode = True
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); SC = os.environ["MGP1_SCRATCH"]
for p in ("WFI2_same_average_company", "RBS1_red_blue_satellite_speeds"): sys.path.insert(0, os.path.join(UP, p))
import wfi2_lib as W2, rbs1_lib as R1
G = 4.30091727e-6; KPC = 3.0856775814913673e19; GYR = 3.15576e16 / (KPC / 1e3); H0, OM = 0.07, 0.3; OL = 1 - OM; A0 = {f: a * KPC / 1e6 for f, a in (("canonical", 9.3603e-11), ("alt", 1.1312e-10))}; FT = ("canonical", "alt"); C = 299792.458
RG = np.array([50., 100., 200., 350., 500.]); NRG = 4; V0 = 100.; MU = (0, 0.5, 0.76, 0.95, 2, 3.5, 6.3, 10); BASE = dict(third=.4, W=1000., zmax=.13, desi=False)
def m6(b, foot): R = 52.7 * (b / 1e10) ** (1 / 3); n = G * b / R ** 2; return (n / 2 + np.sqrt(n * n / 4 + n * A0[foot])) * R * R / G / b - 1            # rule 6's held halo over b (LGF1)
def scale(l1, l2): return V0 * ((10 ** l1 + 10 ** l2) / 10 ** 11.3) ** (1 / 3)
def lone(I, J, R, dv, lm, cand, third, W, bad):
    """pairs from a neighbour table (I < all candidates' neighbours J, both directions present). cand: may be a member; bad: member with an unmeasured neighbour, given as lowest lone limit per galaxy (log mass or -mag handled by the caller)"""
    k = cand[I] & cand[J] & (I < J) & (R >= RG[0]) & (R < RG[-1]) & (np.abs(lm[I] - lm[J]) <= .5) & (np.abs(dv) < W); a, b, r, v = I[k], J[k], R[k], dv[k]; lo = np.minimum(lm[a], lm[b]); n = len(lm); o = np.argsort(I, kind="stable"); st = np.searchsorted(I[o], np.arange(n + 1)); Js, near = J[o], np.abs(dv[o]) < 1500; keep = np.ones(len(a), bool)
    for t in range(len(a)):
        for x, y in ((a[t], b[t]), (b[t], a[t])):
            s = slice(st[x], st[x + 1]); q = Js[s][near[s]]
            if np.any(lm[q[q != y]] > lo[t] - third): keep[t] = False
        if bad(a[t], b[t]): keep[t] = False
    return a[keep], b[keep], r[keep], v[keep]
def desi(shift=0., **kw):
    o = dict(BASE, **kw); c = R1.catalogue(); g = np.flatnonzero(c["meas"] & (c["z"] > .012) & (c["z"] < o["zmax"] + .01) & (c["lm"] > 10.6 - o["third"])); u, z, lm, DA = c["u"][g], c["z"][g].copy(), c["lm"][g], c["DA"][g]; cand = (z > .02) & (z < o["zmax"]) & (lm >= 10.6) & (lm < 11.4)
    from astropy.io import fits
    fl = np.array(fits.open(os.path.join(R1.REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data["Z_ASSIGNED_FLAG"]).astype(int)[g]; un = np.flatnonzero(~c["meas"]); TU = cKDTree(c["u"][un]); T = cKDTree(u); h = np.flatnonzero(cand); nb = T.query_ball_point(u[h], 1. / DA[h], workers=4); n = np.array([len(x) for x in nb]); I = np.repeat(h, n); J = np.concatenate([np.array(x, int) for x in nb]); k = I != J; I, J = I[k], J[k]; dv = C * (z[J] - z[I]) / (1 + z[I]); R = np.sqrt(((u[J] - u[I]) ** 2).sum(1)) * DA[I] * 1e3; ap = c["ap"][g]; mb = np.full(len(g), 99.)
    for t, x in zip(h, TU.query_ball_point(u[h], .3 / DA[h], workers=4)): mb[t] = c["ap"][un[x]].min() if len(x) else 99.
    if shift: dv = dv + np.where(I < J, shift, -shift)                    # every pair pulled apart in redshift: only chance pairs can remain
    k = np.abs(dv) < 1500
    a, b, r, v = lone(I[k], J[k], R[k], dv[k], lm, cand, o["third"], o["W"], lambda a, b: min(mb[a], mb[b]) <= max(ap[a], ap[b])); q = c["q"][g]
    keep = (fl[a] == 0) & (fl[b] == 0) if o["desi"] else np.ones(len(a), bool); return dict(R=r[keep], dv=v[keep], l1=lm[a][keep], l2=lm[b][keep], z=z[a][keep], red=((q[a] == 1).astype(int) + (q[b] == 1))[keep], W=o["W"])
def simbase():
    p = SC + "/simbase.npz"
    if not os.path.exists(p):
        g = W2.simcat(); sc = W2.scales(g); x = np.log10(g["obs_sm"].astype(float)); lm = .5 * (W2.remap(x, sc["near"]) + W2.remap(x, sc["far"])); k = lm > 9.95; g = g[k]; a, h = .842842, .678
        np.savez(p + ".tmp.npz", P=g["pos"][:, :3], V=g["pos"][:, 3:], lm=lm[k], M=g["m"] / h, Rv=g["r"] * a / h, cen=g["upid"] == -1, ssfr=np.log10(np.maximum(g["obs_sfr"], 1e-6)) - x[k]); os.replace(p + ".tmp.npz", p)
    z = np.load(p); return {k: z[k] for k in z.files}
a_, h_, OmS = .842842, .678, .307; HZ = 100 * h_ * math.sqrt(OmS / a_ ** 3 + 1 - OmS) / 1e3; K2 = 1e3 * a_ / h_; BOX = 250.                 # HZ km/s per physical kpc, K2 kpc per box unit
def sim(seed=1, **kw):
    """the simulated sky through the same rules: three lines of sight, one galaxy in five unmeasured, 15 km/s error"""
    o = dict(BASE, **kw); g = simbase(); rng = np.random.default_rng(seed); lm, out = g["lm"].astype(float), []; ms = rng.random(len(lm)) < .804
    for ax in range(3):
        e = [0, 1, 2]; e.remove(ax); X = g["P"][:, e] % BOX; s = (g["P"][:, ax] + g["V"][:, ax] / (HZ * K2)) % BOX; rp = 1000. / K2; k_ = rp / (1500. / (HZ * K2)); Lz = BOX * k_; Q = np.c_[np.minimum(X, BOX * (1 - 1e-6)), np.minimum(s * k_, Lz * (1 - 1e-6))]
        def tab(H, S, rad):
            T = cKDTree(Q[S], boxsize=[BOX, BOX, Lz]); nb = T.query_ball_point(Q[H], rad * 1.4143, workers=4); n = np.array([len(x) for x in nb]); I = np.repeat(H, n); J = S[np.concatenate([np.array(x, int) for x in nb])]; dx = X[J] - X[I]; dx -= BOX * np.round(dx / BOX); R = np.sqrt((dx ** 2).sum(1)) * K2; dl = s[J] - s[I]; dl -= BOX * np.round(dl / BOX); k = I != J; return I[k], J[k], R[k], dl[k] * HZ * K2
        cand = ms & (lm >= 10.6) & (lm < 11.4); H = np.flatnonzero(cand); I, J, R, dv = tab(H, np.flatnonzero(ms & (lm > 10.6 - o["third"])), rp); er = rng.normal(0, 15 / 2 ** .5, len(lm)); dv = dv + er[J] - er[I]; k = (R < 1000) & (np.abs(dv) < 1500); I, J, R, dv = I[k], J[k], R[k], dv[k]
        Iu, Ju, Ru, du = tab(H, np.flatnonzero(~ms), .5 * rp); mb = np.full(len(lm), -9.); k = Ru < 300; np.maximum.at(mb, Iu[k], lm[Ju[k]]); a, b, r, v = lone(I, J, R, dv, lm, cand, o["third"], o["W"], lambda a, b: max(mb[a], mb[b]) >= min(lm[a], lm[b]))
        d = g["P"][b] - g["P"][a]; d -= BOX * np.round(d / BOX); out.append(dict(R=r, dv=v, l1=lm[a], l2=lm[b], d=np.sqrt((d ** 2).sum(1)) * K2, a=a, b=b, red=(g["ssfr"][a] < -11).astype(int) + (g["ssfr"][b] < -11)))
    return dict({k: np.concatenate([x[k] for x in out]) for k in out[0]}, W=o["W"])
def weights(S, D):
    """simulated pairs weighted to DESI's distribution of total star mass, 0.2 dex, inside each ring"""
    f = lambda T: np.clip(((np.log10(10 ** T["l1"] + 10 ** T["l2"]) - 10.8) / .2).astype(int), 0, 5) + 6 * np.digitize(T["R"], RG[1:-1]); a, b = np.bincount(f(D), minlength=24), np.bincount(f(S), minlength=24); return np.divide(a, b, out=np.zeros(24), where=b > 0)[f(S)]
def widths(T, w=None, nb=0, seed=0):
    """Gaussian width per ring at the scale of 10^11.3 Msun in stars, km/s (first row real, then nb bootstrap draws), and floor shares"""
    w = np.ones(len(T["R"])) if w is None else w; rng = np.random.default_rng(seed); V = scale(T["l1"], T["l2"]); s, f = np.zeros((nb + 1, NRG)), np.zeros((nb + 1, NRG))
    for r in range(NRG):
        k = (T["R"] >= RG[r]) & (T["R"] < RG[r + 1]) & (w > 0); n = k.sum(); ww = np.concatenate([w[k][None], w[k] * np.array([np.bincount(rng.integers(0, n, n), minlength=n) for _ in range(nb)]).reshape(nb, n)]); a, b = R1.fit(T["dv"][k] / V[k], V[k], T["W"], ww / ww.mean(), np.zeros(n, int), 1); s[:, r], f[:, r] = a * V0, b[:, 0]
    return s, f
# ---- the replay
def truepairs():
    """simulated pairs, each the other's nearest galaxy of its size (log star mass above 10.6, at most 0.5 dex apart), within 4 Mpc, no third galaxy above the lighter less 0.4 dex within 1 Mpc of either"""
    p = SC + "/truepairs.npz"
    if not os.path.exists(p):
        g = simbase(); lm = g["lm"].astype(float); H = np.flatnonzero((lm >= 10.6) & (lm < 11.4)); T = cKDTree(g["P"][H] % BOX, boxsize=BOX); d, j = T.query(g["P"][H] % BOX, k=12, distance_upper_bound=4000 / K2); nn = np.full(len(H), -1); dd = np.full(len(H), 9e9)
        for c in range(11, 0, -1): jj = j[:, c]; ok = jj < len(H); ok[ok] &= np.abs(lm[H[ok]] - lm[H[jj[ok]]]) <= .5; nn[ok], dd[ok] = jj[ok], d[ok, c]
        i = np.arange(len(H)); m = nn >= 0; m[m] &= nn[nn[m]] == i[m]; m &= i < nn; a, b = H[i[m]], H[nn[m]]; S = np.flatnonzero(lm > 10.2); T3 = cKDTree(g["P"][S] % BOX, boxsize=BOX); lo = np.minimum(lm[a], lm[b]); keep = np.ones(len(a), bool)
        for x, y in ((a, b), (b, a)):
            for t, q in enumerate(T3.query_ball_point(g["P"][x] % BOX, 1000 / K2)): q = S[q]; keep[t] &= not np.any(lm[q[(q != x[t]) & (q != y[t])]] > lo[t] - .4)
        a, b = a[keep], b[keep]; r = g["P"][b] - g["P"][a]; r -= BOX * np.round(r / BOX); r = r.astype(float) * K2; v = (g["V"][b] - g["V"][a]).astype(float) + HZ * r
        np.savez(p + ".tmp.npz", r=r, v=v, l1=lm[a], l2=lm[b], M1=g["M"][a].astype(float), M2=g["M"][b].astype(float), Rv1=g["Rv"][a].astype(float), Rv2=g["Rv"][b].astype(float)); os.replace(p + ".tmp.npz", p)
    z = np.load(p); return {k: z[k] for k in z.files}
_n = lambda x: np.log1p(x) - x / (1 + x)
def menc(M, Rv, d, c=9.): return M * _n(np.minimum(d / Rv, 6.) * c) / _n(c)
def pull(d, T, S, mu, foot, held, B, sign=1.):
    """attraction of the pair over G/d^2, Msun. held: None = rule 6 cut at what can be held; a number = m everywhere"""
    m1, m2 = menc(T["M1"], T["Rv1"], d), menc(T["M2"], T["Rv2"], d); m1, m2 = np.maximum(m1, B[0]), np.maximum(m2, B[1])
    if not S: return m1 + m2
    Q1, Q2 = m1 - B[0], m2 - B[1]
    if held is None: h1 = np.minimum(B[2], d * np.sqrt(A0[foot] / (G * np.maximum(Q2, 1e6)))); h2 = np.minimum(B[3], d * np.sqrt(A0[foot] / (G * np.maximum(Q1, 1e6))))
    else: h1 = h2 = np.full(len(d), float(held))
    x = mu / 1e3 * d; return m1 + m2 - sign * (1 + x) * np.exp(-x) * (Q1 * h2 / (1 + h2) + Q2 * h1 / (1 + h1))
def run(T, t, ton=0., mu=None, foot="canonical", held=None, dt=.002, sign=1., lam=1., back=False, eps=5.):
    """leapfrog for t Gyr; the push acts from ton Gyr after the start. back: run the clock backwards (no push)"""
    b1, b2 = 1.3 * 10 ** T["l1"], 1.3 * 10 ** T["l2"]; B = (b1, b2, m6(b1, foot), m6(b2, foot)); r, v = T["r"].copy(), T["v"].copy() * (-1 if back else 1); n = int(round(t / dt)); h = t / n * GYR
    def acc(r, S): d = np.sqrt((r * r).sum(1)); return r * (-G * pull(d, T, S, mu, foot, held, B, sign) / (d * d + eps * eps) / d + lam * OL * H0 ** 2 )[:, None]
    on = lambda i: mu is not None and i * t / n >= ton - 1e-9; a = acc(r, on(0))
    for i in range(n): v += .5 * h * a; r += h * v; a = acc(r, on(i + 1)); v += .5 * h * a
    return dict(T, r=r, v=v * (-1 if back else 1))
def project(T, nd=6, seed=5, W=1000.):
    """nd random directions: a pair table for widths()"""
    rng = np.random.default_rng(seed); out = []; d2 = (T["r"] ** 2).sum(1)
    for _ in range(nd):
        u = rng.normal(size=T["r"].shape); u /= np.sqrt((u * u).sum(1))[:, None]; z = (T["r"] * u).sum(1); vz = (T["v"] * u).sum(1) + rng.normal(0, 15, len(z)); R = np.sqrt(np.maximum(d2 - z * z, 0)); k = (R >= RG[0]) & (R < RG[-1]) & (np.abs(vz) < W); out.append((R[k], vz[k], T["l1"][k], T["l2"][k]))
    return dict(zip(("R", "dv", "l1", "l2"), map(np.concatenate, zip(*out))), W=W)
TS = 4.2
def grade(lnD, sD, lnp, sA=.12):
    """least chi-square over ln A of ln D = ln p + ln A, prior 0 +- sA, each ring's error with 0.05 added"""
    e2 = sD ** 2 + .05 ** 2; x = lnD - lnp; A = (x / e2).sum() / ((1 / e2).sum() + 1 / sA ** 2); return math.sqrt(((x - A) ** 2 / e2).sum() + (A / sA) ** 2), A
word = lambda s: "RULED OUT" if s >= 5 else "STRAINED" if s >= 3 else "ALLOWED"
