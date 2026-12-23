"""CLF5 step 1: lone galaxies on KiDS-Legacy north and equally lone simulated ones with the light bending of all other halos round them. Counts only, no shear.
python3 -B clf5_lenses.py -> lenses.npz, company.npz (outside git), clf5_lenses.out. Needs WGH1_TREE, MGP1_SCRATCH."""
from clf5_lib import *; sys.path.insert(0, os.environ["WGH1_TREE"]); from mgp1_lib import W2, R1, cKDTree, BOX, K2, HZ
assert W2.AREA == 2680. and "mss1" in os.path.realpath(os.path.join(R1.REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits")); C = 299792.458; L = []
def P(s): print(s, flush=True); L.append(s)
from astropy.io import fits
# ---- the real sky
c = R1.catalogue(); D = fits.open(os.path.join(R1.REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; ra, de = np.array(D["RA"], float), np.array(D["DEC"], float)
z, lm, ap, ms, u, DA = (c[k] for k in ("z", "lm", "ap", "meas", "u", "DA")); S = np.load(os.path.join(EXT, "fsk1", "sky.npz")); H = S["FRESH"] | S["OLD"]; i, j = np.floor((ra - 120) / .1).astype(int), np.floor((de + 7) / .1).astype(int); on = (i >= 0) & (i < 1250) & (j >= 0) & (j < 140); on[on] = H[i[on], j[on]]; fr = np.zeros(len(ra), bool); fr[on] = S["FRESH"][i[on], j[on]]
h = np.flatnonzero(on & ms & (z > .05) & (z < .25) & (ap < 18.5) & (lm >= BE[0]) & (lm < BE[-1])); sp = np.flatnonzero(ms & (z > .03) & (z < .27) & (np.abs(de) < 9)); un = np.flatnonzero(~ms & (np.abs(de) < 9)); T, TU = cKDTree(u[sp]), cKDTree(u[un]); big = np.full(len(h), -9.); bri = np.full(len(h), 99.)
for t, (k, v, y) in enumerate(zip(h, T.query_ball_point(u[h], 1 / DA[h], workers=4), TU.query_ball_point(u[h], .3 / DA[h], workers=4))):
    n = sp[np.array(v, int)]; n = n[(n != k) & (np.abs(C * (z[n] - z[k]) / (1 + z[k])) < 1500)]; big[t] = lm[n].max() - lm[k] if len(n) else -9.
    if len(y): bri[t] = ap[un[np.array(y, int)]].min() - ap[k]
lone, l6 = (big <= -.4) & (bri > 1), (big <= -.6) & (bri > 1); P(f"candidates {len(h):,}; lone by the rule {lone.sum():,}; with 0.6 dex {l6.sum():,}"); k = lone; h, l6 = h[k], l6[k]; b = np.digitize(lm[h], BE) - 1; red = c["q"][h] == 1
for x in range(NB): q = b == x; P(f"bin {BE[x]}-{BE[x+1]}: {q.sum():6,} lenses, red {(q & red).sum():6,}, 0.6 dex {(q & l6).sum():6,}, fresh sky {(q & fr[h]).sum():6,}, median z {np.median(z[h][q]):.3f}, mean star mass 10^{np.log10(np.mean(10 ** lm[h][q])):.3f}")
np.savez(OUTD + "/lenses.npz", h=h, ra=ra[h], de=de[h], z=z[h], lm=lm[h], red=red, fresh=fr[h], l6=l6, b=b)
# ---- the simulated universe: MGP1's base, kept down to what the 0.6 dex rule needs
g = W2.simcat(); sc = W2.scales(g); x = np.log10(g["obs_sm"].astype(float)); sl = .5 * (W2.remap(x, sc["near"]) + W2.remap(x, sc["far"])); P(f"simulated star masses on DESI's scale reach down to {sl.min():.2f}"); k = sl > 9.69; g, sl = g[k], sl[k]; a, hh = .842842, .678
X = g["pos"][:, :3].astype(float) % BOX; V = g["pos"][:, 3:].astype(float); M = (g["m"] / hh).astype(float); Rv = (g["r"] * a / hh).astype(float); cen = g["upid"] == -1; n = len(sl); P(f"radius of a simulated halo: {np.median(Rv[cen] / (M[cen] / 1e12) ** (1/3)):.1f} kpc at 1e12 Msun, spread {np.std(Rv[cen] / (M[cen] / 1e12) ** (1/3)):.2f}"); RV12 = float(np.median(Rv[cen] / (M[cen] / 1e12) ** (1/3)))
wr = lambda v: v - BOX * np.round(v / BOX); host = np.arange(n); CE, st = np.flatnonzero(cen), np.flatnonzero(~cen); hv = CE[M[CE] > 10 ** 11.8]; dd, jj = cKDTree(X[hv], boxsize=BOX).query(X[st], k=8, distance_upper_bound=2500 / K2); j2 = np.where(jj < len(hv), jj, 0); f = np.where(jj < len(hv), dd * K2 / Rv[hv[j2]], 99.); bb = f.argmin(1); ok = f[np.arange(len(st)), bb] < 1.5; host[st[ok]] = hv[j2[np.arange(len(st)), bb]][ok]; P(f"simulated galaxies {n:,}; satellites with a host found {ok.mean():.3f}")
# projected NFW, averaged over a circle whose centre lies s off the halo: table in units of the scale radius
nf = lambda y: np.log1p(y) - y / (1 + y)
def sg(y): y = np.maximum(y, 1e-6); y = np.where(np.abs(y - 1) < 1e-4, 1.0001, y); s = np.sqrt(np.abs(y * y - 1)); return (1 - np.where(y < 1, np.arccosh(1 / np.minimum(y, 1)), np.arccos(1 / np.maximum(y, 1))) / s) / (y * y - 1)
LR = np.geomspace(3, 1000, 72); lq = np.linspace(math.log(3 / 900), math.log(1000 / 4.), 260); ls = np.linspace(math.log(1e-2), math.log(2600 / 4.), 300); ph = (np.arange(720) + .5) * np.pi / 720; TB = np.array([np.log(sg(np.sqrt(np.maximum(np.exp(2 * lq)[:, None] + math.exp(2 * s) - 2 * np.exp(lq + s)[:, None] * np.cos(ph), 1e-10))).mean(1)) for s in ls]); print("table", TB.shape, flush=True)
cM = lambda m: 9 * (m / 1e12) ** -.1
def add(out, w, m, r, s, own):
    """add the circle-averaged surface density of halos (m, r) at distance s (kpc) to rows own of out, weight w"""
    cc = cM(m); rs = r / cc; A = w * m / (2 * np.pi * rs ** 2 * nf(cc)); fs = np.clip((np.log(np.maximum(s, 1e-3) / rs) - ls[0]) / (ls[1] - ls[0]), 0, len(ls) - 1.001); i0 = fs.astype(int); a0 = fs - i0
    for t, R in enumerate(LR): fq = np.clip((np.log(R / rs) - lq[0]) / (lq[1] - lq[0]), 0, len(lq) - 1.001); q0 = fq.astype(int); b0 = fq - q0; v = (1 - a0) * ((1 - b0) * TB[i0, q0] + b0 * TB[i0, q0 + 1]) + a0 * ((1 - b0) * TB[i0 + 1, q0] + b0 * TB[i0 + 1, q0 + 1]); out[:, t] += np.bincount(own, A * np.exp(v), len(out))
W_ = np.exp(np.linspace(0, 1, 13)); NODE = np.array([np.linspace(ED[r], ED[r + 1], 13) for r in range(NR)])
def rings(Sg):
    """circle averages -> excess surface density averaged over each ring's area, Msun/pc^2"""
    f = Sg * LR ** 2; dl = np.diff(np.log(LR)); c0 = Sg[:, :1] * LR[0] ** 2 / 2; D_ = 2 * np.concatenate([c0, c0 + np.cumsum(.5 * (f[:, 1:] + f[:, :-1]) * dl, 1)], 1) / LR ** 2 - Sg; r = np.array([np.interp(np.log(NODE.ravel()), np.log(LR), d) for d in D_]).reshape(len(D_), NR, 13); return (r * NODE).sum(2) / NODE.sum(1) / 1e6
rng = np.random.default_rng(1); mz = rng.random(n) < W2.MEAS; out = {}; SG = {(q, x): [] for q in (0, 1) for x in range(NB)}; Ls = {(q, x): [] for q in (0, 1) for x in range(NB)}; sat = []; near = {(q, x): [] for q in (0, 1) for x in range(NB)}
for ax in range(3):
    e = [y for y in range(3) if y != ax]; Y = X[:, e]; s = (X[:, ax] + V[:, ax] / (HZ * K2)) % BOX; rp = 1000. / K2; k_ = rp / (1500. / (HZ * K2)); Lz = BOX * k_; Q = np.c_[np.minimum(Y, BOX * (1 - 1e-6)), np.minimum(s * k_, Lz * (1 - 1e-6))]; cd = np.flatnonzero(mz & (sl >= BE[0]) & (sl < BE[-1])); er = rng.normal(0, 15 / 2 ** .5, n)
    def largest(S_, rad, R1_, dvm):
        """star mass of the largest galaxy of the set S_ within R1_ kpc and dvm km/s, per candidate"""
        o = np.full(n, -9.); T_ = cKDTree(Q[S_], boxsize=[BOX, BOX, Lz])
        for p in range(0, len(cd), 4000):
            q = cd[p:p + 4000]; nb = T_.query_ball_point(Q[q], rad * 1.4143, workers=4); m_ = np.array([len(y) for y in nb]); I = np.repeat(q, m_); J = S_[np.concatenate([np.array(y, int) for y in nb])]; R = np.sqrt((wr(Y[J] - Y[I]) ** 2).sum(1)) * K2; dv = wr(s[J] - s[I]) * HZ * K2 + er[J] - er[I]; k = (I != J) & (R < R1_) & (np.abs(dv) < dvm); np.maximum.at(o, I[k], sl[J[k]])
        return o[cd]
    B1 = largest(np.flatnonzero(mz), rp, 1000., 1500.); B2 = largest(np.flatnonzero(~mz), rp, 300., 1500.); nb_ = cKDTree(Y[CE], boxsize=BOX)
    for q, lim in ((0, .4), (1, .6)):
        G = cd[(B1 <= sl[cd] - lim) & (B2 <= sl[cd] - .4)]
        for x in range(NB):
            g_ = G[(sl[G] >= BE[x]) & (sl[G] < BE[x + 1])]; tot = len(g_); g_ = g_[rng.permutation(tot)[:4000]]; o = np.zeros((len(g_), len(LR))); sh = host[g_] != g_; own = np.arange(len(g_))
            if sh.any(): hh_ = host[g_[sh]]; add(o, 1., M[hh_] - np.minimum(M[g_[sh]], .5 * M[hh_]), Rv[hh_], np.sqrt((wr(Y[hh_] - Y[g_[sh]]) ** 2).sum(1)) * K2, own[sh])
            v = nb_.query_ball_point(Y[g_], 2000 / K2, workers=4); m_ = np.array([len(y) for y in v]); I = np.repeat(own, m_); J = CE[np.concatenate([np.array(y, int) for y in v])]; k = (J != g_[I]) & (J != host[g_[I]]) & (np.abs(wr(X[J, ax] - X[g_[I], ax])) * K2 < 15000); I, J = I[k], J[k]; add(o, 1., M[J], Rv[J], np.sqrt((wr(Y[J] - Y[g_[I]]) ** 2).sum(1)) * K2, I)
            SG[q, x].append(o); Ls[q, x].append(sl[g_]); near[q, x].append((tot, sh.sum(), len(g_), np.median(M[g_])))
    print("axis", ax, flush=True)
CO, ECO = np.zeros((2, NB, NR)), np.zeros((2, NB, NR))
for q in (0, 1):
    for x in range(NB):
        o, l = np.concatenate(SG[q, x]), np.concatenate(Ls[q, x]); e = np.linspace(BE[x], BE[x + 1], 5); d = lm[h][(b == x) & (l6 if q else True)]; w = np.histogram(d, e)[0] / np.maximum(np.histogram(l, e)[0], 1); w = w[np.clip(np.digitize(l, e) - 1, 0, 3)]; m_ = rings((w @ o / w.sum())[None])[0]; bt = np.array([rings(((w * t) @ o / (w * t).sum())[None])[0] for t in (np.bincount(rng.integers(0, len(w), len(w)), minlength=len(w)) for _ in range(40))]); CO[q, x], ECO[q, x] = m_, bt.std(0); t = np.array(near[q, x]); P(f"company, rule {('0.4', '0.6')[q]} dex, bin {BE[x]}-{BE[x+1]}: {int(t[:, 0].sum()):6,} simulated lone, inside a larger halo {t[:, 1].sum() / t[:, 2].sum():.3f}, own halo {np.mean(t[:, 3]):.2e}; Msun/pc^2 by ring " + " ".join(f"{v:.2f}" for v in m_) + f"; error at 173, 325, 515 kpc {ECO[q, x][6]:.2f} {ECO[q, x][9]:.2f} {ECO[q, x][10]:.2f}")
np.savez(OUTD + "/company.npz", CO=CO, ECO=ECO, RV12=RV12); open(HERE + "/clf5_lenses.out", "w").write("\n".join(L) + "\n")
