#!/usr/bin/env python3
"""LVM1 blind second program: light side only. Own code, written from the frozen rules.
Stages: hosts | pairs | controls | unseal | checks   (run in that order; tables are kept in a scratch folder)
kappa = 1/2, 5.41 and L* are fitted numbers. The two footings are never pooled."""
import sys, os, json, tempfile
from pathlib import Path
for k in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import chi2
from scipy.interpolate import RegularGridInterpolator
from astropy.io import fits
import sel as S_

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
TMP = Path(os.environ["MSS2_TMP"]); LM = S_.LM; TMP.mkdir(parents=True, exist_ok=True)
SRC = REPO / "_external_data/fsk1/legacy_north.npy"
DESI = REPO / "_external_data/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits"
NZ = REPO.parent / ("_external_data/kl1_kids_legacy_2026_11_10/KiDS_Legacy_cosmic_shear_data_release/data/"
                    "KiDS_Legacy_xipm.fits")
G = 4.300917e-3            # pc (km/s)^2 / Msun
C = 299792.458
PC_M = 3.0856776e16
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
EDGES = np.array([60, 100, 160, 250.])                      # kpc, the three rings
SUB = np.concatenate([np.geomspace(EDGES[i], EDGES[i+1], 5)[:4] for i in range(3)] + [[250.]])  # 12 thin rings
RSUB = np.sqrt(0.5 * (SUB[1:]**2 + SUB[:-1]**2))
ZEDGE = np.array([0.1, 0.42, 0.58, 0.71, 0.90, 1.14, 2.0])
MBIAS = np.array([-0.023, -0.016, -0.011, 0.020, 0.030, 0.045])
CUTS = [0.2, 0.3]
NRAND = int(os.environ.get("MSS2_NRAND", "60"))      # R6
RTRUNC = 1000.
N_HAND = {   # red central, blue central; relative ranges from the headline
    "headline": {"canonical": (3.08, 1.28), "alt": (2.59, 1.07)},
    "one number slope": {"canonical": (2.86, 1.17), "alt": (2.40, 0.98)},
    "orbits beta -0.25": {"canonical": (3.40, 1.36), "alt": (2.87, 1.14)},
    "orbits beta +0.25": {"canonical": (2.69, 1.18), "alt": (2.26, 0.98)},
    "two-body force": {"canonical": (3.80, 1.58), "alt": (3.21, 1.33)},
    "pairs weighted": {"canonical": (4.05, 1.37), "alt": (3.42, 1.15)}}
RANGE = {"canonical": ((2.72, 3.53), (1.05, 1.59)), "alt": ((2.29, 2.98), (0.88, 1.33))}
if os.environ.get("MSS2_N"):            # MSS1: N from the speeds, measured again
    _n = json.load(open(os.environ["MSS2_N"])); N_HAND, RANGE = _n["N_HAND"], _n["RANGE"]
SLN = {k: [np.log(h / l) / (2 * 1.959964) for l, h in v] for k, v in RANGE.items()}
COL = ("red", "blue")

_z = np.linspace(0, 6, 60001); _e = 1 / np.sqrt(0.3 * (1 + _z)**3 + 0.7)
_chi = np.concatenate([[0], np.cumsum(0.5 * (_e[1:] + _e[:-1]) * np.diff(_z))]) * C / 70.  # Mpc
chi = lambda z: np.interp(z, _z, _chi)
DA = lambda z: chi(z) / (1 + z)
KSC = 4 * np.pi * G / C**2 * 1e6                               # with D in Mpc gives (Msun/pc^2)^-1


def sinv(zl, zs):
    return KSC * DA(zl) * np.clip(1 - chi(zl) / chi(zs), 0, None)


def unit(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]


# ------------------------------------------------------------------ hosts
def stage_hosts():
    d = fits.getdata(DESI, 1)
    ra, dec, z, M, m, fl, q, lm = [np.asarray(d[c]).astype(float) for c in
        ("RA", "DEC", "Z", "ABS_MAG_R", "APP_MAG_R", "Z_ASSIGNED_FLAG", "QUIESCENT", "LOGMSTAR")]; lm = LM.copy(); M = S_.ABSR; q = S_.Q.astype(float)
    meas = (fl == 0) | (fl == -1)
    xyz = unit(ra, dec)
    cand = np.where(meas & (lm >= 10.9) & (lm <= 11.3) & (z >= 0.02) & (z <= 0.25) & S_.HOST)[0]
    lone = np.ones(cand.size, bool); comp = np.zeros(cand.size, bool)
    um = np.where(~meas & np.isfinite(m))[0]; tu = cKDTree(xyz[um])
    mi = np.where(meas & (z > 0.01) & (z < 0.27))[0]
    for z0 in np.arange(0.02, 0.2501, 0.01):
        s = np.where((z[cand] >= z0) & (z[cand] < z0 + 0.01))[0]
        if not s.size: continue
        g = mi[(z[mi] > z0 - 0.007) & (z[mi] < z0 + 0.017)]
        t = cKDTree(xyz[g]); c = cand[s]
        rad = 1.0 / DA(z[c])
        nb = t.query_ball_point(xyz[c], 2 * np.sin(rad / 2), workers=1)
        nu = tu.query_ball_point(xyz[c], 2 * np.sin(0.15 / DA(z[c])), workers=1)
        for j, (a, b) in enumerate(zip(nb, nu)):
            i = c[j]; a = g[np.asarray(a, int)]; a = a[a != i]
            dv = np.abs(z[a] - z[i]) / (1 + z[i]) * C
            sep = np.linalg.norm(xyz[a] - xyz[i], axis=1) * DA(z[i])
            if np.any((dv < 1500) & S_.near(a, i)): lone[s[j]] = False
            elif len(b) and np.any(m[um[np.asarray(b, int)]] < m[i] + 1): lone[s[j]] = False
            comp[s[j]] = np.any((dv < 500) & (sep > 0.06) & (sep < 0.25))
    h = cand[lone]; comp = comp[lone]
    # usable KiDS-Legacy sky: 1.2 arcmin cells with at least 4 sources
    a = np.load(SRC, mmap_mode="r"); sr, sd = np.array(a[0]), np.array(a[1]); st = 0.02
    nx, ny = int((240 - 127) / st), int(8.4 / st)
    cnt = np.zeros(nx * ny, int)
    ix = ((sr - 127) / st).astype(int); iy = ((sd + 4.2) / st).astype(int)
    cnt = np.bincount(ix * ny + iy, minlength=nx * ny).reshape(nx, ny); ok = cnt >= 4
    def usable(r, dd):
        x = np.floor((r - 127) / st).astype(int); y = np.floor((dd + 4.2) / st).astype(int)
        g = (x >= 0) & (x < nx) & (y >= 0) & (y < ny); o = np.zeros(r.size, bool); o[g] = ok[x[g], y[g]]; return o
    area = ok.sum() * st**2
    on = usable(ra[h], dec[h])
    light = on & (z[h] >= 0.05) & (m[h] < 18.5)
    motion = z[h] <= 0.16
    mg = np.where(meas & (lm >= 11.3) & (lm <= 11.6) & (z > 0.1) & (z < 0.25))[0]; mg = mg[usable(ra[mg], dec[mg])]
    H = h[light]; rng = np.random.default_rng(20261222 + S_.SEED)
    need = H.size * NRAND; R = []
    cells = np.argwhere(ok); w = cells[:, 1]  # cells have equal ra, dec size; correct for cos(dec)
    p = np.cos(np.radians(-4.2 + (w + .5) * st)); p /= p.sum()
    pick = cells[rng.choice(len(cells), need, p=p)] + rng.random((need, 2))
    rr, rd = 127 + pick[:, 0] * st, -4.2 + pick[:, 1] * st
    pe = np.quantile(rr, np.linspace(0, 1, 21)[1:-1])      # 20 patches of equal usable area in RA
    par = np.tile(np.arange(H.size), NRAND)
    print(f"usable KiDS-Legacy north sky {area:.1f} deg2; candidates {cand.size}, lone {h.size}")
    for nm, qq in (("red", 1), ("blue", 0)):
        print(f"  {nm}: light hosts {(q[H]==qq).sum()} (z<0.16: {((q[H]==qq)&(z[H]<.16)).sum()}), "
              f"with companion z<0.16 {((q[H]==qq)&(z[H]<.16)&comp[light]).sum()}; motion side lone hosts all DESI {(motion&(q[h]==qq)).sum()}")
    np.savez(TMP / "hosts.npz", ra=ra[H], dec=dec[H], z=z[H], lm=lm[H], red=q[H] == 1, comp=comp[light],
             patch=np.searchsorted(pe, ra[H]), mo_lm=lm[h[motion]], mo_z=z[h[motion]], mo_red=q[h[motion]] == 1,
             mo_comp=comp[motion], rra=rr, rdec=rd, rpar=par, rpatch=np.searchsorted(pe, rr),
             gra=ra[mg], gdec=dec[mg], gz=z[mg], glm=lm[mg], area=area)


# ------------------------------------------------------------------ the law
def dsig_extra(M, R, a0, rt=RTRUNC):
    """excess surface density (Msun/pc^2) of the law's extra mass, cut at rt kpc; R in kpc"""
    a = a0 * PC_M / 1e6; rM = np.sqrt(G * M / a) / 1e3          # kpc
    dM = lambda r: M * (r / rM) / np.sqrt(0.25 + (r / rM)**2) / rM   # dM_extra/dr per kpc
    Mt = M * (np.sqrt(0.25 + (rt / rM)**2) - 0.5)
    L = np.sqrt(rt**2 - R**2); u = np.linspace(0, np.arcsinh(L / R), 1500); l = R * np.sinh(u); r = np.hypot(R, l)
    jac = R * np.cosh(u); T = lambda y: np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(u))
    Sig = 2 * T(dM(r) / (4 * np.pi * r**2) * jac)               # Msun/kpc^2
    out = T(dM(r) * (l / r) * (l / r) * jac)                    # dr = l/r dl; seen outside the cylinder
    return ((Mt - out) / (np.pi * R**2) - Sig) / 1e6


LMG = np.arange(10.2, 13.01, 0.05)
_tab = {}
def table(foot, rt=RTRUNC):
    if (foot, rt) not in _tab:
        _tab[foot, rt] = np.array([[dsig_extra(10**x, R, A0[foot], rt) for R in RSUB] for x in LMG])
    return _tab[foot, rt]


# ------------------------------------------------------------------ pairs
def stage_pairs():
    h = np.load(TMP / "hosts.npz"); a = np.load(SRC, mmap_mode="r")
    st = 1 / 60.
    s = np.array(a); row = np.floor((s[1] + 5) / st); key = row * 1000 + s[0]
    o = np.argsort(key); key = key[o]; s = s[:, o]; del o
    ra, dec, e1, e2, w, zb = s[0], s[1], s[2], -s[3], s[4], s[5]     # e2 flipped
    tb = np.clip(np.searchsorted(ZEDGE, zb, side="left") - 1, 0, 5)
    print("tomographic bin from Z_B equals the catalogue's:", float(np.mean(tb + 1 == s[7])))
    cs = chi(zb)
    nz = fits.getdata(NZ, "NZ_SOURCE"); zm = np.asarray(nz["Z_MID"], float)
    zg = np.linspace(0.04, 0.26, 111)
    SB = np.array([[np.sum(nz[f"BIN{b+1}"] * sinv(x, zm)) / np.sum(nz[f"BIN{b+1}"]) for b in range(6)] for x in zg])
    pl = {}
    fine = np.geomspace(55, 260, 40)
    for f in A0:
        t = np.array([[dsig_extra(10**x, R, A0[f]) + 10**x / (np.pi * R**2 * 1e6) for R in fine] for x in LMG[10:30]])
        pl[f] = RegularGridInterpolator((LMG[10:30], np.log(fine)), np.log(t))

    def run(cra, cdec, cz, clm=None, name=""):
        n = cra.size; Q = ["W", "T", "X", "Q", "TN", "NP", "PC", "PA"]
        out = np.zeros((len(Q), 2, n, 12), np.float32)
        for i0 in range(0, n, 4000):
            I = np.arange(i0, min(n, i0 + 4000)); da = DA(cz[I]) * 1e3; th = np.degrees(250. / da)
            r0 = np.floor((cdec[I] - th + 5) / st).astype(int); r1 = np.floor((cdec[I] + th + 5) / st).astype(int)
            nr = r1 - r0 + 1; L = np.repeat(np.arange(I.size), nr)
            rw = np.repeat(r0, nr) + np.arange(nr.sum()) - np.repeat(np.cumsum(nr) - nr, nr)
            dr = 1.01 * th[L] / np.cos(np.radians(np.abs(cdec[I][L]) + th[L]))
            lo = np.searchsorted(key, rw * 1000 + cra[I][L] - dr); hi = np.searchsorted(key, rw * 1000 + cra[I][L] + dr)
            k = hi - lo; J = np.repeat(L, k); S = np.repeat(lo, k) + np.arange(k.sum()) - np.repeat(np.cumsum(k) - k, k)
            zl = cz[I][J]; g = zb[S] > zl + CUTS[0]; J, S, zl = J[g], S[g], zl[g]
            dx = (ra[S] - cra[I][J]) * np.cos(np.radians(0.5 * (dec[S] + cdec[I][J]))); dy = dec[S] - cdec[I][J]
            rr = np.radians(np.hypot(dx, dy)) * da[J]; b = np.searchsorted(SUB, rr, side="right") - 1
            g = (b >= 0) & (b < 12); J, S, zl, dx, dy, b, rr = [v[g] for v in (J, S, zl, dx, dy, b, rr)]
            r2 = dx**2 + dy**2; c2 = (dx**2 - dy**2) / r2; s2 = 2 * dx * dy / r2
            et = -(e1[S] * c2 + e2[S] * s2); ex = e1[S] * s2 - e2[S] * c2; etn = -(e1[S] * c2 - e2[S] * s2)
            cl = chi(cz[I])[J]; si = KSC * (cl / (1 + zl)) * (1 - cl / cs[S])
            u = (zl - zg[0]) / (zg[1] - zg[0]); iu = u.astype(int); u -= iu; B = tb[S]
            sb = (SB[iu, B] * (1 - u) + SB[iu + 1, B] * u) * (1 + MBIAS[B])
            ws = w[S] * si
            v = {"W": ws * si, "T": ws * et, "X": ws * ex, "Q": ws * sb, "TN": ws * etn, "NP": np.ones(J.size)}
            if clm is not None:
                P = np.c_[clm[I][J], np.log(rr)]
                v["PC"] = ws * sb * np.exp(pl["canonical"](P)); v["PA"] = ws * sb * np.exp(pl["alt"](P))
            for ic, cut in enumerate(CUTS):
                g = zb[S] > zl + cut; idx = (J * 12 + b)[g]
                for iq, qn in enumerate(Q):
                    if qn in v: out[iq, ic, I] = np.bincount(idx, v[qn][g], I.size * 12).reshape(-1, 12)
        print(f"  {name}: {n} centres, {out[5,0].sum()/n:.1f} sources each")
        return out
    np.savez(TMP / "pairs.npz", host=run(h["ra"], h["dec"], h["z"], h["lm"], "hosts"),
             rand=run(h["rra"], h["rdec"], h["z"][h["rpar"]], None, "randoms"),
             mass=run(h["gra"], h["gdec"], h["gz"], None, "massive"))


# ------------------------------------------------------------------ measuring
class Lane:
    def __init__(s):
        s.h = dict(np.load(TMP / "hosts.npz")); p = np.load(TMP / "pairs.npz")
        s.H, s.R, s.Mg = p["host"].astype(float), p["rand"].astype(float), p["mass"].astype(float)
        s.lmb = np.linspace(10.9, 11.3, 9)

    def target(s, red, comp=False, shift=0.):
        h = s.h; sel = np.ones(h["mo_lm"].size, bool) if not comp else h["mo_comp"]
        lm, z, r = h["mo_lm"][sel], h["mo_z"][sel], h["mo_red"][sel]
        hb = np.histogram(lm[~r], s.lmb)[0].astype(float)
        if not red: return hb / hb.sum()
        c = np.floor((lm - 10.9) / .1).clip(0, 3).astype(int) * 10 + np.floor((z - .02) / .02).clip(0, 6).astype(int)
        nb = np.bincount(c[~r], minlength=40).astype(float); nr = np.bincount(c[r], minlength=40)
        w = (nb / np.maximum(nr, 1))[c[r]]; hr = np.histogram(lm[r], s.lmb, weights=w)[0]
        return hr / hr.sum()

    def weights(s, red, zmax=1., comp=False, mode="motion"):
        h = s.h; g = (h["red"] == bool(red)) & (h["z"] < zmax)
        if comp: g &= h["comp"]
        w = np.zeros(g.size)
        if mode == "none": w[g] = 1; return w
        t = s.target(red, comp); b = np.clip(np.digitize(h["lm"], s.lmb) - 1, 0, 7)
        n = np.bincount(b[g], minlength=8); w[g] = (t / np.maximum(n, 1))[b[g]] * g.sum()
        return w

    def measure(s, w, cut=0, what="T", calib=True, randoms=True, boost=False):
        """per ring: signal, jackknife covariance, and the W-weighted host tables needed for the model"""
        iq = {"W": 0, "T": 1, "X": 2, "Q": 3, "TN": 4, "NP": 5, "canonical": 6, "alt": 7}
        rg = lambda a: a.reshape(a.shape[0], 3, 4).sum(2)
        ph, pr = s.h["patch"], s.h["rpatch"]; wr = w[s.h["rpar"]]
        acc = lambda a, ww, p: np.array([np.bincount(p, ww * a[:, j], 20) for j in range(3)]).T
        T, W, Q = [acc(rg(s.H[iq[k], cut]), w, ph) for k in (what, "W", "Q")]
        planted = what in A0
        Tr = acc(rg(s.R[iq["T" if planted else what], cut]), wr, pr); Wr = acc(rg(s.R[0, cut]), wr, pr)
        nh, nr = np.bincount(ph, w, 20), np.bincount(pr, wr, 20)
        def est(k):
            t, ww, q, tr, r = [v[k].sum(0) for v in (T, W, Q, Tr, Wr)]
            B = (ww / nh[k].sum()) / (r / nr[k].sum())
            D = t / ww * (B if boost else 1) - (0 if planted or not randoms else tr / r)
            return D * (ww / q if calib else 1), B, ww / q
        al = np.arange(20); D, B, F = est(al)
        J = np.array([est(al[al != k])[0] for k in al]); d = J - J.mean(0)
        return dict(D=D, C=19 / 20 * d.T @ d, B=B, F=F, J=J, w=w, cut=cut)

    def model(s, m, N, foot, rt=RTRUNC):
        """D1, D0 for the hosts of measurement m with M = N x star mass (N may be an array)"""
        key = id(m["w"]), m["cut"]
        x = s.h["lm"]; g = m["w"] > 0
        W = s.H[0, m["cut"]][g] * m["w"][g, None]; xg = x[g]
        # reduce to a fine histogram in star mass: exact enough at 0.002 dex
        if "_red" not in m:
            e = np.arange(10.9, 11.3021, 0.002); i = np.clip(np.digitize(xg, e) - 1, 0, e.size - 1)
            m["_red"] = e + .001, np.array([np.bincount(i, W[:, j], e.size) for j in range(12)]).T
        xc, WW = m["_red"]; t = table(foot, rt); out1, out0 = [], []
        wr = WW.reshape(-1, 3, 4).sum((0, 2))
        for n in np.atleast_1d(N):
            y = xc + np.log10(n)
            ex = np.array([np.interp(y, LMG, t[:, j]) for j in range(12)]).T; pt = 10**y[:, None] / (np.pi * RSUB**2 * 1e6)
            out0.append((WW * pt).reshape(-1, 3, 4).sum((0, 2)) / wr)
            out1.append(out0[-1] + (WW * ex).reshape(-1, 3, 4).sum((0, 2)) / wr)
        return np.array(out1), np.array(out0)


def fit(D, C, D1, D0, use=(0, 1, 2)):
    u = list(use); Ci = np.linalg.inv(C[np.ix_(u, u)]); x = (D1 - D0)[..., u]; y = (D - D0)[..., u]
    den = np.einsum("...i,ij,...j", x, Ci, x)
    return np.einsum("...i,ij,...j", x, Ci, y) / den, 1 / np.sqrt(den)


_g = (np.arange(200) + .5) / 200
from scipy.stats import norm
GD = norm.ppf(_g)          # 200 even draws of a unit Gaussian


def f_colour(L, m, N, sl, foot, use=(0, 1, 2), rt=RTRUNC, D=None, C=None):
    D = m["D"] if D is None else D; C = m["C"] if C is None else C
    D1, D0 = L.model(m, N, foot, rt); f, e = fit(D, C, D1[0], D0[0], use)
    E1, E0 = L.model(m, N * np.exp(sl * GD), foot, rt); fd, _ = fit(D, C, E1, E0, use)
    return float(f), float(e), float(np.std(fd))


def word(f, s):
    if f - 2 * s > .5 and abs(f - 1) <= 2 * s: return "LIGHT FEELS IT TOO"
    if f + 2 * s < 1: return "LIGHT FEELS LESS"
    if f - 2 * s > 1: return "LIGHT FEELS MORE"
    return "CANNOT TELL"


def joint(L, ms, foot, Nkey="headline", **k):
    r = [f_colour(L, ms[c], N_HAND[Nkey][foot][i], SLN[foot][i], foot, **k) for i, c in enumerate(COL)]
    f = np.array([x[0] for x in r]); s = np.array([np.hypot(x[1], x[2]) for x in r]); w = 1 / s**2
    fj, sj = float((f * w).sum() / w.sum()), float(w.sum()**-.5)
    return dict(red=r[0], blue=r[1], f=fj, s=sj, word=word(fj, sj))


def line(n, j):
    return (f"  {n:34s} red {j['red'][0]:6.2f} (shear {j['red'][1]:.2f}, N {j['red'][2]:.2f})  blue {j['blue'][0]:6.2f} "
            f"(shear {j['blue'][1]:.2f}, N {j['blue'][2]:.2f})  joint {j['f']:5.2f} +- {j['s']:.2f}  {j['word']}")


def stage_controls(L, quiet=False):
    p = (lambda *a: None) if quiet else print
    res = {}
    base = {c: L.measure(L.weights(i == 0)) for i, c in enumerate(COL)}
    p("CONTROLS (tangential signal of the hosts not printed)")
    # law check: deep limit is V^2/(4 G R)
    M, R = 1e11, 60.; a = A0["canonical"] * PC_M / 1e6
    p(f"  law: extra signal at 60 kpc for 1e11 Msun with a very far edge, over V^4 = G M a0 isothermal value: "
      f"{dsig_extra(M, R, A0['canonical'], 1e5) / (np.sqrt(G*M*a)/(4*G*R*1e3)):.4f} (below 1: not yet deep)")
    pg = np.clip(((L.h["gra"] - 129) / 110 * 20).astype(int), 0, 19)
    for nm, i in (("e2 flipped", 1), ("e2 not flipped", 4), ("cross, e2 flipped", 2)):
        t, w = [np.array([np.bincount(pg, L.Mg[k, 0][:, 4*j:4*j+4].sum(1), 20) for j in range(3)]).T for k in (i, 0)]
        D = t.sum(0) / w.sum(0); J = (t.sum(0) - t) / (w.sum(0) - w); e = np.sqrt(19/20*((J-J.mean(0))**2).sum(0))
        p(f"  massive galaxies ({len(pg)}), {nm}: " + ", ".join(f"{x:.2f}+-{y:.2f}" for x, y in zip(D, e)))
        res["massive " + nm] = [D.tolist(), e.tolist()]
    for i, c in enumerate(COL):
        for ft in A0:
            pm = L.measure(L.weights(i == 0), what=ft); D1, D0 = L.model(pm, 1., ft)
            f, _ = fit(pm["D"], base[c]["C"], D1[0], D0[0]); res[f"KA1 {c} {ft}"] = float(f)
            p(f"  KA1 planted N = 1, {c} {ft}: f = {f:.4f}  {'PASS' if abs(f-1)<.01 else 'FAIL'}")
        x = L.measure(L.weights(i == 0), what="X"); c2 = float(x["D"] @ np.linalg.solve(x["C"], x["D"])); pv = float(chi2.sf(c2, 3))
        base[c]["Cx"] = x["C"]; res[f"KA2 {c}"] = pv
        p(f"  KA2 cross shear {c}: " + ", ".join(f"{a:.2f}+-{b:.2f}" for a, b in zip(x["D"], np.sqrt(np.diag(x["C"])))) +
          f"  chi2 {c2:.2f}/3 p {pv:.3f}  {'PASS' if pv > .001 else 'FAIL'}")
        p(f"      sources over randoms (boost) {np.round(base[c]['B'],3)}, calibration factor {np.round(base[c]['F'],3)}")
    # KA3: star masses up by 0.15 dex everywhere; the speeds then give N down by the same factor
    sh = 10**.15; o = L.h["lm"].copy(); ob = L.lmb
    for ft in A0:
        d = []
        for i, c in enumerate(COL):
            D1, D0 = L.model(base[c], N_HAND["headline"][ft][i], ft)
            m2 = dict(base[c]); m2["_red"] = (base[c]["_red"][0] + .15, base[c]["_red"][1])
            E1, E0 = L.model(m2, N_HAND["headline"][ft][i] / sh, ft); d.append(float(np.abs(np.r_[E1 - D1, E0 - D0]).max()))
        p(f"  KA3 {ft}: labels +0.15 dex, N down by 0.15 dex: model changes by at most {max(d):.1e} Msun/pc2, so f does not move. "
          "Trivial here: only N x star mass enters")
    rng = np.random.default_rng(77 + S_.SEED); nt = 4000
    for ft in A0:
        for truth in (1, 0):
            fs, ss = [], []
            for i, c in enumerate(COL):
                N, sl, m = N_HAND["headline"][ft][i], SLN[ft][i], base[c]; Cx = m["Cx"]
                nn = N * np.exp(sl * GD); E1, E0 = L.model(m, nn, ft); D1, D0 = L.model(m, N, ft); k = rng.integers(0, 200, nt)
                D = E0[k] + truth * (E1 - E0)[k] + rng.multivariate_normal(np.zeros(3), Cx, nt)
                f, e = fit(D, Cx, D1[0], D0[0]); fd = np.array([fit(D, Cx, E1[j], E0[j])[0] for j in range(0, 200, 5)])
                fs.append(f); ss.append(np.hypot(e, fd.std(0)))
            fs, w = np.array(fs), 1 / np.array(ss)**2; fj = (fs * w).sum(0) / w.sum(0); sj = w.sum(0)**-.5
            wd = [word(a, b) for a, b in zip(fj, sj)]; sh_ = {k: wd.count(k) / nt for k in sorted(set(wd))}
            want = "LIGHT FEELS IT TOO" if truth else "LIGHT FEELS LESS"
            good = max(sh_, key=sh_.get) == want; res[f"twin {ft} f={truth}"] = sh_
            p(f"  twin {ft} truth f = {truth}: mean f {fj.mean():.2f}, scatter {fj.std():.2f}, quoted error {sj.mean():.2f}; {sh_}  {'PASS' if good else 'FAIL'}")
    return base, res


def stage_unseal(L):
    base, ctl = stage_controls(L, True); R = {"controls": ctl}
    print("HEADLINE")
    for c in COL:
        m = base[c]; cc = m["C"] / np.sqrt(np.outer(np.diag(m["C"]), np.diag(m["C"])))
        print(f"  {c}: signal x calibration, Msun/pc2: " + ", ".join(f"{a:.2f}+-{b:.2f}" for a, b in zip(m["D"], np.sqrt(np.diag(m["C"])))) +
              f"; ring correlations {cc[0,1]:.2f} {cc[0,2]:.2f} {cc[1,2]:.2f}")
        R["signal " + c] = dict(D=m["D"].tolist(), err=np.sqrt(np.diag(m["C"])).tolist(), cov=m["C"].tolist())
        for ft in A0:
            i = COL.index(c); D1, D0 = L.model(m, N_HAND["headline"][ft][i], ft); f, _ = fit(m["D"], m["C"], D1[0], D0[0])
            r = m["D"] - D0[0] - f * (D1 - D0)[0]
            print(f"      {ft}: full {np.round(D1[0],2)}, Newton only {np.round(D0[0],2)}; chi2 of the fit {r @ np.linalg.solve(m['C'], r):.2f}/2")
    W = lambda **k: {c: L.weights(i == 0, **k) for i, c in enumerate(COL)}
    ME = lambda w, **k: {c: L.measure(w[c], **k) for c in COL}
    w0 = W(); wz = W(zmax=.16); wc = W(zmax=.16, comp=True)
    stress = [(k, base, dict(Nkey=k)) for k in N_HAND if k != "headline"]
    stress += [("no calibration factor", ME(w0, calib=False), {}), ("sources behind z + 0.3", ME(w0, cut=1), {}),
               ("hosts z below 0.16", ME(wz), {}), ("hosts with a companion, z < 0.16", ME(wc), {})]
    stress += [(f"ring {int(EDGES[i])}-{int(EDGES[i+1])} left out", base, dict(use=tuple(j for j in range(3) if j != i))) for i in range(3)]
    inf = {c: dict(base[c], C=base[c]["C"] * 19 / 15) for c in COL}
    rep = [("boost applied", ME(w0, boost=True), {}), ("no randoms", ME(w0, randoms=False), {}),
           ("no star-mass weights", ME(W(mode="none")), {}), ("covariance x 19/15 (Hartlap)", inf, {}),
           ("diagonal covariance", {c: dict(base[c], C=np.diag(np.diag(base[c]["C"]))) for c in COL}, {}),
           ("halo edge 500 kpc", base, dict(rt=500.)), ("halo edge 2000 kpc", base, dict(rt=2000.))]
    for ft in A0:
        h = joint(L, base, ft); print(f"FOOTING {ft}\n" + line("HEADLINE", h)); fr = []; R[ft] = {"headline": h, "stress": {}, "reported": {}}
        for n, m, k in stress:
            j = joint(L, m, ft, **k); R[ft]["stress"][n] = j; print(line(n, j)); fr += [n] * (j["word"] != h["word"])
        print("  reported rows, no vote on the word")
        for n, m, k in rep:
            j = joint(L, m, ft, **k); R[ft]["reported"][n] = j; print(line(n, j))
        R[ft]["word"] = h["word"] + (" [FRAGILE]" if fr else ""); R[ft]["changed by"] = fr
        print(f"  WORD {ft}: {R[ft]['word']}; rows that change it: {fr or 'none'}")
        gr = np.geomspace(.1, 12, 300)       # N the light asks for if f = 1
        for c in COL:
            D1, _ = L.model(base[c], gr, ft); y = base[c]["D"] - D1; x2 = np.einsum("ni,ij,nj->n", y, np.linalg.inv(base[c]["C"]), y)
            ok = gr[x2 < x2.min() + 1]; R[ft]["N from light " + c] = [gr[x2.argmin()], ok[0], ok[-1], x2.min()]
            print(f"  star masses N that the light alone asks for, {c}: {gr[x2.argmin()]:.2f} [{ok[0]:.2f}, {ok[-1]:.2f}] (1 sigma), chi2 {x2.min():.2f}/2")
    json.dump(R, open(TMP / "lvm1_blind.json", "w"), indent=1, default=float)


def stage_checks(L):
    """after the unsealing: sizes of possible biases; no vote on any word"""
    print("CHECKS MADE AFTER THE HEADLINE WAS READ")
    base = {c: L.measure(L.weights(i == 0)) for i, c in enumerate(COL)}; ft = "canonical"; H = N_HAND["headline"][ft]; out = {}
    for s in (.15, .2, .3):
        r = []
        for i, c in enumerate(COL):
            E1, E0 = L.model(base[c], H[i] * 10**(s * GD), ft); D1, D0 = L.model(base[c], H[i], ft)
            r.append(float(fit(E1.mean(0), base[c]["C"], D1[0], D0[0])[0]))
        out[f"scatter {s}"] = r
        print(f"  host-to-host scatter of {s} dex in N x star mass, truth f = 1, median N assumed: f read as red {r[0]:.2f}, blue {r[1]:.2f}")
    for i, c in enumerate(COL):
        D1, D0 = L.model(base[c], H[i], ft)
        fj = np.array([fit(x, base[c]["C"], D1[0], D0[0])[0] for x in base[c]["J"]])
        print(f"  {c}: error of f from its own jackknife {np.sqrt(19/20*((fj-fj.mean())**2).sum()):.2f}, from the covariance {fit(base[c]['D'], base[c]['C'], D1[0], D0[0])[1]:.2f}")
    w = {c: L.weights(i == 0) for i, c in enumerate(COL)}
    hi = {c: L.measure(w[c] * (L.h["z"] >= .16)) for c in COL}
    print(line("hosts z above 0.16 (canonical)", joint(L, hi, ft)))
    # how much companions add: measured DESI companions round lone hosts, z < 0.12
    d = fits.getdata(DESI, 1); ra, dec, z, lm, fl = [np.asarray(d[c]).astype(float) for c in ("RA", "DEC", "Z", "LOGMSTAR", "Z_ASSIGNED_FLAG")]; lm = LM.copy()
    g = ((fl == 0) | (fl == -1)) & (lm > 7) & (lm < 11.3) & (z < .13); X = unit(ra[g], dec[g]); zg, mg = z[g], lm[g]; t = cKDTree(X)
    h = L.h; hx = unit(h["ra"], h["dec"])
    for i, c in enumerate(COL):
        s = np.where((h["red"] == (i == 0)) & (h["z"] < .12))[0]; n = np.zeros(2); ms = np.zeros(2); rt = np.zeros(2)
        for k in s:
            j = np.asarray(t.query_ball_point(hx[k], .25 / DA(h["z"][k])), int); sep = np.linalg.norm(X[j] - hx[k], axis=1) * DA(h["z"][k])
            dv = np.abs(zg[j] - h["z"][k]) / (1 + h["z"][k]) * C
            for b, (lo, hi_) in enumerate(((0, 500), (1500, 2500))):
                q = (sep > .02) & (dv >= lo) & (dv < hi_); f = 1 if b == 0 else .5
                n[b] += f * q.sum(); ms[b] += f * (10**(mg[j][q] - h["lm"][k])).sum(); rt[b] += f * (10**(.5 * (mg[j][q] - h["lm"][k]))).sum()
        n, ms, rt = [(v[0] - v[1]) / s.size for v in (n, ms, rt)]
        out["companions " + c] = [n, ms, rt]
        print(f"  {c}: {s.size} hosts z < 0.12: seen companions per host inside 250 kpc {n:.2f}; summed star mass {ms:.3f} of the host's; summed square roots {rt:.3f}")
    R = json.load(open(TMP / "lvm1_blind.json")); R["checks"] = out; json.dump(R, open(TMP / "lvm1_blind.json", "w"), indent=1, default=float)


if __name__ == "__main__":
    s = sys.argv[1]; print(f"== {s} ==")
    if s == "hosts": stage_hosts()
    elif s == "pairs": stage_pairs()
    elif s == "controls": stage_controls(Lane())
    elif s == "unseal": stage_unseal(Lane())
    elif s == "checks": stage_checks(Lane())
