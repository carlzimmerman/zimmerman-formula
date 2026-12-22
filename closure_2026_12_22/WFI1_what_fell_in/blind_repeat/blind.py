#!/usr/bin/env python3
"""WFI1, second program, written from FROZEN_CRITERIA.md alone.

Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. The two footings are never
pooled. "Cold" means cold dark energy.

Run:  python3 -B blind.py sim     simulated catalogue, the lines, checks 1 and 2 (real data: counts only)
      python3 -B blind.py real    refuses to start unless checks 1 and 2 passed with this very program text
Intermediate files go to the folder named by WFI_BLIND_CACHE (default: wfi_blind in the system's temporary folder).

NOTE ON BLINDNESS. The writer opened nothing of this lane but FROZEN_CRITERIA.md. But the session the writer works in shows,
unasked, the repository's latest commit messages, and one of them states the first program's result: its word on both
footings, the range of the six ratios and of the IN line, and the one row that cannot tell. So this is an independent
program, not a blind one. Every choice below was fixed before any real speed was fitted.

CHOICES where the text leaves one
 C1  Kiloparsecs are physical, at the host's redshift. Real speeds are c dz / (1 + z_host); simulated ones are a H times the
     redshift-space offset, so they hold the Hubble flow. The simulation keeps its own h = 0.678.
 C2  Each line of sight gets its own random 80 per cent of measured galaxies. "Brighter" in the simulation means more star
     mass; an unmeasured galaxy counts at any depth of the box, as an unmeasured target does on the sky.
 C3  Real blue share: one number per sample, isolated hosts, company 0 included. In the simulation that share of the isolated
     hosts with the highest obs_sfr / obs_sm is blue, three lines of sight ranked together. (The first run of stage 1 took the
     share per 0.1 dex of star mass. Changed before any real speed was fitted, on company counts alone: the criteria say the
     simulation's own colours give a company ratio of 0.49 / 0.45 and that strengths 0.4 and 0.6 bracket the real one. One share
     gives 0.51 / 0.42 and brackets it (near only just); the share per 0.1 dex gives 0.57 / 0.51 and misses it in the far
     sample. The older reading is printed at the end as information.)
 C4  Both samples use the whole box, with their own companion cut and blue share. The draws of simulated hosts are draws of
     galaxies: one galaxy keeps its three lines of sight and both samples together.
 C5  Weight of a host = real blue hosts in its cell / hosts of its own kind in its cell; cell = company class (1, 2, 3, 4-5,
     6-8, 9+) times 0.1 dex. A cell with no host of a kind is left out for that kind. Weights are made anew in every draw.
 C6  Fit: binned likelihood of |speed|, Gaussian centred on zero (normalised in the window) plus a flat floor.
 C7  KIND: a companion is in the halo of a blue host when the catalogue names that host as its central (upid). Its whole
     line-of-sight speed is scaled at its 3-D distance. A host that is itself a satellite changes nothing.
 C8  Simulated mass inside r: NFW from m, r and v (concentration from v), plus the host's stars.
     Law mass: N star masses of the host plus the stars of all satellites of that halo nearer than r (down to 1e9 Msun).
 C9  Least squares with weights 1 / (variance over real draws + mean variance of the two lines over simulated draws). The
     error of x is the spread of x over the real draws and over the simulated draws, added in squares.
 C10 Twins: per cell and colour as many hosts as the real catalogue has, drawn with replacement from the simulated hosts of
     that cell; then the whole analysis with 300 draws of its own.
 C11 Check 3 is judged on the ratios combined with the weights of x (each footing); the plain mean is printed as well.
 C12 Rows with blue set by halo mass: score = - s z + sqrt(1 - s^2) noise, z = normal rank of the mass of the halo the galaxy
     lives in, among hosts of the same 0.1 dex of star mass; blue = highest scores, same share. s = strength.
 C13 Row "red companion": companion as counted in the company (30 to 500 kpc, 1500 km/s, above the cut), star mass above the
     host's minus 0.7 dex. Simulated companions get the real red share of companions (one number per sample), lowest
     star formation per star mass first.
"""
import hashlib, json, multiprocessing, os, sys, tempfile, time
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "1")
import numpy as np
from scipy.spatial import cKDTree
from scipy.special import erf
from scipy.stats import chi2 as chi2dist, norm

np.seterr(all="ignore")                                  # numpy's matmul raises false alarms on this platform; fit() checks
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
REALFILE = os.path.join(ROOT, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits")
SIMFILE = os.path.join(ROOT, "_external_data", "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin")
CACHE = os.environ.get("WFI_BLIND_CACHE", os.path.join(tempfile.gettempdir(), "wfi_blind"))
OUT, JS = os.path.join(HERE, "blind.out"), os.path.join(HERE, "blind.json")

SEED, NDRAW, NTWIN, NSHUF, NPROC = 20261222, 300, 60, 100, 5
CLIGHT, G = 299792.458, 4.30091e-6                       # km/s; kpc (km/s)^2 / Msun
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}        # m/s^2
TO_KPC = 3.0856776e19 / 1e6                              # m/s^2 -> (km/s)^2 / kpc
NS = (2.0, 1.15)
SAMPLES = {"near": dict(z=(0.02, 0.09), cut=9.5, simcut=9.8), "far": dict(z=(0.09, 0.15), cut=10.0, simcut=10.25)}
M0, M1, NM = 10.7, 11.4, 7
WIN = 1500.0
EDG = np.r_[np.arange(0.0, 1001.0, 20.0), np.arange(1100.0, 1501.0, 100.0)]
NB, UB = len(EDG) - 1, np.diff(EDG) / WIN
COMP = ["near 1", "near 2", "near 3+", "far 1", "far 2", "far 3+"]
H_SIM, OM_SIM, A_SIM, BOX = 0.678, 0.307, 0.842842, 250.0
WORLDS = ["IN"] + [(f, n) for f in A0 for n in NS]

LINES = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LINES.append(s)


def rng(*tag):
    return np.random.default_rng([SEED] + [int(t) for t in tag])


# ---------------------------------------------------------------- the fit
def gbins(s):
    """Gaussian mass in the bins, and its derivative with ln sigma; s has shape (n,)"""
    u = EDG[None, :] / (np.sqrt(2.0) * s[:, None])
    e, de = erf(u), -(2 / np.sqrt(np.pi)) * u * np.exp(-u * u)
    t, dt = e[:, -1:], de[:, -1:]
    g = np.diff(e, axis=1) / t
    return g, np.diff(de, axis=1) / t - g * dt / t


_S = np.exp(np.linspace(np.log(30.0), np.log(900.0), 80))
_F = np.linspace(0.0, 0.95, 20)
_g = gbins(_S)[0]
_LG = np.log(np.maximum((1 - _F)[None, :, None] * _g[:, None, :] + _F[None, :, None] * UB, 1e-300)).reshape(-1, NB)


def fit(H, niter=60):
    """widths and floor shares of many histograms at once: best grid point, then Fisher scoring"""
    P = np.atleast_2d(np.asarray(H, float))
    P = P / P.sum(1, keepdims=True)
    i = np.argmax(P @ _LG.T, axis=1)
    s, f = np.log(_S[i // len(_F)]), _F[i % len(_F)].copy()
    for _ in range(niter):
        g, dg = gbins(np.exp(s))
        p = np.maximum((1 - f)[:, None] * g + f[:, None] * UB, 1e-300)
        a, b, q = (1 - f)[:, None] * dg, UB - g, P / p
        gs, gf = (q * a).sum(1), (q * b).sum(1)
        iss, iff, isf = (a * a / p).sum(1), (b * b / p).sum(1), (a * b / p).sum(1)
        det = np.maximum(iss * iff - isf ** 2, 1e-300)
        ds, df = (iff * gs - isf * gf) / det, (iss * gf - isf * gs) / det
        edge = (f <= 0) & (df < 0)
        ds, df = np.where(edge, gs / iss, ds), np.where(edge, 0.0, df)
        s2 = np.clip(s + np.clip(ds, -0.2, 0.2), np.log(20.0), np.log(1400.0))
        f2 = np.clip(f + np.clip(df, -0.2, 0.2), 0.0, 0.98)
        done = np.max(np.abs(s2 - s)) < 1e-7 and np.max(np.abs(f2 - f)) < 1e-7
        s, f = s2, f2
        if done:
            break
    assert np.all(np.isfinite(s)) and np.all(np.isfinite(f))
    return np.exp(s), f


# ---------------------------------------------------------------- the catalogues
def real_pairs():
    """isolated-host candidates and every measured neighbour within 1 Mpc and 3000 km/s"""
    fn = os.path.join(CACHE, "real_pairs.npz")
    if not os.path.exists(fn):
        from astropy.io import fits
        with fits.open(REALFILE, memmap=True) as h:
            d = h[1].data
            c = {k: np.array(d[k]) for k in ("RA", "DEC", "Z", "LOGMSTAR", "QUIESCENT", "Z_ASSIGNED_FLAG", "APP_MAG_R")}
        z, lm, ap = (c[k].astype(float) for k in ("Z", "LOGMSTAR", "APP_MAG_R"))
        red, fl = c["QUIESCENT"].astype(bool), c["Z_ASSIGNED_FLAG"]
        meas = (fl == 0) | (fl == -1)
        zg = np.linspace(0, 0.6, 60001)
        e = 1 / np.sqrt(0.3 * (1 + zg) ** 3 + 0.7)
        dc = np.r_[0, np.cumsum((e[1:] + e[:-1]) / 2 * np.diff(zg))] * CLIGHT / 70.0
        ra, de = np.radians(c["RA"].astype(float)), np.radians(c["DEC"].astype(float))
        xyz = np.c_[np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)]
        ho = np.where(meas & (z >= 0.02) & (z < 0.15) & (lm >= M0) & (lm < M1))[0]
        ne = np.where(meas & (z > 0.005) & (z < 0.17) & (lm > 9.5))[0]
        un = np.where(~meas)[0]
        da = np.interp(z[ho], zg, dc) / (1 + z[ho])
        hit = cKDTree(xyz[ne]).query_ball_point(xyz[ho], 2 * np.sin(1.0 / da / 2) * (1 + 1e-9))
        ih = np.repeat(np.arange(len(ho)), [len(x) for x in hit])
        jn = ne[np.concatenate([np.asarray(x, int) for x in hit])]
        keep = jn != ho[ih]
        ih, jn = ih[keep], jn[keep]
        R = 2 * np.arcsin(np.linalg.norm(xyz[jn] - xyz[ho[ih]], axis=1) / 2) * da[ih] * 1000
        dv = CLIGHT * (z[jn] - z[ho[ih]]) / (1 + z[ho[ih]])
        keep = (np.abs(dv) < 3000) & (R < 1000)
        ih, jn, R, dv = ih[keep], jn[keep], R[keep], dv[keep]
        hu = cKDTree(xyz[un]).query_ball_point(xyz[ho], 2 * np.sin(0.3 / da / 2))
        nun = np.array([np.sum(ap[un[np.asarray(x, int)]] < ap[i]) if len(x) else 0 for i, x in zip(ho, hu)])
        np.savez(fn, hz=z[ho], hlm=lm[ho], hred=red[ho], nun=nun, ih=ih, R=R, dv=dv, clm=lm[jn], cred=red[jn], hid=ho)
    return dict(np.load(fn))


SIMDT = np.dtype([("id", "i8"), ("descid", "i8"), ("upid", "i8"), ("flags", "i4"), ("updist", "f4"), ("pos", "f4", 6),
                  ("vmp", "f4"), ("lvmp", "f4"), ("mp", "f4"), ("m", "f4"), ("v", "f4"), ("r", "f4"), ("rank1", "f4"),
                  ("rank2", "f4"), ("ra", "f4"), ("rarank", "f4"), ("A_UV", "f4"), ("sm", "f4"), ("icl", "f4"),
                  ("sfr", "f4"), ("obs_sm", "f4"), ("obs_sfr", "f4"), ("obs_uv", "f4"), ("empty", "f4")])


def nfw_c(ratio):
    """concentration from vmax / vvir"""
    c = np.exp(np.linspace(np.log(2.163), np.log(200.0), 4000))
    return np.interp(ratio, np.sqrt(0.216217 * c / (np.log(1 + c) - c / (1 + c))), c)


def law_mass(mb, r, a0):
    """g^2 / (a0 + g) = gN solved for g; the mass g r^2 / G"""
    gn = G * mb / r ** 2
    return (gn / 2 + np.sqrt(gn ** 2 / 4 + gn * a0 * TO_KPC)) * r ** 2 / G


def sim_pairs():
    fn = os.path.join(CACHE, "sim_pairs.npz")
    if not os.path.exists(fn):
        d = np.memmap(SIMFILE, dtype=SIMDT, mode="r")
        part = []
        for i in range(0, len(d), 1000000):
            b = d[i:i + 1000000]
            part.append(np.array(b[((b["flags"] & 16) == 0) & (b["obs_sm"] > 1e9)]))
        g = np.concatenate(part)
        g = g[np.argsort(g["id"], kind="stable")]
        sm, lm = g["obs_sm"].astype(float), np.log10(g["obs_sm"].astype(float))
        pos, vel = np.mod(g["pos"][:, :3].astype(float), BOX), g["pos"][:, 3:].astype(float)
        # satellites: central, 3-D distance, stars inside, simulated and law mass inside
        ip = np.clip(np.searchsorted(g["id"], g["upid"]), 0, len(g) - 1)
        sat = np.where((g["upid"] != -1) & (g["id"][ip] == g["upid"]))[0]
        par = ip[sat]
        off = np.mod(pos[sat] - pos[par] + BOX / 2, BOX) - BOX / 2
        r3 = np.maximum(np.sqrt((off ** 2).sum(1)) * A_SIM / H_SIM * 1000, 1.0)
        o = np.lexsort((r3, par))
        cs = np.cumsum(sm[sat][o])
        first = np.r_[True, par[o][1:] != par[o][:-1]]
        base = np.maximum.accumulate(np.where(first, cs - sm[sat][o], 0.0))
        inside = np.empty(len(sat))
        inside[o] = cs - sm[sat][o] - base
        mv, rv = g["m"][par].astype(float) / H_SIM, g["r"][par].astype(float) * A_SIM / H_SIM
        c = nfw_c(g["v"][par] / np.sqrt(G * mv / rv))
        mu = lambda x: np.log(1 + x) - x / (1 + x)
        nfw = mv * mu(c * r3 / rv) / mu(c)
        fac = np.ones((len(g), 4))
        fac_ns = np.ones((len(g), 4))                                  # same without the host's stars (printed only)
        for k, (f, n) in enumerate(WORLDS[1:]):
            ml = law_mass(n * sm[par] + inside, r3, A0[f])
            fac[sat, k] = np.sqrt(ml / (nfw + sm[par]))
            fac_ns[sat, k] = np.sqrt(ml / nfw)
        mhalo = np.where(g["upid"] == -1, g["m"], g["m"][ip]).astype(float)
        ah = 100 * A_SIM * np.sqrt(OM_SIM / A_SIM ** 3 + 1 - OM_SIM)   # km/s per comoving Mpc/h
        to_kpc = A_SIM / H_SIM * 1000
        store = {k: [] for k in ("hg", "hlos", "nun", "ih", "cg", "R", "dv")}
        nh = 0
        for los in range(3):
            meas = rng(1, los).random(len(g)) < 0.8
            sky = pos[:, [i for i in range(3) if i != los]]
            s = pos[:, los] + vel[:, los] / ah
            ho = np.where(meas & (lm >= M0) & (lm < M1))[0]
            ne = np.where(meas & (lm > 9.8))[0]
            un = np.where(~meas & (lm > M0))[0]
            hit = cKDTree(sky[ne], boxsize=BOX).query_ball_point(sky[ho], 1000 / to_kpc)
            ih = np.repeat(np.arange(len(ho)), [len(x) for x in hit])
            jn = ne[np.concatenate([np.asarray(x, int) for x in hit])]
            keep = jn != ho[ih]
            ih, jn = ih[keep], jn[keep]
            dv = (np.mod(s[jn] - s[ho[ih]] + BOX / 2, BOX) - BOX / 2) * ah
            keep = np.abs(dv) < 3000
            ih, jn, dv = ih[keep], jn[keep], dv[keep]
            dd = np.mod(sky[jn] - sky[ho[ih]] + BOX / 2, BOX) - BOX / 2
            hu = cKDTree(sky[un], boxsize=BOX).query_ball_point(sky[ho], 300 / to_kpc)
            nun = np.array([np.sum(sm[un[np.asarray(x, int)]] > sm[i]) if len(x) else 0 for i, x in zip(ho, hu)])
            for k, v in zip(("hg", "hlos", "nun", "ih", "cg", "R", "dv"),
                            (ho, np.full(len(ho), los), nun, ih + nh, jn, np.sqrt((dd ** 2).sum(1)) * to_kpc, dv)):
                store[k].append(v)
            nh += len(ho)
        t = {k: np.concatenate(v) for k, v in store.items()}
        inh = g["upid"][t["cg"]] == g["id"][t["hg"][t["ih"]]]
        np.savez(fn, hlm=lm[t["hg"]], hssfr=(g["obs_sfr"] / g["obs_sm"])[t["hg"]], hmh=mhalo[t["hg"]], clm=lm[t["cg"]],
                 hcen=g["upid"][t["hg"]] == -1, cssfr=(g["obs_sfr"] / g["obs_sm"])[t["cg"]], inh=inh,
                 fac=np.where(inh[:, None], fac[t["cg"]], 1.0), fac_ns=np.where(inh[:, None], fac_ns[t["cg"]], 1.0), **t)
    return dict(np.load(fn))


# ---------------------------------------------------------------- hosts, company, cells
def mbin(x):
    return np.clip(np.floor((x - M0) / 0.1 + 1e-9).astype(int), 0, NM - 1)


def company_class(K):
    return np.digitize(K, [2, 3, 4, 6, 9])               # 1 | 2 | 3 | 4-5 | 6-8 | 9+


def isolated(p, margin):
    w = np.abs(p["dv"]) < WIN
    top = np.full(len(p["hlm"]), -9.0)
    np.maximum.at(top, p["ih"][w], p["clm"][w])
    return (top <= p["hlm"] - margin) & (p["nun"] == 0)


def host_hist(ih, speed, n):
    k = np.digitize(np.abs(speed), EDG) - 1
    m = k < NB
    return np.bincount(ih[m] * NB + k[m], minlength=n * NB).reshape(n, NB).astype(float)


class Side:
    """the hosts of one catalogue and one sample that have company"""


def red_companions(p, red, inr):
    """hosts with a red companion heavier than their own star mass minus 0.7 dex"""
    m = inr & red & (p["clm"] > p["hlm"][p["ih"]] - 0.7)
    return np.bincount(p["ih"][m], minlength=len(p["hlm"])) > 0


def real_side(p, name, margin=0.15, drop=False, speeds=False):
    q = SAMPLES[name]
    ok = isolated(p, margin) & (p["hz"] >= q["z"][0]) & (p["hz"] < q["z"][1])
    w = np.abs(p["dv"]) < WIN
    above = p["clm"] > q["cut"]
    inr = w & above & (p["R"] >= 30) & (p["R"] < 500)
    K = np.bincount(p["ih"][inr], minlength=len(ok))
    blue, mb = ~p["hred"], mbin(p["hlm"])
    s = Side()
    s.share = float(np.mean(blue[ok]))
    s.share_bin = np.array([np.mean(blue[ok & (mb == b)]) for b in range(NM)])
    s.cshare = float(np.mean(p["cred"][inr & ok[p["ih"]]]))
    s.nhost = (int((ok & blue).sum()), int((ok & ~blue).sum()))
    s.meanK = (K[ok & blue].mean(), K[ok & ~blue].mean())
    out = np.bincount(p["ih"][~w & above & (p["R"] >= 30) & (p["R"] < 500)], minlength=len(ok))
    s.netK = ((K - out)[ok & blue].mean(), (K - out)[ok & ~blue].mean())
    if drop:
        ok = ok & ~(blue & red_companions(p, p["cred"], inr))
    use = np.where(ok & (K > 0))[0]
    s.cell, s.blue = company_class(K[use]) * NM + mb[use], blue[use]
    s.gid = use
    fitr = above & (p["R"] >= 30) & (p["R"] < 300)
    s.npair = np.bincount(p["ih"][fitr & w], minlength=len(ok))[use]
    if speeds:
        assert GATE_OPEN, "real speeds are closed until checks 1 and 2 have passed"
        s.H = {"IN": host_hist(p["ih"][fitr], p["dv"][fitr], len(ok))[use]}
        s.outside = np.bincount(p["ih"][fitr & ~w], minlength=len(ok))[use]
    return s


def top_share(score, group, share):
    """the given share of a group, highest scores first"""
    i, out = np.where(group)[0], np.zeros(len(score), bool)
    out[i[np.argsort(-score[i], kind="stable")[:int(round(share * len(i)))]]] = True
    return out


def sim_side(p, name, real, margin=0.15, drop=False, strength=None, nostars=False, perbin=False):
    q = SAMPLES[name]
    ok = isolated(p, margin)
    w = np.abs(p["dv"]) < WIN
    above = p["clm"] > q["simcut"]
    inr = w & above & (p["R"] >= 30) & (p["R"] < 500)
    K = np.bincount(p["ih"][inr], minlength=len(ok))
    mb = mbin(p["hlm"])
    score = p["hssfr"]
    if strength is not None:
        score = np.sqrt(1 - strength ** 2) * rng(2, 0 if name == "near" else 1).standard_normal(len(ok))
        for b in range(NM):
            i = np.where(ok & (mb == b))[0]
            score[i] -= strength * norm.ppf((np.argsort(np.argsort(p["hmh"][i])) + 0.5) / len(i))
    if perbin:
        blue = np.any([top_share(score, ok & (mb == b), real.share_bin[b]) for b in range(NM)], axis=0)
    else:
        blue = top_share(score, ok, real.share)
    s = Side()
    s.nhost = (int((ok & blue).sum()), int((ok & ~blue).sum()))
    s.meanK = (K[ok & blue].mean(), K[ok & ~blue].mean())
    out = np.bincount(p["ih"][~w & above & (p["R"] >= 30) & (p["R"] < 500)], minlength=len(ok))
    s.netK = ((K - out)[ok & blue].mean(), (K - out)[ok & ~blue].mean())
    if drop:
        cred = top_share(-p["cssfr"], inr & ok[p["ih"]], real.cshare)
        ok = ok & ~(blue & red_companions(p, cred, inr))
    use = np.where(ok & (K > 0))[0]
    s.cell, s.blue, s.gid = company_class(K[use]) * NM + mb[use], blue[use], p["hg"][use]
    s.cen = p["hcen"][use]
    fitr = above & (p["R"] >= 30) & (p["R"] < 300)
    fac = p["fac_ns"] if nostars else p["fac"]
    s.H = {"IN": host_hist(p["ih"][fitr], p["dv"][fitr], len(ok))[use]}
    for k, wd in enumerate(WORLDS[1:]):
        s.H[wd] = host_hist(p["ih"][fitr], p["dv"][fitr] * fac[fitr, k], len(ok))[use]
    s.npair = s.H["IN"].sum(1)
    return s


# ---------------------------------------------------------------- stacks, draws, the scale
def stacks(cell, H, T, mult):
    """weighted histograms of the three company bins for every draw; T (nd or 1, 42) wanted hosts per cell"""
    C = np.stack([mult[:, cell == c].sum(1) if np.any(cell == c) else np.zeros(len(mult)) for c in range(6 * NM)], 1)
    W = np.where(C > 0, T / np.maximum(C, 1e-9), 0.0)[:, cell] * mult
    comp = np.minimum(cell // NM, 2)
    return np.stack([W[:, comp == j] @ H[comp == j] for j in range(3)], 1), C


def resample(cell, r, nd):
    """nd draws with replacement, inside each of the three company bins"""
    comp, mult = np.minimum(cell // NM, 2), np.zeros((nd, len(cell)))
    for j in range(3):
        i = np.where(comp == j)[0]
        for d in range(nd):
            mult[d, i] = np.bincount(r.integers(0, len(i), len(i)), minlength=len(i))
    return mult


def measure(sides, r, nd):
    """ln(width blue / width red) in the six comparisons, with draws of hosts; sides = [near, far]"""
    res = {k: [] for k in ("r", "sb", "sr", "fb", "fr", "nb", "nr")}
    draws = []
    for s in sides:
        cb, cr = s.cell[s.blue], s.cell[~s.blue]
        Hb, Hr = s.Hblue if hasattr(s, "Hblue") else s.H["IN"][s.blue], s.Hred if hasattr(s, "Hred") else s.H["IN"][~s.blue]
        one = np.ones((1, len(cb)))
        hb, T = stacks(cb, Hb, np.bincount(cb, minlength=6 * NM)[None], one)
        hr, _ = stacks(cr, Hr, T, np.ones((1, len(cr))))
        (wb, fb), (wr, fr) = fit(hb[0]), fit(hr[0])
        for k, v in zip(res, (np.log(wb / wr), wb, wr, fb, fr, hb[0].sum(1), hr[0].sum(1))):
            res[k].append(v)
        if nd:
            mb, mr = resample(cb, r, nd), resample(cr, r, nd)
            comp = np.minimum(np.arange(6 * NM) // NM, 2)
            Tb = np.stack([mb[:, cb == c].sum(1) if np.any(cb == c) else np.zeros(nd) for c in range(6 * NM)], 1)
            db, _ = stacks(cb, Hb, Tb, mb)
            dr, _ = stacks(cr, Hr, Tb, mr)
            draws.append(np.log(fit(db.reshape(-1, NB))[0] / fit(dr.reshape(-1, NB))[0]).reshape(nd, 3))
    out = {k: np.concatenate(v) for k, v in res.items()}
    if nd:
        out["draws"] = np.concatenate(draws, 1)
    return out


def sim_lines(sides, T, r, nd=NDRAW):
    """IN and KIND lines in the six comparisons, with draws of simulated galaxies"""
    u, inv = np.unique(np.concatenate([s.gid for s in sides]), return_inverse=True)
    mult = np.stack([np.bincount(r.integers(0, len(u), len(u)), minlength=len(u)) for _ in range(nd)])
    mult = np.concatenate([np.ones((1, len(u))), mult]).astype(np.float32)
    L, W, F = {w: [] for w in WORLDS}, {}, {}
    k = 0
    for s, t in zip(sides, T):
        m = mult[:, inv[k:k + len(s.gid)]]
        k += len(s.gid)
        hr, _ = stacks(s.cell[~s.blue], s.H["IN"][~s.blue], t[None], m[:, ~s.blue])
        wr, fr = fit(hr.reshape(-1, NB))
        W.setdefault("red", []).append(wr[:3])
        F.setdefault("red", []).append(fr[:3])
        for w in WORLDS:
            hb, _ = stacks(s.cell[s.blue], s.H[w][s.blue], t[None], m[:, s.blue])
            wb, fb = fit(hb.reshape(-1, NB))
            L[w].append(np.log(wb / wr).reshape(nd + 1, 3))
            W.setdefault(w, []).append(wb[:3])
            F.setdefault(w, []).append(fb[:3])
    L = {w: np.concatenate(v, 1) for w, v in L.items()}
    return dict(base={w: v[0] for w, v in L.items()}, draws={w: v[1:] for w, v in L.items()},
                width={w: np.concatenate(v) for w, v in W.items()}, floor={w: np.concatenate(v) for w, v in F.items()})


def xval(r, A, K, e2):
    return ((A - K) * (r - K) / e2).sum(-1) / ((A - K) ** 2 / e2).sum(-1)


def score(m, L, foot, use=slice(0, 6)):
    o = {}
    for tag, n in (("x", 2.0), ("xp", 1.15)):
        A, K, Ad, Kd = L["base"]["IN"][use], L["base"][(foot, n)][use], L["draws"]["IN"][:, use], L["draws"][(foot, n)][:, use]
        r, rd = m["r"][use], m["draws"][:, use]
        e2 = rd.var(0) + 0.5 * (Ad.var(0) + Kd.var(0))
        x = xval(r, A, K, e2)
        sr, ss = xval(rd, A, K, e2).std(), xval(r, Ad, Kd, e2).std()
        c2 = ((r - K - x * (A - K)) ** 2 / e2).sum()
        o[tag], o["e" + tag], o["real_" + tag], o["sim_" + tag] = float(x), float(np.hypot(sr, ss)), float(sr), float(ss)
        o["chi2_" + tag], o["p_" + tag] = float(c2), float(chi2dist.sf(c2, len(r) - 1))
        o["w_" + tag] = ((A - K) / e2 / ((A - K) ** 2 / e2).sum()).tolist()
    o["word"] = word(o["x"], o["ex"], o["xp"], o["exp"])
    o["fits_one_x"] = o["p_x"] >= 0.01
    return o


W_IN, W_KIND = "FOLLOWS WHAT FELL IN", "FOLLOWS THE KIND"


def word(x, e, xp, ep):
    lo, hi = x - 2 * e, x + 2 * e
    if lo > 0:
        return "MORE THAN WHAT FELL IN" if lo > 1 else (W_IN if hi > 1 else "BETWEEN THE TWO")
    if hi >= 1:
        return "CANNOT TELL"
    return W_KIND if xp + 2 * ep > 0 else "LESS THAN THE LAW"


def twin(sides, reals, world, r):
    """a catalogue of the real size drawn from the simulated hosts, cell by cell"""
    out = []
    for s, q in zip(sides, reals):
        t = Side()
        pick = {}
        for col in (True, False):
            want, idx = np.bincount(q.cell[q.blue == col], minlength=6 * NM), np.where(s.blue == col)[0]
            have = [idx[s.cell[idx] == c] for c in range(6 * NM)]
            got, cells = [], []
            for c in np.where(want > 0)[0]:
                near = sorted((abs(b - c % NM), b) for b in range(NM) if len(have[c // NM * NM + b]))
                pool = have[c // NM * NM + near[0][1]] if near else idx[s.cell[idx] // NM == min(c // NM, 4)]
                got.append(r.choice(pool, want[c]))
                cells.append(np.full(want[c], c))
            pick[col] = (np.concatenate(got), np.concatenate(cells))
        t.Hblue, t.Hred = s.H[world][pick[True][0]], s.H["IN"][pick[False][0]]
        t.cell = np.concatenate([pick[True][1], pick[False][1]])
        t.blue = np.r_[np.ones(len(pick[True][0]), bool), np.zeros(len(pick[False][0]), bool)]
        out.append(t)
    return out


# ---------------------------------------------------------------- work shared out to a few processes
D = {}


def start(gate):
    global GATE_OPEN
    GATE_OPEN = gate
    D["P"], D["Q"] = real_pairs(), sim_pairs()


def job_twin(j):
    iw, w, k = j
    if "S" not in D:
        D["R"] = [real_side(D["P"], n) for n in SAMPLES]
        D["S"] = [sim_side(D["Q"], n, q) for n, q in zip(SAMPLES, D["R"])]
    r = rng(5, iw, k)
    return measure(twin(D["S"], D["R"], w, r), r, NDRAW)


def job_config(j):
    """one configuration: the lines, and the real measurement when the speeds are open"""
    tag, kr, ks, seed = j
    R = [real_side(D["P"], n, speeds=GATE_OPEN, **kr) for n in SAMPLES]
    S = [sim_side(D["Q"], n, q, **ks) for n, q in zip(SAMPLES, R)]
    L = sim_lines(S, targets(R), rng(3, *seed))
    return L, (measure(R, rng(6, *seed), NDRAW) if GATE_OPEN else None), [(s.nhost, s.meanK, s.netK) for s in S]


def share_out(fn, jobs, gate=False):
    with multiprocessing.get_context("spawn").Pool(min(NPROC, len(jobs)), start, (gate,)) as p:
        return p.map(fn, jobs, chunksize=1)


# ---------------------------------------------------------------- printing
def fmt(v, f="%+.3f"):
    return " ".join(f % x for x in v)


def name(w):
    return w if isinstance(w, str) else "KIND %s N %.2f" % w


def say_lines(L, tag=""):
    say("  %-26s" % ("line" + tag), "   ".join("%-13s" % c for c in COMP))
    for w in WORLDS:
        say("  %-26s" % name(w), "   ".join("%+.3f +- %.3f" % (a, b) for a, b in zip(L["base"][w], L["draws"][w].std(0))))


def say_score(o):
    s = "x = %+.3f +- %.3f (real %.3f, simulated %.3f)   x' = %+.3f +- %.3f   chi2 %.1f for %d, chance %.3f   %s" % (
        o["x"], o["ex"], o["real_x"], o["sim_x"], o["xp"], o["exp"], o["chi2_x"], len(o["w_x"]) - 1, o["p_x"], o["word"])
    return s + ("" if o["fits_one_x"] else " / LINES DO NOT FIT")


def jsonable(o):
    if isinstance(o, dict):
        return {(k if isinstance(k, str) else name(k)): jsonable(v) for k, v in o.items() if k != "draws"}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return [jsonable(v) for v in o.tolist()]
    if isinstance(o, (np.floating, float)):
        return round(float(o), 5)
    if isinstance(o, (np.integer, np.bool_)):
        return o.item()
    return o


def sha():
    return hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()


# ---------------------------------------------------------------- stage 1: the simulation, checks 1 and 2
GATE_OPEN = False
ROWS = [("margin 0", dict(margin=0.0), dict(margin=0.0)), ("margin 0.3 dex", dict(margin=0.3), dict(margin=0.3)),
        ("simulated colour by halo mass, strength 0.4", {}, dict(strength=0.4)),
        ("simulated colour by halo mass, strength 0.6", {}, dict(strength=0.6)),
        ("blue hosts with a red companion within 0.7 dex dropped", dict(drop=True), dict(drop=True))]
INFO = [("simulated blue share per 0.1 dex of star mass (C3)", dict(perbin=True)),
        ("simulated mass without the host's stars (C8)", dict(nostars=True))]


def company_line(tag, info):
    say("  %-46s" % tag, "  ".join("%s: hosts blue/red %d/%d, company %.3f/%.3f, ratio %.2f raw %.2f net" % (
        n, *h, *k, k[0] / k[1], e[0] / e[1]) for n, (h, k, e) in zip(SAMPLES, info)))


def targets(sides):
    return [np.bincount(s.cell[s.blue], minlength=6 * NM).astype(float) for s in sides]


def stage_sim():
    t0 = time.time()
    P, Q = real_pairs(), sim_pairs()
    R = [real_side(P, n) for n in SAMPLES]
    S = [sim_side(Q, n, q) for n, q in zip(SAMPLES, R)]
    say("WFI1, second program written from FROZEN_CRITERIA.md alone. Information only; adopts nothing; footings never pooled.")
    say("NOTE ON BLINDNESS: the writer's session had shown, unasked, a commit message with the first program's result (the word on")
    say("both footings, the range of the ratios, the one row that cannot tell). Nothing else of the lane was opened. Independent")
    say("program, but not blind. Choices are listed in blind.py; all were fixed before any real speed was fitted.")
    say("\nStage 1: the simulated catalogue. From the real one only counts are read here.")
    say("\nHOSTS WITH COMPANY 1, 2, 3+ (blue/red); criteria: near 664/1944 232/989 155/1113, far 1690/5109 408/1862 207/1340")
    count = lambda s: " ".join("%d/%d" % tuple(np.sum((np.minimum(s.cell // NM, 2) == j) & (s.blue == c)) for c in (True, False))
                               for j in range(3))
    for n, q, s in zip(SAMPLES, R, S):
        say("  %-5s real %-34s simulated, three lines of sight %s; share of these hosts that are centrals: blue %.3f red %.3f"
            % (n, count(q), count(s), s.cen[s.blue].mean(), s.cen[~s.blue].mean()))
    say("\nCOMPANY PER HOST")
    company_line("real", [(s.nhost, s.meanK, s.netK) for s in R])
    company_line("simulated, colours by star formation", [(s.nhost, s.meanK, s.netK) for s in S])
    J = dict(program_sha256=sha(), real_counts={n: count(q) for n, q in zip(SAMPLES, R)},
             sim_counts={n: count(s) for n, s in zip(SAMPLES, S)})
    T = targets(R)
    L = sim_lines(S, T, rng(3))
    say("\nTHE LINES, ln(width of blue / width of red), weighted to the real blue hosts, errors from %d draws of galaxies" % NDRAW)
    say_lines(L)
    say("  widths km/s: red         ", fmt(L["width"]["red"], "%6.1f"))
    for w in WORLDS:
        say("    blue %-20s" % name(w), fmt(L["width"][w], "%6.1f"))
    J["lines"] = {name(w): dict(value=jsonable(L["base"][w]), err=jsonable(L["draws"][w].std(0))) for w in WORLDS}
    J["sim_widths"] = jsonable(L["width"])
    # check 1
    say("\nCHECK 1: planted widths on a 15 per cent floor, real pair numbers, 200 trials for each of the 12 stacks")
    r, c1 = rng(4), {}
    npair = [int(q.npair[(np.minimum(q.cell // NM, 2) == j) & (q.blue == c)].sum()) for q in R for j in range(3) for c in (True, False)]
    say("  pairs, blue then red in each comparison:", npair)
    for s0 in (120.0, 200.0, 350.0):
        off = []
        for n in npair:
            h = np.empty((200, NB))
            for t in range(200):
                nf = r.binomial(n, 0.15)
                v = np.abs(r.standard_normal(4 * (n - nf) + 20) * s0)
                v = np.r_[v[v < WIN][:n - nf], r.random(nf) * WIN]
                h[t] = np.histogram(v, EDG)[0]
            off.append(fit(h)[0].mean() / s0 - 1)
        c1["%d" % s0] = dict(mean=float(np.mean(off)), worst=float(off[int(np.argmax(np.abs(off)))]))
        say("  planted %3d km/s: returned %+.2f per cent on average, worst single stack %+.2f per cent" % (
            s0, 100 * np.mean(off), 100 * c1["%d" % s0]["worst"]))
    c1["pass"] = all(abs(v["mean"]) < 0.03 for v in c1.values())
    say("  check 1:", "PASS" if c1["pass"] else "FAIL")
    # check 2
    say("\nCHECK 2: %d twins of the real size for each world, each with %d draws of its own" % (NTWIN, NDRAW))
    c2, kinds = {}, ["IN", ("canonical", 2.0), ("alt", 2.0)]
    twins = share_out(job_twin, [(iw, w, k) for iw, w in enumerate(kinds) for k in range(NTWIN)])
    for iw, w in enumerate(kinds):
        got = {f: [] for f in A0}
        for m in twins[iw * NTWIN:(iw + 1) * NTWIN]:
            for f in A0:
                if w == "IN" or w[0] == f:
                    got[f].append(score(m, L, f))
        for f in A0:
            if got[f]:
                own, opp = (W_IN, W_KIND) if w == "IN" else (W_KIND, W_IN)
                ws = [o["word"] for o in got[f]]
                a, b = ws.count(own) / NTWIN, ws.count(opp) / NTWIN
                c2["%s, %s" % (w if w == "IN" else "KIND N 2.00", f)] = dict(own=a, opposite=b, passed=a >= 0.8 and b <= 0.05,
                    x_mean=float(np.mean([o["x"] for o in got[f]])), x_sd=float(np.std([o["x"] for o in got[f]])),
                    x_err=float(np.mean([o["ex"] for o in got[f]])), xp_err=float(np.mean([o["exp"] for o in got[f]])),
                    words={q: ws.count(q) for q in sorted(set(ws))})
                say("  %-12s %-10s own word %3.0f per cent, opposite %3.0f; x %+.2f, spread %.2f, stated error %.2f (x' %.2f); %s" % (
                    w if w == "IN" else "KIND N 2.00", f, 100 * a, 100 * b, *[c2["%s, %s" % (w if w == "IN" else "KIND N 2.00", f)][q]
                    for q in ("x_mean", "x_sd", "x_err", "xp_err")], {q: ws.count(q) for q in sorted(set(ws))}))
    c2["pass"] = all(v["passed"] for v in c2.values())
    say("  check 2:", "PASS" if c2["pass"] else "FAIL")
    J["check1"], J["check2"] = c1, c2
    say("\nstage 1 took %.0f s; program text %s" % (time.time() - t0, sha()[:16]))
    json.dump(jsonable(J), open(JS, "w"), indent=1)
    open(OUT, "w").write("\n".join(LINES) + "\n")


# ---------------------------------------------------------------- stage 2: the real speeds
def stage_real():
    global GATE_OPEN
    t0 = time.time()
    J = json.load(open(JS))
    if not (J["check1"]["pass"] and J["check2"]["pass"]):
        sys.exit("checks 1 and 2 have not passed: the real speeds stay closed")
    if J["program_sha256"] != sha():
        sys.exit("the program changed after checks 1 and 2: run stage 1 again")
    GATE_OPEN = True
    say("\n" + "=" * 100 + "\nStage 2: the real speeds. Program text unchanged since checks 1 and 2 passed.")
    R = [real_side(real_pairs(), n, speeds=True) for n in SAMPLES]
    jobs = [("main", {}, {}, ())] + [(t, a, b, (8, k)) for k, (t, a, b) in enumerate(ROWS)] + [(t, {}, a, ()) for t, a in INFO]
    done = share_out(job_config, jobs, gate=True)
    L, m, _ = done[0]
    say("\nTHE SIX RATIOS")
    say("  %-9s %9s %9s %8s %8s   %-17s %-8s %-8s %-15s %-15s" % ("", "blue km/s", "red km/s", "floor b", "floor r",
        "r = ln(b/r)", "b/r", "IN", "KIND 2.0 can/alt", "KIND 1.15 can/alt"))
    for i, c in enumerate(COMP):
        say("  %-9s %9.1f %9.1f %8.3f %8.3f   %+.3f +- %.3f   %.3f    %+.3f   %+.3f / %+.3f  %+.3f / %+.3f" % (
            c, m["sb"][i], m["sr"][i], m["fb"][i], m["fr"][i], m["r"][i], m["draws"][:, i].std(), np.exp(m["r"][i]), L["base"]["IN"][i],
            *[L["base"][(f, n)][i] for n in NS for f in A0]))
    J["ratios"] = dict(r=jsonable(m["r"]), err=jsonable(m["draws"].std(0)), blue=jsonable(m["sb"]), red=jsonable(m["sr"]),
                       floor_blue=jsonable(m["fb"]), floor_red=jsonable(m["fr"]))
    main = {f: score(m, L, f) for f in A0}
    say("\nTHE SCALE (0 = KIND line, 1 = IN line; x with N 2.0, x' with N 1.15)")
    for f in A0:
        say("  %-10s" % f, say_score(main[f]))
    J["main"] = jsonable(main)
    # check 3
    r = rng(7)
    sh = []
    for _ in range(NSHUF):
        t = []
        for s in R:
            u = Side()
            o1, o2 = np.lexsort((r.random(len(s.cell)), s.cell)), np.argsort(s.cell, kind="stable")
            u.blue = np.empty(len(s.cell), bool)
            u.blue[o2] = s.blue[o1]
            u.cell, u.H = s.cell, s.H
            t.append(u)
        sh.append(measure(t, r, 0)["r"])
    sh = np.array(sh)
    c3 = {}
    say("\nCHECK 3: real labels shuffled inside company and star mass, %d draws (mean, error of the mean)" % NSHUF)
    for tag, v in [("x scale, " + f, sh @ np.array(main[f]["w_x"])) for f in A0] + [("plain mean of six", sh.mean(1))]:
        c3[tag] = dict(mean=float(v.mean()), err=float(v.std(ddof=1) / np.sqrt(NSHUF)), sd=float(v.std(ddof=1)))
        c3[tag]["passed"] = abs(v.mean()) <= 3 * c3[tag]["err"]
        say("  %-20s %+.4f +- %.4f   %s" % (tag, c3[tag]["mean"], c3[tag]["err"], "within 3" if c3[tag]["passed"] else "OUTSIDE 3"))
    say("  each comparison: mean", fmt(sh.mean(0)), " error", fmt(sh.std(0, ddof=1) / np.sqrt(NSHUF), "%.3f"))
    c3["pass"] = all(c3["x scale, " + f]["passed"] for f in A0)
    say("  check 3:", "PASS" if c3["pass"] else "FAIL")
    J["check3"] = jsonable(c3)
    # check 4
    say("\nCHECK 4: pairs per host per 1000 km/s, fitted floor against speeds of 1500 to 3000 km/s (weighted as the fit)")
    J["check4"] = {}
    for s, n, k in zip(R, SAMPLES, (0, 3)):
        T = np.bincount(s.cell[s.blue], minlength=6 * NM).astype(float)
        for j in range(3):
            row = []
            for col, fl in ((True, m["fb"]), (False, m["fr"])):
                i = (s.blue == col) & (np.minimum(s.cell // NM, 2) == j)
                C = np.bincount(s.cell[i], minlength=6 * NM)
                w = (T / np.maximum(C, 1))[s.cell[i]]
                row += [fl[k + j] * (w * s.H["IN"][i].sum(1)).sum() / w.sum() / 1.5, (w * s.outside[i]).sum() / w.sum() / 1.5]
            nout = [int(s.outside[(s.blue == c) & (np.minimum(s.cell // NM, 2) == j)].sum()) for c in (True, False)]
            q = row[0] / max(row[2], 1e-9), row[1] / max(row[3], 1e-9)
            say("  %-9s blue floor %.3f outside %.3f   red floor %.3f outside %.3f   blue/red: floor %.2f outside %.2f%s   (%d and %d pairs outside)"
                % (COMP[k + j], *row, *q, " MORE THAN A THIRD APART" if max(abs(q[0] - 1), abs(q[1] - 1)) > 1 / 3 else "", *nout))
            J["check4"][COMP[k + j]] = jsonable(dict(zip(("blue_floor", "blue_outside", "red_floor", "red_outside"), row)))
    # rows
    say("\nROWS")
    J["rows"] = {}
    opposite = {W_IN: W_KIND, W_KIND: W_IN}
    fragile = {f: [] for f in A0}

    def put(tag, o, mm=None, LL=None):
        J["rows"][tag] = jsonable(o)
        for f in A0:
            say("  %-55s %-10s" % (tag, f), say_score(o[f]))
            if o[f]["word"] == opposite.get(main[f]["word"]):
                fragile[f].append(tag)
        if mm is not None:
            say("      r", fmt(mm["r"]), "| IN", fmt(LL["base"]["IN"]))
            J["rows"][tag].update(r=jsonable(mm["r"]), IN=jsonable(LL["base"]["IN"]))
    for (tag, kr, ks), (L2, m2, info) in zip(ROWS, done[1:]):
        m2 = m2 if kr else m
        put(tag, {f: score(m2, L2, f) for f in A0}, m2, L2)
        if "strength" in ks:
            company_line("    simulated company with this colour", info)
    put("near alone", {f: score(m, L, f, slice(0, 3)) for f in A0})
    put("far alone", {f: score(m, L, f, slice(3, 6)) for f in A0})
    say("\nINFORMATION, not rows of the criteria: the other way round on two of the choices")
    J["information"] = {}
    for (t, _), (L3, _, _) in zip(INFO, done[1 + len(ROWS):]):
        J["information"][t] = {f: jsonable(score(m, L3, f)) for f in A0}
        for f in A0:
            say("  %-55s %-10s" % (t, f), say_score(score(m, L3, f)))
    say("\nWORDS")
    J["word"] = {}
    for f in A0:
        w = main[f]["word"] + ("" if main[f]["fits_one_x"] else " / LINES DO NOT FIT") + (" [FRAGILE]" if fragile[f] else "")
        w = w if c3["pass"] else "NOT EVALUABLE (check 3); the scale alone would read: " + w
        J["word"][f] = w
        weaker = [t for t, o in J["rows"].items() if o[f]["word"] != main[f]["word"] and t not in fragile[f]]
        say("  %-10s %s; rows with the opposite word: %s; rows with another word: %s" % (f, w, fragile[f] or "none", weaker or "none"))
    say("\nWFI1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
    say("stage 2 took %.0f s; program text %s" % (time.time() - t0, sha()[:16]))
    json.dump(jsonable(J), open(JS, "w"), indent=1)
    old = open(OUT).read().split("\n" + "=" * 100)[0].rstrip("\n")
    open(OUT, "w").write(old + "\n" + "\n".join(LINES) + "\n")


if __name__ == "__main__":
    os.makedirs(CACHE, exist_ok=True)
    {"sim": stage_sim, "real": stage_real}[sys.argv[1]]()
