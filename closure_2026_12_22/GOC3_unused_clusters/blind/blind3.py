#!/usr/bin/env python3
"""GOC3, blind second program: is there more gas just outside light clusters than inside? The clusters that neither GOC1 nor GOC2 used.

Written from FROZEN_CRITERIA.md alone (and, for the pixels of the South Pole map and the reading of some words, GOC2's AMENDMENT_A1.md, which it names). GOC2's half of the
graded number comes from my own program of GOC2 (blind2.py), run again unchanged. Nothing of the first program was opened. kappa = 1/2, 5.41 and L* are FITTED; no a0 enters.

Maps      South Pole: SPT-3G D1 y map in my GOC2 pixels (HEALPix rings). ACT DR6.02 NILC y map, 0.5 arcmin CAR: whole rows, natural units turned into 1e-6.
Filter    azimuthal modes m <= 230 removed on every ring of constant declination, squared-cosine rise to 290, map and model alike.
Model     hydrostatic thermal pressure of gas shells of constant share in an NFW cluster, neighbours' term, Gaussian beam, then the filter through a response matrix
          (ring means of any circular picture), which was checked against literal planting into the pixels and filtering of whole rows.
Stages    actmask, sptflags, sample, operator            geometry, before any mean of the map near a cluster
          empty TAG ; resp TAG WHAT ; mock TAG            empty places, responses, gas planted into the pixels at empty places
          half ; mocksum ; power                          GOC2's half ; checks 2, 3, 4 ; expected errors and odds of the words
          strip                                           check 1
          shiftpos TAG ; read TAG PLANT ; nulls TAG       check 6 (moved clusters), and the rehearsal of the whole chain there with planted gas
          read real 0 ; base real ; vary real ; checks real      the clusters, once; the word; the variations; checks 5 and 7
          extrasplit ; extrasmear CASE SEED ; extrasmearsum ; extracib      written after the reading, information only; everything above them is the frozen copy

Choices where the frozen file leaves room
 1  Set D: "not in GOC1" has a southern edge at Dec -62.5, where the ACT map ends; with it, and M500 = 2.5e14 exactly counted as graded, the counts of the frozen table come out.
 2  Blank areas of ACT: 5 arcmin cells with a scatter below 2e-8, and eight round holes around bright extended sources in which the map also fades out (scatter below a tenth of
    the usual one); 90 arcmin around both are left out.
 3  Empty places: more than 2 R500 + 2 R500 from every catalogue cluster, galactic longitude 180 to 360 (where the catalogue covers the sky), same size, declination within 3 degrees.
 4  "40 % scatter of every shell" is 40 % of the X-ray share of the set.
 5  Beams: 1.6 arcmin (ACT), 1.4 arcmin and the pixel window (South Pole), as in my GOC2.
 6  Heavy clusters are joined by the inverse variances of their own s_out.
 7  The painted-over sources of the South Pole map are the ones my GOC2 program found, not A1's threshold.
 8  "More than 5 sigma off": any ring more than 5 robust standard deviations from the stack, as in A1. "The 5 that raise S most": those whose removal lowers S most, graded only.
 9  The true mass moves all clusters, light and heavy alike, the rings with it, X as M^(0.4 - 1) (gas mass inside a moved radius).
10  Near and distant medium clusters: near = z < 0.35 and theta500 > 2.5 arcmin (GOC2's half and most of N), distant = the rest.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys
import json
import time
import pickle
import tempfile
import numpy as np
import scipy.fft as sfft
from scipy.ndimage import uniform_filter, label

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_22", "GOC2_deeper_pressure_map", "blind"))
import blind2 as b2                                                   # my own program of GOC2: physics, the South Pole map, the stack of GOC2's half

NW = 5
TMP = os.environ.get("BLIND3_TMP", os.path.join(tempfile.gettempdir(), "blind3"))
b2.TMP, b2.NW, b2.JS = TMP, NW, os.path.join(TMP, "b2.json")          # nothing of GOC2 is overwritten
JS = os.path.join(HERE, "blind3.json")
EDG, XM, NA, SHELLS, XCUT, NODES, F2S, FILT, FB = b2.EDG, b2.XM, b2.NA, b2.SHELLS, b2.XCUT, b2.NODES, b2.F2S, b2.FILT, b2.FB
mm, sub, sep_deg = b2.mm, b2.sub, b2.sep_deg
RMAX, RPIC = 8.0, 300.
SETS = ("S", "D", "N")
KEMPTY = {"S": 8, "D": 4, "N": 4}
BEAMS = {"S": b2.BEAM, "D": 1.6, "N": 1.6}                            # South Pole map: 1.4 arcmin and its pixel window, as in my GOC2; ACT: 1.6
THG_OLD, THG_NEW = b2.THG, np.geomspace(1.25, 48., 52)                # theta500 grid of the smoothed templates: GOC2's for GOC2's half, a wider one for the new sets


def tmp(name):
    os.makedirs(TMP, exist_ok=True)
    return os.path.join(TMP, name)


def save(key, val):
    d = json.load(open(JS)) if os.path.exists(JS) else {}
    d[key] = json.loads(json.dumps(val, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o)))
    json.dump(d, open(JS, "w"), indent=1)


def pool_map(f, jobs, chunk=2):
    from multiprocessing import get_context
    if not len(jobs):
        return []
    with get_context("fork").Pool(NW) as p:
        return p.map(f, jobs, chunksize=chunk)


# ================================================================ the ACT map: rows of constant declination, 0.5 arcmin apart, 43,200 pixels each
ACT = os.path.join(b2.EXT, "act_dr6_nilc")
PIECES = (("south_ComptonY.f32be", 0, 3239), ("strip_ComptonY.f32be", 3239, 8041), ("north_ComptonY.f32be", 8041, 10320))
NROW, NCOL, CELL = 10320, 43200, 10


def act_rows(r1, r2):
    """rows r1 .. r2 - 1 in units of 1e-6"""
    out = np.empty((r2 - r1, NCOL), np.float32)
    for fn, a, b in PIECES:
        lo, hi = max(a, r1), min(b, r2)
        if lo < hi:
            m = np.memmap(os.path.join(ACT, fn), dtype=">f4", mode="r", shape=(b - a, NCOL))
            out[lo - r1:hi - r1] = m[lo - a:hi - a]
    return out * np.float32(1e6)


def act_dec(r):
    return (np.asarray(r, float) - 7559.5) / 120.


def act_ra(c):
    return (21600. - np.asarray(c, float)) / 120.                       # 180 down to -179.99


def farther_than(blank, dec, dra, dist, periodic):
    """cells whose centre lies more than dist (arcmin) from the centre of every blank cell; rows at declinations dec, columns dra degrees apart. Exact on the sphere."""
    nr, nc = blank.shape
    d = np.radians(dec)
    D = np.radians(dist / 60)
    near = np.zeros_like(blank)
    pad = nc if periodic else 0
    any_ = blank.any(1)
    cs = np.zeros((nr, nc + 2 * pad + 1), np.int32)
    b = np.concatenate([blank, blank, blank], 1) if periodic else blank
    cs[:, 1:] = np.cumsum(b, 1)
    for i in range(nr):
        for j in np.where((np.abs(d - d[i]) <= D) & any_)[0]:
            s2 = (np.sin(D / 2) ** 2 - np.sin((d[i] - d[j]) / 2) ** 2) / (np.cos(d[i]) * np.cos(d[j]))
            hw = nc // 2 if s2 >= 1 else int(np.degrees(2 * np.arcsin(np.sqrt(max(s2, 0.)))) / dra)
            k = np.arange(nc) + pad
            lo, hi = np.maximum(k - hw, 0), np.minimum(k + hw + 1, nc + 2 * pad)
            near[i] |= cs[j, hi] > cs[j, lo]
    return ~near


def _cell_job(a):
    r1, r2 = a
    q = act_rows(r1, r2).reshape((r2 - r1) // CELL, CELL, NCOL // CELL, CELL)
    return q.std((1, 3)), np.isfinite(q).all((1, 3))


def st_actmask():
    """blank areas of the ACT map (5 arcmin cells with a scatter below 2e-8), and the pixels more than 90 arcmin away from them"""
    print("== ACT: PIXELS THAT COUNT ==")
    o = pool_map(_cell_job, [(r, min(r + 120, NROW)) for r in range(0, NROW, 120)], chunk=1)
    sd, fin = np.concatenate([q[0] for q in o]), np.concatenate([q[1] for q in o])
    blank = (sd < 0.02) | ~fin
    dec = act_dec(np.arange(NROW // CELL) * CELL + (CELL - 1) / 2)
    far = farther_than(blank, dec, CELL / 120., 90., True)
    # Round holes inside the map (bright extended sources): it fades out there too, to a scatter of 1e-7 and less, not quite as smooth as the large blank areas.
    # They count as blank: scatter over 25 arcmin below a tenth of the usual one at that declination.
    ok = far & ~blank
    med = np.array([np.median(sd[max(0, i - 10):i + 11][ok[max(0, i - 10):i + 11]]) if ok[max(0, i - 10):i + 11].any() else np.inf for i in range(len(dec))])
    hole = ok & (np.sqrt(uniform_filter(sd.astype(float) ** 2, size=(5, 5), mode=("nearest", "wrap"))) < 0.1 * med[:, None])
    L, nh = label(hole)
    big = [(np.where(L == i)) for i in range(1, nh + 1)]
    print("holes inside the map, counted as blank: %d, %s" % (nh, " ; ".join("RA %.1f Dec %+.1f (%d cells)" % (((21600 - (x.mean() * CELL + (CELL - 1) / 2)) / 120.) % 360, dec[y].mean(), len(y)) for y, x in big)))
    before = (far & ~blank).copy()
    blank = blank | hole
    far = far & farther_than(hole, dec, CELL / 120., 90., True)
    ac = np.cos(np.radians(dec))[:, None] * (CELL / 120.) ** 2 * np.ones(blank.shape)
    print("   area lost to them and to the 90 arcmin around them: %.0f deg^2" % ac[before & ~(far & ~blank)].sum())
    np.savez_compressed(tmp("actmask.npz"), sd=sd.astype(np.float32), blank=blank, good=far & ~blank, dec=dec)
    a = np.cos(np.radians(dec))[:, None] * (CELL / 120.) ** 2 * np.ones(blank.shape)
    g = far & ~blank
    print("cells not finite %d ; blank %.0f of %.0f deg^2 ; with a signal %.0f ; more than 90 arcmin from blank %.0f deg^2" % ((~fin).sum(), a[blank].sum(), a.sum(), a[~blank].sum(), a[g].sum()))
    h = np.histogram(np.log10(np.maximum(sd, 1e-9)), np.arange(-6, 3.1, .5))
    print("scatter of the cells (units of 1e-6), number of cells per half decade from 1e-6: " + " ".join("%d" % q for q in h[0]))
    for lo, hi in ((-63, -50), (-50, -35), (-35, -20), (-20, -5), (-5, 3), (3, 13), (13, 23)):
        k = (dec >= lo) & (dec < hi)
        print("   Dec %+3d to %+3d: good %.0f deg^2, median scatter of a good cell %.2f" % (lo, hi, a[k][g[k]].sum(), np.median(sd[k][g[k]]) if g[k].any() else np.nan))
    k = np.where(g.any(1))[0]
    print("good rows from Dec %.2f to %.2f" % (dec[k[0]], dec[k[-1]]))
    save("actmask", dict(area_signal=float(a[~blank].sum()), area_good=float(a[g].sum()), dec_good=[float(dec[k[0]]), float(dec[k[-1]])], holes=nh))


_G = {}


def actgood():
    if "good" not in _G:
        q = np.load(tmp("actmask.npz"))
        _G["good"], _G["blank"] = q["good"], q["blank"]
    return _G["good"], _G["blank"]


def ra180(ra):
    """RA between -180 and 180"""
    return (np.asarray(ra, float) + 180) % 360 - 180


def act_window(ra0, dec0, rad):
    """rows r1 .. r2 - 1 and columns c1 .. c2 - 1 that hold the disc of radius rad (arcmin); columns may lie outside 0 .. NCOL (across RA 180)"""
    r1 = int(np.floor(120 * (dec0 - rad / 60) + 7559.5))
    r2 = int(np.ceil(120 * (dec0 + rad / 60) + 7559.5)) + 1
    s = np.sin(np.radians(rad / 60)) / np.cos(np.radians(dec0))
    hw = np.degrees(np.arcsin(min(1., s)))
    c0 = 21600 - 120 * ra0
    return max(r1, 0), min(r2, NROW), int(np.floor(c0 - 120 * hw)) - 1, int(np.ceil(c0 + 120 * hw)) + 2


def crosses180(ra0, dec0, rad):
    _, _, c1, c2 = act_window(ra0, dec0, rad)
    return c1 < 0 or c2 > NCOL


def act_disc(ra0, dec0, rad, lo=0, hi=NROW):
    """pixels within rad (arcmin), rows lo .. hi - 1 only: row, column, distance, offsets along RA (west negative) and Dec in arcmin"""
    r1, r2, c1, c2 = act_window(ra0, dec0, rad)
    r1, r2 = max(r1, lo), min(r2, hi)
    if r2 <= r1:
        e = np.zeros(0)
        return e.astype(int), e.astype(int), e, e, e
    rr, cc = np.arange(r1, r2), np.arange(c1, c2)
    d, a = act_dec(rr)[:, None], act_ra(cc)[None, :]
    r = 60 * sep_deg(a, d, ra0, dec0)
    i, j = np.nonzero(r < rad)
    dy = (act_dec(rr[i]) - dec0) * 60
    dx = (act_ra(cc[j]) - ra0) * 60 * np.cos(np.radians(0.5 * (act_dec(rr[i]) + dec0)))
    return rr[i], cc[j] % NCOL, r[i, j], dx, dy


def act_coverage(a):
    ra0, dec0, th = a
    r1, r2, _, _ = act_window(ra0, dec0, RMAX * th)
    if act_dec(0) > dec0 - RMAX * th / 60 or act_dec(NROW - 1) < dec0 + RMAX * th / 60 or crosses180(ra0, dec0, RMAX * th):
        return np.zeros(NA)
    i, j, r, _, _ = act_disc(ra0, dec0, RMAX * th)
    b = np.searchsorted(EDG, r / th, side="right") - 1
    g = actgood()[0][i // CELL, j // CELL]
    return np.bincount(b[g], minlength=NA)[:NA] / np.maximum(np.bincount(b, minlength=NA)[:NA], 1)


# ================================================================ the South Pole map: pixels as in GOC2's amendment A1
def st_sptflags():
    """good pixels of set S: more than 100 arcmin from the nearest empty pixel, not on a replaced source (my own recognition of the discs, as in my GOC2)"""
    print("== SOUTH POLE MAP: PIXELS THAT COUNT FOR SET S ==")
    R = b2.rows()
    f = np.load(tmp("flags.npy"))
    # empty cells on a grid of 3 arcmin in Dec and 0.1 deg in RA
    dd, da = 0.05, 0.1
    dec = np.arange(b2.DEC_LO - 0.5, b2.DEC_HI + 0.5, dd) + dd / 2
    ra = np.arange(b2.RA_LO - 1, b2.RA_HI + 1, da) + da / 2
    n0, n1 = np.zeros((len(dec), len(ra)), int), np.zeros((len(dec), len(ra)), int)
    for k in range(R.nr):
        i = int((R.dec[k] - dec[0] + dd / 2) / dd)
        j = ((R.ra(k) - ra[0] + da / 2) / da).astype(int)
        v = (f[R.off[k]:R.off[k + 1]] & 1) > 0
        n1[i] += np.bincount(j[v], minlength=len(ra))[:len(ra)]
        n0[i] += np.bincount(j[~v], minlength=len(ra))[:len(ra)]
    empty = (n1 == 0) | (n0 > 0)
    far = farther_than(empty, dec, da, 100., False)
    g = np.zeros(R.size, np.uint8)
    for k in range(R.nr):
        i = int((R.dec[k] - dec[0] + dd / 2) / dd)
        j = ((R.ra(k) - ra[0] + da / 2) / da).astype(int)
        s = slice(R.off[k], R.off[k + 1])
        g[s] = (f[s] & 5) | (far[i][j] * 2).astype(np.uint8)
    np.save(tmp("flags_S.npy"), g)
    ap = 4 * np.pi * (180 / np.pi) ** 2 / b2.NPIX
    holes = empty & (dec[:, None] > -70) & (dec[:, None] < -42) & (ra[None, :] > 312) & (ra[None, :] < 405)
    print("cells with empty pixels in the inner field %d ; area more than 100 arcmin inside %.0f deg^2, of it on replaced sources %.2f deg^2" % (holes.sum(), ((g & 2) > 0).sum() * ap, ((g & 6) == 6).sum() * ap))
    save("sptflags", dict(area=float(((g & 2) > 0).sum() * ap), replaced=float(((g & 6) == 6).sum() * ap)))


def use_flags(which):
    """'old': pixels of my GOC2 (for GOC2's half); 'S': pixels of set S"""
    b2._MM["flags.npy"] = np.load(tmp("flags.npy" if which == "old" else "flags_S.npy"), mmap_mode="r")


# ================================================================ the clusters
def catalogue():
    c = b2.catalogue()
    c["th"] = np.full(len(c["z"]), np.nan)
    k = (c["M"] > 0) & (c["z"] > 0) & (c["R"] > 0)
    c["th"][k] = 60 * np.degrees(c["R"][k] / b2.da_mpc(c["z"][k]))
    c["num"] = np.arange(len(c["z"]))
    return c


def graded(c):
    return (c["M"] > 0.5e14) & (c["M"] <= 2.5e14)                        # the counts of the frozen table need the one cluster with exactly 2.5e14 here


def in_bin(c, nm):
    return dict(graded=graded(c), light=(c["M"] > .5e14) & (c["M"] < 1.5e14), medium=(c["M"] >= 1.5e14) & (c["M"] <= 2.5e14), heavy=c["M"] > 2.5e14)[nm]


def near_large(c):
    return (c["z"] < 0.35) & (c["th"] > 2.5)


def new_clusters():
    c = catalogue()
    t = np.nan_to_num(c["th"])
    k = (c["M"] > 0.5e14) & (c["Mg"] > 0) & (c["pcont"] < 0.1) & (c["z"] > 0.04) & (t > 1.5)
    field = (c["ra"] >= 310) & (c["ra"] <= 412.5) & (c["dec"] >= -70) & (c["dec"] <= -42)
    old = near_large(c) & (((c["dec"] >= -61) & (c["dec"] <= 3)) | field)
    k &= ~old
    s = np.full(len(k), "-")
    s[k & field] = "S"
    s[k & ~field & (c["dec"] < 3) & (c["dec"] > -62.5)] = "D"             # the frozen counts of D (788 and 1,041) are those north of Dec -62.5; the map cannot be used south of -59.5 anyway
    s[k & (c["dec"] >= 3) & (c["dec"] <= 22.5)] = "N"
    c["set"] = s
    return sub(c, s != "-")


def st_sample():
    print("== THE CLUSTERS ==")
    c = new_clusters()
    use_flags("S")
    b2.mem("flags.npy")
    actgood()
    cov = np.zeros((len(c["z"]), NA))
    k = c["set"] == "S"
    cov[k] = pool_map(b2.coverage, list(zip(c["ra"][k], c["dec"][k], c["th"][k])))
    cov[~k] = pool_map(act_coverage, list(zip(ra180(c["ra"][~k]), c["dec"][~k], c["th"][~k])), chunk=20)
    ok = cov.min(1) >= 0.9
    np.savez(tmp("sample3.npz"), ok=ok, cov=cov, **c)
    out = {}
    print("  set          before the pixel cut: graded light medium heavy    after: graded light medium heavy ; near and large among the graded, before and after")
    for s in SETS:
        q = c["set"] == s
        n = [[int((q & in_bin(c, nm) & u).sum()) for nm in ("graded", "light", "medium", "heavy")] for u in (np.ones(len(ok), bool), ok)]
        nl = [int((q & graded(c) & near_large(c) & u).sum()) for u in (np.ones(len(ok), bool), ok)]
        out[s] = dict(before=n[0], after=n[1], near_graded=nl)
        d = sub(c, q & ok & graded(c))
        h = sub(c, q & ok & ~graded(c))
        print("  %s   %5d %5d %5d %5d   %5d %5d %5d %5d   %4d %4d ; graded theta500 median %.2f (%.2f to %.1f), z %.2f ; heavy %.2f, z %.2f ; Dec %.1f to %.1f"
              % (s, *n[0], *n[1], *nl, np.median(d["th"]), d["th"].min(), d["th"].max(), np.median(d["z"]), np.median(h["th"]), np.median(h["z"]), d["dec"].min(), d["dec"].max()))
    save("sample", out)


def sample():
    if "sample" not in _G:
        d = np.load(tmp("sample3.npz"))
        k = d["ok"]
        c = {n: d[n][k] for n in d.files if n not in ("ok", "cov")}
        c["X"] = c["Mg"] / (FB * c["M"])
        c["rx"] = np.where(c["set"] == "S", c["ra"], ra180(c["ra"]))     # RA as each map wants it
        _G["sample"] = c
    return _G["sample"]


# ================================================================ reading rings: the ACT map is filtered in bands of rows and nothing filtered is kept
BANDROWS = 240


def _act_band(a):
    """sums over the pixels of rows r1 .. r2 - 1: map (or nothing) plus planted pictures, whole rows filtered, summed in the rings of every place"""
    r1, r2, bands, use_map = a
    P, W, pl = _G["P"], _G["W"], _G["pl"]
    ids = np.where((W[:, 0] < r2) & (W[:, 1] > r1))[0]
    if not len(ids):
        return None
    raw = act_rows(r1, r2).astype(float) if use_map else np.zeros((r2 - r1, NCOL))
    if pl is not None:
        for i in np.where((pl["w"][:, 0] < r2) & (pl["w"][:, 1] > r1))[0]:
            rr, cc, r, _, _ = act_disc(pl["ra"][i], pl["dec"][i], pl["line"][i][-1], r1, r2)
            raw[rr - r1, cc] += np.interp(r, pl["line"][i], pl["prof"][i], right=0.)
        if not use_map:
            blank = actgood()[1]
            raw[np.repeat(np.repeat(blank[r1 // CELL:(r2 + CELL - 1) // CELL], CELL, 0)[r1 % CELL:][:r2 - r1], CELL, 1)] = 0.
    F = []
    for b in bands:
        H = b2.hm(NCOL, FILT[b])
        o = np.empty((r2 - r1, NCOL), np.float32)
        for k in range(0, r2 - r1, 24):
            o[k:k + 24] = sfft.irfft(sfft.rfft(raw[k:k + 24], axis=1) * H, NCOL, axis=1)
        F.append(o)
    del raw
    good = actgood()[0]
    S, C, V = np.zeros((len(ids), len(bands), 2, NA)), np.zeros((len(ids), 2, NA)), np.zeros((len(ids), len(bands), 3))
    for n, i in enumerate(ids):
        ra0, dec0, th = P[i]
        rr, cc, r, dx, dy = act_disc(ra0, dec0, RMAX * th, r1, r2)
        g = good[rr // CELL, cc // CELL]
        rr, cc, x = rr[g], cc[g], r[g] / th
        j = np.searchsorted(EDG, x, side="right") - 1 + NA * (np.abs(dx[g]) > np.abs(dy[g]))
        C[n] = np.bincount(j, minlength=2 * NA)[:2 * NA].reshape(2, NA)
        o = x >= 5
        for q, f in enumerate(F):
            y = f[rr - r1, cc].astype(float)
            S[n, q] = np.bincount(j, y, minlength=2 * NA)[:2 * NA].reshape(2, NA)
            V[n, q] = o.sum(), y[o].sum(), (y[o] ** 2).sum()
    return ids, S, C, V


def act_read(ra, dec, th, bands=("base",), plants=None, use_map=True):
    """ring means [band, place, (all, north-south, east-west), ring] and pixel scatter in x 5 to 8 [band, place]"""
    P = np.column_stack([ra, dec, th]).astype(float)
    W = np.array([act_window(*p[:2], RMAX * p[2])[:2] for p in P])
    pl = None
    if plants is not None:
        pl = dict(ra=plants[0], dec=plants[1], line=plants[2], prof=plants[3])
        pl["w"] = np.array([act_window(a, d, l[-1])[:2] for a, d, l in zip(pl["ra"], pl["dec"], pl["line"])])
    actgood()
    _G.update(P=P, W=W, pl=pl)
    lo, hi = W[:, 0].min() // BANDROWS * BANDROWS, W[:, 1].max()
    out = pool_map(_act_band, [(r, min(r + BANDROWS, NROW), bands, use_map) for r in range(lo, hi, BANDROWS)], chunk=1)
    S, C, V = np.zeros((len(P), len(bands), 2, NA)), np.zeros((len(P), 2, NA)), np.zeros((len(P), len(bands), 3))
    for q in out:
        if q is not None:
            S[q[0]] += q[1]
            C[q[0]] += q[2]
            V[q[0]] += q[3]
    y = np.stack([S.sum(2) / np.maximum(C.sum(1), 1)[:, None], S[:, :, 0] / np.maximum(C[:, 0], 1)[:, None], S[:, :, 1] / np.maximum(C[:, 1], 1)[:, None]], 2)
    rms = np.sqrt(np.maximum(V[..., 2] / V[..., 0] - (V[..., 1] / V[..., 0]) ** 2, 0))
    return y.transpose(1, 0, 2, 3), rms.T


def _spt_ring(a):
    return b2.rings(*a[:3], files=a[3])


def spt_read(ra, dec, th, bands=("base",), plants=None, use_map=True):
    if plants is not None:
        v = np.zeros(b2.rows().size, np.float32)
        for a, d, l, p in zip(*plants):
            b2.plant(v, a, d, l, p)
        if use_map:
            v += np.load(tmp("raw.npy"))
        raw = "spt_%d.npy" % os.getpid()
        np.save(tmp(raw), v)
        files = []
        for b in bands:
            files.append("spt_%d_%s.npy" % (os.getpid(), b))
            b2.filter_file(tmp(raw), tmp(files[-1]), FILT[b])
            b2._MM.pop(files[-1], None)
    else:
        files = ["filt_%s.npy" % b for b in bands]
    q = pool_map(_spt_ring, [(a, d, t, tuple(files)) for a, d, t in zip(ra, dec, th)], chunk=8)
    if plants is not None:
        for f in files + [raw]:
            os.remove(tmp(f))
            b2._MM.pop(f, None)
    return np.array([[r[i][0] for r in q] for i in range(len(bands))]), np.array([[r[i][1] for r in q] for i in range(len(bands))])


def read_places(st, ra, dec, th, **kw):
    """st: set of every place ('S', 'D', 'N'); places of D and N are read together"""
    nb = len(kw.get("bands", ("base",)))
    y, rms = np.zeros((nb, len(ra), 3, NA)), np.zeros((nb, len(ra)))
    pl = kw.pop("plants", None)
    for m, f in ((st == "S", spt_read), (st != "S", act_read)):
        if m.any():
            q = None
            if pl is not None:
                k = (pl[4] == "S") if f is spt_read else (pl[4] != "S")
                idx = np.where(k)[0]
                q = (np.asarray(pl[0])[idx], np.asarray(pl[1])[idx], [pl[2][i] for i in idx], [pl[3][i] for i in idx])
            y[:, m], rms[:, m] = f(ra[m], dec[m], th[m], plants=q, **kw)
    return y, rms


# ================================================================ response of the rings to a circular picture, ACT
def act_kernel(band):
    if "K" + band not in _G:
        k = sfft.irfft((1 - b2.hm(NCOL, FILT[band])).astype(complex), NCOL)
        _G["K" + band] = k[:NCOL // 2 + 1]
    return _G["K" + band]


def act_response(ra0, dec0, th, band="base", halves=False):
    """as response() of my GOC2: matrix [ring (x 3), node]; the picture is cut where the map is blank and filtered like the map (the filter is its own transpose)"""
    from scipy.sparse import csr_matrix
    good, blank = actgood()
    rad = RMAX * th
    r1, r2, _, _ = act_window(ra0, dec0, rad)
    rr = np.arange(r1, r2)
    dec = act_dec(rr)
    px = 0.5 * np.cos(np.radians(dec))
    npic, nw = int(np.ceil(min(RPIC, NODES[-1] * th) / px.min())) + 1, int(np.ceil(rad / px.min())) + 3
    n = np.arange(-npic, npic + 1)
    cc = int(round(21600 - 120 * ra0)) + n
    r = 60 * sep_deg(act_ra(cc)[None, :], dec[:, None], ra0, dec0)
    cell = (rr[:, None] // CELL, (cc % NCOL)[None, :] // CELL)
    keep = ~blank[cell]
    g = good[cell] & (r < rad)
    x = r / th
    jr = np.searchsorted(EDG, x, side="right") - 1
    if halves:
        dx = np.abs((act_ra(cc)[None, :] - ra0) * 60 * np.cos(np.radians(0.5 * (dec + dec0)))[:, None])
        jr = jr + NA * (dx > np.abs((dec - dec0) * 60)[:, None])
    nj = NA * (2 if halves else 1)
    cnt = np.bincount(jr[g], minlength=nj)[:nj].astype(float)
    D = npic + nw
    L = sfft.next_fast_len(2 * D + 1, real=True)
    K = act_kernel(band)[:D + 1]
    ker = np.zeros(L)
    ker[:D + 1] = K
    ker[L - D:] = K[:0:-1]
    fk = sfft.rfft(ker).real.astype(np.float32)
    kk = keep & (x < NODES[-1])
    xi = x[kk]
    b = np.clip(np.searchsorted(NODES, xi, side="right") - 1, 0, len(NODES) - 2)
    t = (xi - NODES[b]) / (NODES[b + 1] - NODES[b])
    npix = int(kk.sum())
    S = csr_matrix((np.concatenate([1 - t, t]), (np.concatenate([b, b + 1]), np.tile(np.arange(npix), 2))), shape=(len(NODES), npix))
    A = np.zeros((nj, len(NODES)))
    for j in range(nj):
        W = np.where(g & (jr == j), 1. / max(cnt[j], 1.), 0.).astype(np.float32)
        q = np.where(W.any(1))[0]
        full = np.zeros((len(rr), len(n)), np.float32)
        full[q] = W[q] - sfft.irfft(sfft.rfft(W[q], L, axis=1) * fk, L, axis=1)[:, :len(n)]
        A[j] = S @ full[kk].astype(float)
    if halves:
        c1, c2 = cnt[:NA, None], cnt[NA:, None]
        return np.concatenate([(A[:NA] * c1 + A[NA:] * c2) / np.maximum(c1 + c2, 1), A])
    return A


def _resp_job(a):
    st, ra, dec, th, kw = a
    return (b2.response(ra, dec, th, **kw) if st == "S" else act_response(ra, dec, th, **kw)).astype(np.float32)


def responses(st, ra, dec, th, **kw):
    use_flags("S")
    actgood()
    act_kernel(kw.get("band", "base"))
    for q in ("flags.npy", "kern_%s.npy" % kw.get("band", "base")):
        b2.mem(q)
    return np.array(pool_map(_resp_job, [(s, a, d, t, kw) for s, a, d, t in zip(st, ra, dec, th)], chunk=8), np.float32)


# ================================================================ made-up clusters: pictures by the separate route of my GOC2 (SI units, pressure summed inwards, line of sight, two-dimensional smoothing)
def _brute_job(a):
    M, z, th, beam = a
    b2.BEAM = beam                                                       # in this worker only
    c = b2.c500_dj19(M, z)
    l, i = b2.brute_profile(M, z, th, c, SHELLS, [1., 1., 0, 0])
    _, o = b2.brute_profile(M, z, th, c, SHELLS, [0, 0, 1., 1.])
    return l, i, o


# ================================================================ empty places
def gal_l(ra, dec):
    a, d = np.radians(np.asarray(ra, float) - 192.85948), np.radians(dec)
    d0 = np.radians(27.12825)
    return (122.93192 - np.degrees(np.arctan2(np.cos(d) * np.sin(a), np.sin(d) * np.cos(d0) - np.cos(d) * np.sin(d0) * np.cos(a)))) % 360


def avoid_table():
    if "avoid" not in _G:
        c = catalogue()
        t = np.where(np.isfinite(c["th"]), np.minimum(np.nan_to_num(c["th"]), 60.), 3.)
        o = np.argsort(c["dec"])
        _G["avoid"] = c["ra"][o], c["dec"][o], t[o]
    return _G["avoid"]


def touches(ra, dec, th):
    """would a circle of 2 R500 here touch the 2 R500 circle of any cluster of the catalogue?"""
    a, d, t = avoid_table()
    i, j = np.searchsorted(d, [dec - 3, dec + 3])
    return bool((60 * sep_deg(a[i:j], d[i:j], ra, dec) < 2 * t[i:j] + 2 * th).any())


def _place_job(a):
    """a random empty place for a cluster: same size, declination within 3 degrees, in the half of the sky the catalogue covers"""
    seed, st, dec0, th = a
    rng = np.random.default_rng(seed)
    for _ in range(40000):
        lo, hi = (max(dec0 - 3, -70.), min(dec0 + 3, -42.)) if st == "S" else (dec0 - 3, dec0 + 3)
        dec = np.degrees(np.arcsin(rng.uniform(np.sin(np.radians(lo)), np.sin(np.radians(hi)))))
        ra = rng.uniform(310, 412.5) if st == "S" else rng.uniform(-180, 180)
        if st != "S":
            r, q = int(round(120 * dec + 7559.5)), int(round(21600 - 120 * ra)) % NCOL
            if not (0 <= r < NROW) or not actgood()[0][r // CELL, q // CELL] or gal_l(ra, dec) < 180:
                continue
        if touches(ra, dec, th):
            continue
        if (b2.coverage if st == "S" else act_coverage)((ra, dec, th)).min() >= 0.9:
            return ra, dec
    return np.nan, np.nan


def empty_places(c, seed, k=1):
    """[cluster, k, 2]; the seed fixes them"""
    use_flags("S")
    b2.mem("flags.npy")
    actgood()
    avoid_table()
    n = len(c["th"])
    q = pool_map(_place_job, [((seed, int(c["num"][i]), j), c["set"][i], c["dec"][i], c["th"][i]) for i in range(n) for j in range(k)], chunk=20)
    return np.array(q).reshape(n, k, 2)


def set_thg(new=True):
    b2.THG = THG_NEW if new else THG_OLD


def st_operator():
    """ACT: the response matrix against the plain way (picture on the pixels, cut where the map is blank, whole rows filtered, ring means); pixel positions"""
    print("== ACT: THE FILTER ON MODEL PICTURES ==")
    from astropy.wcs import WCS
    from astropy.io import fits
    h = fits.Header.fromstring(open(os.path.join(ACT, "header_ComptonY.fits"), "rb").read(2880 * 2).decode("ascii", "ignore"), sep="")
    w = WCS(h, naxis=2)
    rng = np.random.default_rng(3)
    i, j = rng.integers(0, NROW, 20000), rng.integers(0, NCOL, 20000)
    a, d = w.wcs_pix2world(j, i, 0)
    e = np.maximum(np.abs(((a - act_ra(j) + 180) % 360 - 180)) * np.cos(np.radians(d)), np.abs(d - act_dec(i))) * 120
    print("  20,000 pixel positions against the header's own coordinates (astropy): largest difference %.1e pixel" % e.max())
    set_thg()
    use = ((0.6e14, .42, -40.), (1.0e14, .45, -56.), (1.5e14, .4, 12.), (2.2e14, .6, -8.), (2e14, .15, 8.), (6e14, .5, -25.), (5e14, .12, 14.))
    worst = {}
    for M, z, dec0 in use:
        th = float(np.degrees(b2.r500_mpc(M, z) / b2.da_mpc(z)[0]) * 60)
        ra, dec = _place_job((int(M / 1e12), "D", dec0, th))
        c = b2.c500_dj19(M, z)
        b2.BEAM = 1.6
        sh = [.41, .41, .76, .76]
        line, prof = b2.brute_profile(M, z, th, c, SHELLS, sh)
        b2.BEAM = BEAMS["S"]
        y, _ = act_read(np.array([ra]), np.array([dec]), np.array([th]), bands=("base", "high"), plants=([ra], [dec], [line], [prof]), use_map=False)
        T = b2.at_theta(b2.profiles(c, b2.r500_mpc(M, z), z, beam=1.6), np.array([th]))[0]
        for q, band in enumerate(("base", "high")):
            A = act_response(ra, dec, th, band, True)
            m = mm(A, mm(np.array(sh + [0.]), T)).reshape(3, NA)
            u = y[q, 0] / b2.yunit(M, z)
            dd = (u - m) / abs(u[0, 0])
            worst[band] = max(worst.get(band, 0), np.abs(dd).max())
            if q == 0:
                print("  M %.1e z %.2f theta500 %5.2f at %.1f %.1f; difference in units of the central value (1e-4), all rings: %s" % (M, z, th, ra, dec, " ".join("%+.0f" % (1e4 * v) for v in dd[0])))
                print("       ring means over the unit, all: %s" % " ".join("%.3f" % v for v in u[0]))
    print("largest difference over all, north-south and east-west rings: %s of the central value" % ", ".join("%s %.1e" % v for v in worst.items()))
    save("operator", dict(pixel=float(e.max()), **{k: float(v) for k, v in worst.items()}))


def st_empty(tag="w"):
    """the empty places that give the weights of the rings: 8 per cluster on the South Pole map, 4 on ACT; with the rings read there (both filters) and their responses.
    tag 'w': the weights; other tags ('m1', 'm2', ...): one more place per cluster each, for the mocks"""
    c = sample()
    n = len(c["th"])
    K = np.array([KEMPTY[s] for s in c["set"]]) if tag == "w" else np.ones(n, int)
    i, k = np.repeat(np.arange(n), K), np.concatenate([np.arange(q) for q in K])
    seed = dict(w=11).get(tag, 1000 + sum(ord(q) * 31 ** j for j, q in enumerate(tag)))
    use_flags("S")
    b2.mem("flags.npy")
    actgood()
    avoid_table()
    p = np.array(pool_map(_place_job, [((seed, int(c["num"][a]), int(b)), c["set"][a], c["dec"][a], c["th"][a]) for a, b in zip(i, k)], chunk=20))
    lost = ~np.isfinite(p[:, 0])
    if lost.any():
        print("  no empty place found for %d" % lost.sum())
    q = ~lost
    y = np.zeros((2, len(i), 3, NA)) * np.nan
    rms = np.zeros((2, len(i))) * np.nan
    y[:, q], rms[:, q] = read_places(c["set"][i][q], p[q, 0], p[q, 1], c["th"][i][q], bands=("base", "high"))
    np.savez(tmp("empty_%s.npz" % tag), i=i, k=k, ra=p[:, 0], dec=p[:, 1], y=y.astype(np.float32), rms=rms)
    print("== EMPTY PLACES '%s' == %s ; not found %d" % (tag, ", ".join("%s %d" % (s, (c["set"][i] == s).sum()) for s in SETS), lost.sum()))


MASSF = {"m075": 0.75, "m110": 1.10}
GASP = b2.GASP


def tag_pos(tag):
    """'real': the clusters' own places; anything else: places stored under that tag"""
    c = sample()
    if tag == "real":
        return c, c["rx"], c["dec"]
    q = np.load(tmp("pos_%s.npz" % tag))
    return c, q["ra"], q["dec"]


def st_resp(tag, what="base"):
    """responses of the rings at the places of the clusters; no map value is read"""
    c, ra, dec = tag_pos(tag)
    kw = dict(halves=True) if what == "base" else dict(band="high") if what == "high" else {}
    f = MASSF.get(what, 1.) ** (1 / 3.)
    A = np.zeros((len(ra), NA * (3 if what == "base" else 1), len(NODES)), np.float32)
    k = np.isfinite(ra)
    A[k] = responses(c["set"][k], ra[k], dec[k], c["th"][k] * f, **kw)
    np.save(tmp("A_%s_%s.npy" % (tag, what)), A)
    print("responses %s %s: %d places" % (tag, what, k.sum()))


# ================================================================ stack and fit of one set
SCAT = 0.4                                                              # scatter of every gas shell between clusters, put into the weights of the rings


def noise_of(c, tag="w", band=0):
    """the empty places as [place, ring] with the cluster each belongs to"""
    q = np.load(tmp("empty_%s.npz" % tag))
    k = np.isfinite(q["ra"])
    return dict(i=q["i"][k], v=q["y"][band][k][:, 0].astype(float), rms=q["rms"][band][k])


def pick_noise(E, k):
    """rows of the clusters k (boolean over all), renumbered"""
    new = np.cumsum(k) - 1
    q = k[E["i"]]
    return dict(i=new[E["i"][q]], v=E["v"][q], rms=E["rms"][q])


def analyse3(d, A, E, beam, nboot=1000, seed=1, shells=SHELLS, cfac=1., xcut=XCUT, use=None, nonneg=False, bracket=False, equal=False, full=False, prof=None, Ci=None):
    """One set, one sample. d: table with y [n, ring] in map units, rms, M, z, th, X; A [n, ring, node]; E: rings at the empty places.
    Weighted mean of y over sigma_T / (m_e c^2) P500 R500; gas shells of constant share and the neighbours' term by least squares; the rings are weighted by the
    covariance from the empty places plus a 40 % scatter of every gas shell about the X-ray share; errors from resampling whole clusters with these weights held."""
    set_thg()
    n = len(d["M"])
    M, z, th = d["M"], d["z"], d["th"]
    w = np.ones(n) if equal else b2.weights(M, z, th, d["rms"])
    yu = b2.yunit(M, z)
    use = np.ones(NA, bool) if use is None else use
    Y = d["y"] / yu[:, None]
    Mm, zm = (w * M).sum() / w.sum(), (w * z).sum() / w.sum()
    c = b2.c500_dj19(Mm, zm) * cfac
    P = b2.profiles(c, b2.r500_mpc(Mm, zm), zm, shells, xcut, beam, b2.nelson(c, zm) if bracket else None) if prof is None else prof
    ns = len(shells) - 1
    T = np.einsum("irb,ikb->ikr", A, b2.at_theta(P, th), optimize=True)                    # cluster, component, ring
    nk = ns + 1
    X = (w * d["X"]).sum() / w.sum()
    if Ci is None:
        K = np.bincount(E["i"], minlength=n)
        V = E["v"] * (w[E["i"]] / yu[E["i"]] * d["rms"][E["i"]] / E["rms"] / np.sqrt(K[E["i"]]))[:, None]
        Q = (w[:, None, None] * T[:, :ns]).reshape(-1, NA) * SCAT * X
        C = (mm(V.T, V) + mm(Q.T, Q)) / w.sum() ** 2
        Ci = np.linalg.inv(C[np.ix_(use, use)])
    Tu, Yu = T[:, :, use], Y[:, use]
    nu = int(use.sum())
    Tf = Tu.reshape(n, -1)
    rng = np.random.default_rng(seed)
    cnt = np.vstack([np.ones(n)] + [np.bincount(rng.integers(0, n, n), minlength=n) for _ in range(nboot)]).astype(float)
    W = cnt * w
    WS = W.sum(1)
    Yb = mm(W, Yu) / WS[:, None]
    Db = (mm(W, Tf) / WS[:, None]).reshape(nboot + 1, nk, nu)
    DC = np.einsum("bki,ij->bkj", Db, Ci)
    if nonneg:
        pb = np.array([b2.fit_nonneg(Db[i].T, Yb[i], Ci, ns)[0] for i in range(nboot + 1)])
    else:
        pb = np.linalg.solve(np.einsum("bki,bli->bkl", DC, Db), np.einsum("bki,bi->bk", DC, Yb)[..., None])[..., 0]
    r = Yb[0] - mm(pb[0], Db[0])
    chi2 = float(mm(mm(r, Ci), r))
    Xb = mm(W, d["X"]) / WS
    sh = lambda a, b: b2.share_between(pb, c, shells, a, b)
    return pack(sh(0, 1), sh(1, 2), sh(2, shells[-1]), Xb, n=n, neff=float(w.sum() ** 2 / (w ** 2).sum()), M=float(Mm), z=float(zm), th=float((w * th).sum() / w.sum()), c500=float(c), chi2=chi2, dof=nu - nk,
                shells=pb[0, :ns].tolist(), e_shells=pb[1:, :ns].std(0, ddof=1).tolist(), A=float(pb[0, ns]), e_A=float(pb[1:, ns].std(ddof=1)),
                keep=dict(Ym=mm(w, Y) / w.sum(), T=T, w=w, p=pb[0], prof=P, Ci=Ci, model=mm(pb[0], np.tensordot(w, T, (0, 0)) / w.sum()),
                          err=np.sqrt(np.diag(np.cov((mm(W[1:], Y) / WS[1:, None]).T))) if nboot > 2 else None) if full else None)


def pack(si, so, sf, X, keep=None, **kw):
    """a result: values from the sample itself (first entry) and the resamplings (the rest)"""
    e = lambda q: float(np.std(q[1:], ddof=1)) if len(q) > 2 else 0.
    o = dict(s_in=float(si[0]), e_in=e(si), s_out=float(so[0]), e_out=e(so), s_far=float(sf[0]), e_far=e(sf), X=float(X[0]), e_X=e(X), S=float(so[0] - X[0]), e_S=e(so - X), R=float(so[0] / X[0]), e_R=e(so / X), **kw)
    o["sig_S"] = o["S"] / o["e_S"] if o["e_S"] else 0.
    o["b"] = dict(si=np.asarray(si), so=np.asarray(so), sf=np.asarray(sf), X=np.asarray(X))
    if keep is not None:
        o["_"] = keep
    return o


def join(rs, v=None):
    """sets joined by the inverse variance of s_out; X, the inner share and the resamplings with the same weights"""
    v = np.array([1 / r["e_out"] ** 2 for r in rs]) if v is None else np.array(v)
    v = v / v.sum()
    f = lambda q: sum(a * r["b"][q] for a, r in zip(v, rs))
    return pack(f("si"), f("so"), f("sf"), f("X"), n=int(sum(r["n"] for r in rs)), weights=v.tolist())


def ratio(g, h):
    q = (g["b"]["so"] / g["b"]["X"]) / (h["b"]["so"] / h["b"]["X"])
    e = float(np.std(q[1:], ddof=1))
    return dict(RR=float(q[0]), e_RR=e, sig_RR=float((q[0] - 1) / e), below1=float((q[1:] < 1).mean()))


def word(g, h):
    q = ratio(g, h)
    return b2.word_of(g["S"], g["e_S"], q["sig_RR"], g["s_out"], g["e_out"]), q


def show(nm, r, more=True):
    return ("%-22s n %4d%s | s_in %.3f+-%.3f s_out %.3f+-%.3f s_far %+.2f+-%.2f | X %.3f+-%.3f | S %+.3f+-%.3f = %+.1f sigma | R %.2f+-%.2f%s"
            % (nm, r["n"], " (eff %3.0f) M %.2e z %.2f th %4.1f c %.2f" % (r["neff"], r["M"], r["z"], r["th"], r["c500"]) if "neff" in r and more else "", r["s_in"], r["e_in"], r["s_out"], r["e_out"], r["s_far"], r["e_far"],
               r["X"], r["e_X"], r["S"], r["e_S"], r["sig_S"], r["R"], r["e_R"], " | chi2 %.1f/%d" % (r["chi2"], r["dof"]) if "chi2" in r else ""))


def strip(r):
    return {k: v for k, v in r.items() if k not in ("_", "b")}


# ================================================================ GOC2's half: my own program, sample, pixels, weights and resamplings of GOC2, unchanged
VARS = ("as written", "no gas share below zero", "rings inside 0.5 R500 left out", "filter m 300 to 360", "concentration x 0.7", "concentration x 1.4", "true mass 0.75", "true mass 1.10",
        "turbulence bracket", "neighbours all the way in", "last shell 2 to 6", "equal weights", "CTS500 above the cut", "PCONT < 0.02", "without the 5 that raise S most", "5 sigma off removed",
        "beam 5 % wider", "beam 5 % narrower")


def old_result(r):
    """a result of blind2.analyse in the form used here"""
    g, sh = r["_"], r["shells"]
    f = lambda a, b: np.asarray(a).tolist() + np.asarray(b).tolist()
    x2 = g["x2"]
    sf = b2.share_between(g["pb"], r["c500"], g["sh"], 2, x2)
    o = pack(np.r_[r["s_in"], g["si"]], np.r_[r["s_out"], g["so"]], np.r_[r["s_far"], sf], np.r_[r["X"], g["X"]], n=r["n"], neff=r["neff"], M=r["M"], z=r["z"], th=r["th"], c500=r["c500"], chi2=r["chi2"], dof=r["dof"],
             shells=r["shells"], e_shells=r["e_shells"], A=r["A"], e_A=r["e_A"])
    return o


def old_analyse(d, A, **kw):
    r = b2.analyse(d, A, full=True, **kw)
    r["_"]["sh"] = kw.get("shells", SHELLS)
    r["_"]["x2"] = r["_"]["sh"][-1]
    return r


def st_half():
    """every number of GOC2's half that is needed: my program of GOC2 run again on the ring means it stored; compared with what it printed then"""
    set_thg(False)
    use_flags("old")
    out = {}
    for what in ("base", "high", "m075", "m110"):
        if not os.path.exists(tmp("real_A_%s.npy" % what)):
            b2.st_resp("real", what)
    T = {nm: b2.table("real", nm) for nm in ("graded", "light", "medium", "heavy")}
    base = {nm: old_analyse(*T[nm]) for nm in T}
    out["as written"] = {nm: old_result(base[nm]) for nm in T}
    two = ("graded", "heavy")
    both = lambda **kw: {nm: old_result(old_analyse(*T[nm], **kw)) for nm in two}
    pick = lambda nm, k: (sub(T[nm][0], k), T[nm][1][k])
    out["no gas share below zero"] = both(nonneg=True)
    out["rings inside 0.5 R500 left out"] = both(use=XM > 0.5)
    out["filter m 300 to 360"] = {nm: old_result(old_analyse(*b2.table("real", nm, "high"))) for nm in two}
    out["concentration x 0.7"], out["concentration x 1.4"] = both(cfac=0.7), both(cfac=1.4)
    for key, f, v in (("m075", .75, "true mass 0.75"), ("m110", 1.10, "true mass 1.10")):
        q = {}
        for nm in two:
            d, A = b2.table("real", nm, key)
            d["M"], d["th"], d["X"] = d["M"] * f, d["th"] * f ** (1 / 3.), d["X"] * f ** (GASP / 3 - 1)
            q[nm] = old_result(old_analyse(d, A))
        out[v] = q
    out["turbulence bracket"] = both(bracket=True)
    out["neighbours all the way in"] = both(xcut=0.)
    out["last shell 2 to 6"] = both(shells=np.array([0, .3, 1, 2, 6.]))
    out["equal weights"] = both(equal=True)
    out["CTS500 above the cut"] = {nm: old_result(old_analyse(*pick(nm, T[nm][0]["cts"] > 50))) for nm in two}
    out["PCONT < 0.02"] = {nm: old_result(old_analyse(*pick(nm, T[nm][0]["pcont"] < 0.02))) for nm in two}
    top, _ = b2.raisers(*T["graded"], base["graded"])
    k = np.ones(len(T["graded"][0]["M"]), bool)
    k[top] = False
    out["without the 5 that raise S most"] = dict(graded=old_result(old_analyse(*pick("graded", k))), heavy=out["as written"]["heavy"])
    o = {nm: b2.outliers(T[nm][0], base[nm]) for nm in two}
    out["5 sigma off removed"] = {nm: old_result(old_analyse(*pick(nm, ~o[nm]))) for nm in two}
    out["beam 5 % wider"] = out["beam 5 % narrower"] = out["as written"]
    # half of the fitted gas outside R500 taken out of the rings
    q = {}
    for nm in two:
        d, A = T[nm]
        g = base[nm]["_"]
        d = dict(d)
        d["y"] = d["y"] - 0.5 * np.einsum("ikr,k->ir", g["T"][:, 2:4], g["p"][2:4]) * b2.yunit(d["M"], d["z"])[:, None]
        q[nm] = old_result(old_analyse(d, A))
    out["sabotage"] = q
    pickle.dump(out, open(tmp("half.pkl"), "wb"))
    set_thg()
    ref = json.load(open(os.path.join(REPO, "closure_2026_12_22", "GOC2_deeper_pressure_map", "blind", "blind2.json")))
    dev = max(abs(out["as written"][nm][q] - ref["real_base"][nm][q]) for nm in T for q in ("s_in", "e_in", "s_out", "e_out", "X", "S", "e_S"))
    names = {r["name"]: r for r in ref["real_vary"]}
    old = {"as written": "as written", "no gas share below zero": "no gas share below zero", "rings inside 0.5 R500 left out": "rings inside 0.5 R500 left out", "filter m 300 to 360": "own filter m 300 to 360",
           "concentration x 0.7": "concentration x 0.7", "concentration x 1.4": "concentration x 1.4", "true mass 0.75": "true mass 0.75 of the catalogue's", "true mass 1.10": "true mass 1.10 of the catalogue's",
           "turbulence bracket": "turbulence bracket (Nelson et al. 2014)", "neighbours all the way in": "neighbours' term all the way in", "last shell 2 to 6": "last shell 2 to 6", "equal weights": "equal weights",
           "CTS500 above the cut": "CTS500 > 50", "PCONT < 0.02": "PCONT < 0.02", "without the 5 that raise S most": "without the 5 that raise S most", "5 sigma off removed": "more than 5 sigma off removed"}
    dv = max(max(abs(out[v]["graded"]["s_out"] - names[o]["s_out"]), abs(out[v]["graded"]["S"] - names[o]["S"]), abs(out[v]["heavy"]["s_out"] - names[o]["s_out_h"])) for v, o in old.items())
    print("== GOC2'S HALF (my own program and numbers of GOC2) ==")
    print("  largest difference from the numbers printed then: as written %.1e, over the 15 variations %.1e" % (dev, dv))
    for nm in T:
        print("  " + show(nm, out["as written"][nm]))
    print("  half of the fitted gas outside R500 taken out: " + show("graded", out["sabotage"]["graded"], False))
    save("half", dict(dev=dev, dev_variations=dv, **{nm: strip(out["as written"][nm]) for nm in T}))


def half():
    if "half" not in _G:
        _G["half"] = pickle.load(open(tmp("half.pkl"), "rb"))
    return _G["half"]


# ================================================================ mocks: every cluster of the new sets planted at an empty place, literally into the pixels before the filter
def pictures():
    fn = tmp("pictures.pkl")
    if not os.path.exists(fn):
        c = sample()
        b2.cosmo()
        pickle.dump(pool_map(_brute_job, [(M, z, t, BEAMS[s]) for M, z, t, s in zip(c["M"], c["z"], c["th"], c["set"])], chunk=8), open(fn, "wb"))
    return pickle.load(open(fn, "rb"))


def st_mock(tag):
    """needs `empty TAG` (one place per cluster, rings of the map alone). Adds the rings of the planted gas alone, inside R500 and 1 to 4 R500 apart, each with the full share, and the responses at these places."""
    c = sample()
    pic = pictures()
    q = np.load(tmp("empty_%s.npz" % tag))
    ra, dec = q["ra"], q["dec"]
    k = np.where(np.isfinite(ra))[0]
    out = {}
    for j, nm in ((1, "inside"), (2, "outside")):
        y = np.zeros((len(ra), NA))
        y[k] = read_places(c["set"][k], ra[k], dec[k], c["th"][k], use_map=False, plants=(ra[k], dec[k], [pic[i][0] for i in k], [pic[i][j] for i in k], c["set"][k]))[0][0][:, 0]
        out[nm] = y
    A = np.zeros((len(ra), NA, len(NODES)), np.float32)
    A[k] = responses(c["set"][k], ra[k], dec[k], c["th"][k])
    np.savez(tmp("mock_%s.npz" % tag), A=A, **out)
    print("mock %s: %d places planted" % (tag, len(k)), flush=True)


TRUTHS = (("empty", 0., 0.), ("0.76", .43, .76), ("as inside", .43, .43), ("0.30", .43, .30))
BINS = ("graded", "light", "medium", "heavy")


def _mocksum_job(a):
    tag, boot = a
    c = sample()
    q, m = np.load(tmp("empty_%s.npz" % tag)), np.load(tmp("mock_%s.npz" % tag))
    E = noise_of(c)
    fin = np.isfinite(q["ra"])
    noise, rms, A, yi, yo = q["y"][0][:, 0].astype(float), q["rms"][0], m["A"], m["inside"], m["outside"]
    out = {}
    small = (c["th"] >= 1.5) & (c["th"] <= 2.5)
    for s in SETS + ("small",):
        for nm in BINS if s != "small" else ("graded", "heavy"):
            k = (c["set"] == s if s != "small" else (small & (c["set"] != "S"))) & in_bin(c, nm) & fin
            d = sub(c, k)
            d["rms"] = rms[k]
            En, Ak, beam = pick_noise(E, k), A[k].astype(float), BEAMS[s if s != "small" else "D"]
            prof = Ci = None
            for t, si, so in TRUTHS:
                if nm == "heavy" and t != "empty":
                    si = .57
                    so = .57 if t == "as inside" else so
                for noisy in ((True, False) if t != "empty" else (True,)):
                    d["y"] = (noise[k] if noisy else 0.) + si * yi[k] + so * yo[k]
                    r = analyse3(d, Ak, En, beam, nboot=boot if noisy else 2, seed=SEED.get(s, 24) + 10 * (nm == "heavy"), full=True, prof=prof, Ci=Ci)
                    prof, Ci = r["_"]["prof"], r["_"]["Ci"]
                    out[(s, nm, t, noisy)] = {v: r[v] for v in ("s_in", "e_in", "s_out", "e_out", "s_far", "X", "S", "e_S", "sig_S", "chi2")} | dict(bso=r["b"]["so"], bX=r["b"]["X"], bsi=r["b"]["si"], bsf=r["b"]["sf"])
    return out


def mock_tags():
    import glob
    return sorted((os.path.basename(f)[5:-4] for f in glob.glob(tmp("mock_*.npz"))), key=lambda q: (len(q), q))


def st_mocksum():
    tags = mock_tags()
    res = pool_map(_mocksum_job, [(t, 300) for t in tags], chunk=1)
    n = len(res)
    print("== CHECKS 2, 3 AND 4: %d mocks, every new cluster at an empty place of its map, gas planted into the pixels before the filter ==" % n)
    print("   planted inside 0.43 (heavy 0.57); mean over the mocks +- its error, the same without the map's noise (planted pictures alone), scatter between mocks, resampling error")
    out = {}
    for s in SETS + ("small",):
        for nm in BINS if s != "small" else ("graded", "heavy"):
            for t, si, so in TRUTHS:
                if nm == "heavy" and t != "empty":
                    si = .57
                    so = .57 if t == "as inside" else so
                v = {q: np.array([r[(s, nm, t, True)][q] for r in res]) for q in ("s_in", "s_out", "e_in", "e_out", "S", "e_S", "sig_S", "chi2")}
                b = [np.mean([r[(s, nm, t, False)][q] for r in res]) for q in ("s_in", "s_out")] if t != "empty" else (0., 0.)
                o = dict(planted=[si, so], mean_in=v["s_in"].mean(), mean_out=v["s_out"].mean(), sd_in=v["s_in"].std(ddof=1), sd_out=v["s_out"].std(ddof=1), err_in=np.median(v["e_in"]), err_out=np.median(v["e_out"]), noiseless=list(b), chi2=np.median(v["chi2"]), e_S=np.median(v["e_S"]))
                o["ok_noiseless"] = bool(abs(b[0] - si) < .05 and abs(b[1] - so) < .05)
                out["%s %s %s" % (s, nm, t)] = o
                if nm in ("graded", "heavy") or t == "0.76":
                    print("  %-5s %-7s %-9s %.2f/%.2f | s_in %.3f +- %.3f (alone %.3f; sd %.3f err %.3f)  s_out %.3f +- %.3f (alone %.3f; sd %.3f err %.3f) | chi2 %.1f | %s" % (s, nm, t, si, so, o["mean_in"], o["sd_in"] / n ** .5, b[0], o["sd_in"], o["err_in"], o["mean_out"], o["sd_out"] / n ** .5, b[1],
                          o["sd_out"], o["err_out"], o["chi2"], "within 0.05" if o["ok_noiseless"] else "OFF BY MORE THAN 0.05"))
    save("mocks", out)


# ================================================================ reading the clusters (tag 'real', once) or the rehearsal (every cluster moved by 1 to 3 degrees, gas planted there)
def _shift_job(a):
    seed, st, ra0, dec0, th = a
    rng = np.random.default_rng(seed)
    for _ in range(4000):
        t, p = np.sqrt(rng.uniform(1, 9)), rng.uniform(0, 2 * np.pi)
        dec = dec0 + t * np.cos(p)
        ra = ra0 + t * np.sin(p) / np.cos(np.radians(dec))
        if st == "S":
            if not (305 < ra < 417 and -71 < dec < -41.5):
                continue
        elif not -180 < ra < 180:
            continue
        if 1 <= sep_deg(ra, dec, ra0, dec0) <= 3 and (b2.coverage if st == "S" else act_coverage)((ra, dec, th)).min() >= 0.9:
            return ra, dec
    return np.nan, np.nan


def st_shiftpos(tag, seed="5"):
    c = sample()
    use_flags("S")
    b2.mem("flags.npy")
    actgood()
    p = np.array(pool_map(_shift_job, [((int(seed), int(n)), s, a, d, t) for n, s, a, d, t in zip(c["num"], c["set"], c["rx"], c["dec"], c["th"])], chunk=20))
    np.savez(tmp("pos_%s.npz" % tag), ra=p[:, 0], dec=p[:, 1])
    print("positions '%s': %d of %d clusters moved by 1 to 3 degrees" % (tag, np.isfinite(p[:, 0]).sum(), len(p)))


REHEARSAL = dict(graded=(.43, .76), heavy=(.57, .57))


def st_read(tag, plant="0"):
    """ring means at the places of tag: both filters, and with the rings of 0.75 and 1.10 of the mass"""
    c, ra, dec = tag_pos(tag)
    k = np.isfinite(ra)
    n = len(ra)
    pl = None
    if int(plant):
        pic = pictures()
        g = graded(c)
        prof = [REHEARSAL["graded" if g[i] else "heavy"][0] * pic[i][1] + REHEARSAL["graded" if g[i] else "heavy"][1] * pic[i][2] for i in np.where(k)[0]]
        pl = (ra[k], dec[k], [pic[i][0] for i in np.where(k)[0]], prof, c["set"][k])
    out = {}
    for f, bands, names in ((1., ("base", "high"), ("base", "high")), (MASSF["m075"] ** (1 / 3.), ("base",), ("m075",)), (MASSF["m110"] ** (1 / 3.), ("base",), ("m110",))):
        y, rms = read_places(c["set"][k], ra[k], dec[k], c["th"][k] * f, bands=bands, plants=pl)
        for j, nm in enumerate(names):
            out["y_" + nm], out["rms_" + nm] = np.zeros((n, 3, NA)) * np.nan, np.zeros(n) * np.nan
            out["y_" + nm][k], out["rms_" + nm][k] = y[j], rms[j]
    np.savez(tmp("rings_%s.npz" % tag), **out)
    print("rings read, '%s': %d places%s" % (tag, k.sum(), ", with planted gas" if pl else ""))


def table(tag, st, nm, what="base", col=0, extra=None):
    """one set, one sample: table, responses, empty places"""
    c, ra, _ = tag_pos(tag)
    key = (tag, what)
    if ("rings",) + key not in _G:
        q = np.load(tmp("rings_%s.npz" % tag))
        _G[("rings",) + key] = q["y_" + what], q["rms_" + what]
        _G[("A",) + key] = np.load(tmp("A_%s_%s.npy" % key), mmap_mode="r")
    y, rms = _G[("rings",) + key]
    A = _G[("A",) + key]
    k = (c["set"] == st) & in_bin(c, nm) & np.isfinite(ra)
    if extra is not None:
        k = k & extra(c, k)
    d = sub(c, k)
    d["y"], d["rms"] = y[k][:, col], rms[k]
    ek = ("E", what == "high", col)
    if ek not in _G:
        q = np.load(tmp("empty_w.npz"))
        _G[ek] = dict(i=q["i"], v=q["y"][int(what == "high")][:, col].astype(float), rms=q["rms"][int(what == "high")])
    return d, np.array(A[k][:, NA * col:NA * (col + 1)], float), pick_noise(_G[ek], k)


SEED = {"S": 21, "D": 22, "N": 23}


def one(tag, st, nm, what="base", col=0, extra=None, prep=None, **kw):
    d, A, E = table(tag, st, nm, what, col, extra)
    if prep is not None:
        prep(d)
    return analyse3(d, A, E, kw.pop("beam", BEAMS[st]), seed=SEED[st] + 10 * (nm == "heavy"), **kw)


def ringnoise(st):
    """noise of a ring mean against theta500 from the empty places of the set: quadratic in log theta500, per ring, at the median pixel scatter"""
    c = sample()
    q = np.load(tmp("empty_w.npz"))
    k = c["set"][q["i"]] == st
    med = np.median(q["rms"][0][k])
    v = q["y"][0][k][:, 0] * (med / q["rms"][0][k])[:, None]
    lt = np.log(c["th"][q["i"][k]])
    D = np.column_stack([np.ones(len(lt)), lt, lt ** 2])
    co = np.linalg.lstsq(D, np.log(v ** 2 + 1e-12), rcond=None)[0]
    f = np.sqrt((v ** 2).mean(0) / np.exp(mm(D, co)).mean(0))
    return co, f, med


def outliers3(st, d, r, cut=5.):
    """clusters with any ring more than 5 robust standard deviations from the stack: residual over the noise of that ring, over the sample's own robust scatter (at least 1)"""
    co, f, med = ringnoise(st)
    lt = np.log(d["th"])
    s = np.exp(0.5 * mm(np.column_stack([np.ones(len(lt)), lt, lt ** 2]), co)) * f * (d["rms"] / med)[:, None]
    t = (d["y"] - np.einsum("ikr,k->ir", r["_"]["T"], r["_"]["p"]) * b2.yunit(d["M"], d["z"])[:, None]) / s
    return (np.abs(t) / np.maximum(1.4826 * np.median(np.abs(t - np.median(t, 0)), 0), 1.) > cut).any(1)


def raisers3(d, r, n=5):
    """the n clusters whose removal lowers S most"""
    g = r["_"]
    w, T, Y = g["w"], g["T"], d["y"] / b2.yunit(d["M"], d["z"])[:, None]
    ws, Ts, Ys, Xs = w.sum(), np.tensordot(w, T, (0, 0)), mm(w, Y), (w * d["X"]).sum()
    s = np.zeros(len(w))
    for i in range(len(w)):
        q = ws - w[i]
        p = b2.gls(((Ts - w[i] * T[i]) / q).T, (Ys - w[i] * Y[i]) / q, g["Ci"])[0]
        s[i] = b2.share_between(p, r["c500"], SHELLS, 1, 2) - (Xs - w[i] * d["X"][i]) / q
    return np.argsort(s)[:n], s


def _vary_job(a):
    """one set, one sample, one variation"""
    tag, st, nm, v = a
    kw, what, extra, prep = {}, "base", None, None
    if v == "no gas share below zero":
        kw["nonneg"] = True
    elif v.startswith("rings inside"):
        kw["use"] = XM > 0.5
    elif v.startswith("filter"):
        what = "high"
    elif v.startswith("concentration"):
        kw["cfac"] = float(v.split()[-1])
    elif v.startswith("true mass"):
        f = float(v.split()[-1])
        what = {0.75: "m075", 1.10: "m110"}[f]

        def prep(d):
            d["M"], d["th"], d["X"] = d["M"] * f, d["th"] * f ** (1 / 3.), d["X"] * f ** (GASP / 3 - 1)
    elif v.startswith("turbulence"):
        kw["bracket"] = True
    elif v.startswith("neighbours"):
        kw["xcut"] = 0.
    elif v.startswith("last shell"):
        kw["shells"] = np.array([0, .3, 1, 2, 6.])
    elif v == "equal weights":
        kw["equal"] = True
    elif v.startswith("CTS500"):
        extra = lambda c, k: c["cts"] > np.median(c["cts"][k])
    elif v.startswith("PCONT"):
        extra = lambda c, k: c["pcont"] < 0.02
    elif v.startswith("beam"):
        kw["beam"] = BEAMS[st] * (1.05 if "wider" in v else 0.95)
    elif v.startswith("without the 5") or v.startswith("5 sigma"):
        if v.startswith("without") and nm == "heavy":
            return strip2(one(tag, st, nm))
        d, A, E = table(tag, st, nm)
        r = analyse3(d, A, E, BEAMS[st], nboot=2, full=True)
        k = np.ones(len(d["M"]), bool)
        if v.startswith("without"):
            k[raisers3(d, r)[0]] = False
        else:
            k = ~outliers3(st, d, r)
        return strip2(analyse3(sub(d, k), A[k], pick_noise(E, k), BEAMS[st], seed=SEED[st] + 10 * (nm == "heavy")))
    return strip2(one(tag, st, nm, what, 0, extra, prep, **kw))


def strip2(r):
    return {k: v for k, v in r.items() if k != "_"}


def st_vary(tag):
    """the graded number and the word, as written and in every variation of the list"""
    print("== %s: THE WORD AND THE VARIATIONS ==" % tag.upper())
    use_flags("S")
    jobs = [(tag, st, nm, v) for v in VARS for st in SETS for nm in ("graded", "heavy")]
    for st in SETS:                                                      # tables in the parent, shared by the workers
        for w in ("base", "high", "m075", "m110"):
            table(tag, st, "graded", w)
    b2.cosmo()
    res = dict(zip(jobs, pool_map(_vary_job, jobs, chunk=1)))
    H = half()
    out, words = {}, []
    print("  %-34s %-26s %-46s %-24s %-20s %s" % ("", "GOC2's half: s_out, S", "S D N: s_out", "new alone: s_out, S", "graded number: s_out, S", "RR ; word"))
    for v in VARS:
        r = {nm: [H[v][nm]] + [res[(tag, st, nm, v)] for st in SETS] for nm in ("graded", "heavy")}
        g, h, new, newh = join(r["graded"]), join(r["heavy"]), join(r["graded"][1:]), join(r["heavy"][1:])
        w, q = word(g, h)
        words.append(w)
        out[v] = dict(word=w, graded=strip(g), heavy=strip(h), new=strip(new), new_heavy=strip(newh), RR=q, RR_new=ratio(new, newh), sets={nm: [strip(x) for x in r[nm]] for nm in r})
        print("  %-34s %.3f+-%.3f %+.1fs | %s | %.3f+-%.3f %+.3f=%+.1fs | %.3f+-%.3f %+.3f+-%.3f=%+.1fs | %.2f+-%.2f=%+.1fs | %s"
              % (v, r["graded"][0]["s_out"], r["graded"][0]["e_out"], r["graded"][0]["sig_S"], " ".join("%.3f+-%.3f" % (x["s_out"], x["e_out"]) for x in r["graded"][1:]), new["s_out"], new["e_out"], new["S"], new["sig_S"],
                 g["s_out"], g["e_out"], g["S"], g["e_S"], g["sig_S"], q["RR"], q["e_RR"], q["sig_RR"], w), flush=True)
    print("  word: %s%s ; over the list: %s" % (words[0], " [FRAGILE]" if len(set(words)) > 1 else "", ", ".join("%s %d" % (w, words.count(w)) for w in sorted(set(words)))))
    save(tag + "_vary", out)


STAR = dict(light=.57, medium=.32, graded=.43, heavy=.22)


def baryons2(r, nm, c5):
    """gas and stars inside 2 R500 over the full cosmic share: weighed gas in both shells, stars from GOC1 (star-to-gas ratio inside R500; 1.2 % of the mass outside)"""
    m2 = float(b2.mfun(2., c5))
    q = (r["b"]["si"] + STAR[nm] * r["b"]["X"] + (r["b"]["so"] + .012 / FB) * (m2 - 1)) / m2
    return float(q[0]), float(q[1:].std(ddof=1))


def st_base(tag):
    print("== %s: THE SETS, THE NEW CLUSTERS, THE GRADED NUMBER ==" % tag.upper())
    H = half()["as written"]
    R, out = {}, {}
    for nm in BINS:
        for st in SETS:
            R[st, nm] = one(tag, st, nm, full=True)
        R["GOC2", nm] = H[nm]
        R["new", nm] = join([R[st, nm] for st in SETS])
        R["all", nm] = join([H[nm]] + [R[st, nm] for st in SETS])
        for st in ("GOC2",) + SETS + ("new", "all"):
            r = R[st, nm]
            print("  " + show("%s %s" % (st, nm), r))
            out["%s %s" % (st, nm)] = strip(r)
            if st in SETS:
                g = r["_"]
                print("        shells %s ; neighbours %+.1e +- %.1e" % (" ".join("%.2f+-%.2f" % q for q in zip(r["shells"], r["e_shells"])), r["A"], r["e_A"]))
                if nm in ("graded", "heavy"):
                    print("        ring   " + " ".join("%7.2f" % x for x in XM))
                    print("        Y      " + " ".join("%7.4f" % x for x in g["Ym"]))
                    print("        error  " + " ".join("%7.4f" % x for x in g["err"]))
                    print("        model  " + " ".join("%7.4f" % x for x in g["model"]))
                    out["%s %s" % (st, nm)].update(Y=g["Ym"], err=g["err"], model=g["model"])
    print("  weights of the sets in the graded number (GOC2's half, S, D, N): " + " ".join("%.2f" % q for q in R["all", "graded"]["weights"]) + " ; heavy " + " ".join("%.2f" % q for q in R["all", "heavy"]["weights"]))
    for a, t in (("all", "graded number"), ("new", "new clusters alone")):
        w, q = word(R[a, "graded"], R[a, "heavy"])
        g = R[a, "graded"]
        l = -0.5 * ((g["s_out"] - .76) ** 2 - (g["s_out"] - g["X"]) ** 2) / g["e_out"] ** 2
        print("  %s: s_out %.3f +- %.3f, %.1f sigma below 0.76 ; S %+.3f +- %.3f = %+.1f sigma ; RR %.2f +- %.2f (%+.1f sigma, %.1f %% below 1) ; WORD: %s ; odds 0.76 against as inside %.2g ; s_out - s_in %+.3f +- %.3f (information)"
              % (t, g["s_out"], g["e_out"], (.76 - g["s_out"]) / g["e_out"], g["S"], g["e_S"], g["sig_S"], q["RR"], q["e_RR"], q["sig_RR"], 100 * q["below1"], w, np.exp(l), g["s_out"] - g["s_in"], (g["b"]["so"] - g["b"]["si"])[1:].std(ddof=1)))
        out[t] = dict(word=w, RR=q, odds=float(np.exp(l)), own_reference=[g["s_out"] - g["s_in"], float((g["b"]["so"] - g["b"]["si"])[1:].std(ddof=1))])
        v = (g["b"]["so"] / g["b"]["si"]) / (R[a, "heavy"]["b"]["so"] / R[a, "heavy"]["b"]["si"])
        out[t]["own_RR"] = [float(v[0]), float(v[1:].std(ddof=1))]
    for a in ("new", "all"):
        t = []
        for nm in BINS:
            c5 = np.average([R[st, nm]["c500"] for st in SETS], weights=R["new", nm]["weights"])
            t.append("%s %.2f +- %.2f" % ((nm,) + baryons2(R[a, nm], nm, c5)))
        print("  baryons inside 2 R500 over a full share, %s: %s (24 %% more from the mass scale)" % (a, " ; ".join(t)))
        out["baryons2 " + a] = t
    # medium clusters, distant against near
    far = lambda c, k: ~near_large(c)
    near = lambda c, k: near_large(c)
    G_ = dict(near=[H["medium"], one(tag, "N", "medium", extra=near)], distant=[one(tag, st, "medium", extra=far) for st in SETS])
    J = {a: join(q) for a, q in G_.items()}
    for a in J:
        print("  medium clusters, %-8s n %d (z %s): X-ray gas %.3f +- %.3f, weighed inside %.3f +- %.3f, outside %.3f +- %.3f" % (a, J[a]["n"], " ".join("%.2f" % q["z"] for q in G_[a]), J[a]["X"], J[a]["e_X"], J[a]["s_in"], J[a]["e_in"], J[a]["s_out"], J[a]["e_out"]))
        out["medium " + a] = strip(J[a])
    print("     distant less near: X-ray gas %+.3f +- %.3f, inside %+.3f +- %.3f, outside %+.3f +- %.3f" % tuple(f(J["distant"][x], J["near"][x]) for x, e in (("X", "e_X"), ("s_in", "e_in"), ("s_out", "e_out")) for f in (lambda p, q: p - q, lambda p, q, e=e: np.hypot(J["distant"][e], J["near"][e]))))
    save(tag + "_base", out)


def st_checks(tag):
    print("== %s: HALVES OF THE RINGS, SABOTAGE ==" % tag.upper())
    out = {}
    for nm in ("graded", "light", "medium", "heavy"):
        h = []
        v = join([one(tag, st, nm) for st in SETS])["weights"]            # both halves with the weights of the whole rings
        for col in (1, 2):
            h.append(join([one(tag, st, nm, col=col) for st in SETS], v))
        d = h[0]["b"]["so"] - h[1]["b"]["so"]
        di = h[0]["b"]["si"] - h[1]["b"]["si"]
        print("  new %-7s north-south: s_in %.3f s_out %.3f +- %.3f | east-west: s_in %.3f s_out %.3f +- %.3f | difference s_out %+.3f +- %.3f = %+.1f sigma, s_in %+.1f sigma" % (nm, h[0]["s_in"], h[0]["s_out"], h[0]["e_out"], h[1]["s_in"], h[1]["s_out"], h[1]["e_out"],
              d[0], d[1:].std(ddof=1), d[0] / d[1:].std(ddof=1), di[0] / di[1:].std(ddof=1)))
        out["halves " + nm] = dict(NS=strip(h[0]), EW=strip(h[1]), diff=float(d[0]), err=float(d[1:].std(ddof=1)))
        for st in SETS:
            v = [one(tag, st, nm, col=col) for col in (1, 2)]
            d = v[0]["b"]["so"] - v[1]["b"]["so"]
            out["halves %s %s" % (st, nm)] = [v[0]["s_out"], v[1]["s_out"], float(d[0] / d[1:].std(ddof=1))]
            print("        %s: %.3f against %.3f, %+.1f sigma" % (st, v[0]["s_out"], v[1]["s_out"], d[0] / d[1:].std(ddof=1)))
    r = {}
    for nm in ("graded", "heavy"):
        q = [half()["sabotage"][nm]]
        for st in SETS:
            d, A, E = table(tag, st, nm)
            g = analyse3(d, A, E, BEAMS[st], nboot=2, full=True)["_"]
            d["y"] = d["y"] - 0.5 * np.einsum("ikr,k->ir", g["T"][:, 2:4], g["p"][2:4]) * b2.yunit(d["M"], d["z"])[:, None]
            q.append(analyse3(d, A, E, BEAMS[st], seed=SEED[st] + 10 * (nm == "heavy")))
        r[nm] = join(q)
    w, q = word(r["graded"], r["heavy"])
    print("  half of the fitted gas outside R500 taken out: s_out %.3f +- %.3f, S %+.1f sigma, RR %.2f -> %s" % (r["graded"]["s_out"], r["graded"]["e_out"], r["graded"]["sig_S"], q["RR"], w))
    out["sabotage"] = dict(word=w, S=r["graded"]["S"], sig_S=r["graded"]["sig_S"], s_out=r["graded"]["s_out"])
    save(tag + "_checks", out)


def st_nulls(tag):
    """rings of the map alone at the places of a tag (empty places or moved clusters): shares of every set and joined"""
    print("== %s: NOTHING PLANTED ==" % tag.upper())
    out = {}
    for nm in BINS:
        q = [one(tag, st, nm) for st in SETS]
        for st, r in list(zip(SETS, q)) + [("joined", join(q))]:
            print("  %-7s %-7s n %4d s_in %+.3f +- %.3f (%+.1f sigma) s_out %+.3f +- %.3f (%+.1f sigma)" % (nm, st, r["n"], r["s_in"], r["e_in"], r["s_in"] / r["e_in"], r["s_out"], r["e_out"], r["s_out"] / r["e_out"]))
            out["%s %s" % (nm, st)] = [r["s_in"], r["e_in"], r["s_out"], r["e_out"]]
    save(tag + "_nulls", out)


def _null_job(a):
    """one realisation of nothing: every cluster at one of its empty places of a tag; the responses are those of its own place"""
    tag, _ = a
    c = sample()
    q = np.load(tmp("empty_%s.npz" % tag))
    E = noise_of(c)
    if "Areal" not in _G:
        _G["Areal"] = np.load(tmp("A_real_base.npy"), mmap_mode="r")
    out = {}
    for s in SETS:
        for nm in ("graded", "heavy"):
            k = (c["set"] == s) & in_bin(c, nm) & np.isfinite(q["ra"])
            d = sub(c, k)
            d["rms"], d["y"] = q["rms"][0][k], q["y"][0][k][:, 0].astype(float)
            r = analyse3(d, np.array(_G["Areal"][k][:, :NA], float), pick_noise(E, k), BEAMS[s], nboot=200, seed=SEED[s] + 10 * (nm == "heavy"), full=True)
            out[s, nm] = [r["s_in"], r["e_in"], r["s_out"], r["e_out"]] + list(r["_"]["Ym"])
    return out


def st_emptymany(n0, n1):
    """check 4 with more realisations: one empty place per cluster in each"""
    for m in range(int(n0), int(n1)):
        if not os.path.exists(tmp("empty_n%d.npz" % m)):
            st_empty("n%d" % m)


def st_emptysum():
    import glob
    tags = sorted(os.path.basename(f)[6:-4] for f in glob.glob(tmp("empty_n*.npz")) + glob.glob(tmp("empty_m*.npz")))
    res = pool_map(_null_job, [(t, 0) for t in tags], chunk=1)
    n = len(res)
    print("== CHECK 4: %d realisations of empty places ==" % n)
    out = {}
    for nm in ("graded", "heavy"):
        for s in SETS:
            v = np.array([r[s, nm] for r in res])
            e = v[:, :4].std(0, ddof=1)
            print("  %-7s %s: s_in %+.4f +- %.4f (scatter %.3f, resampling error %.3f) ; s_out %+.4f +- %.4f (scatter %.3f, resampling error %.3f) ; in units of one sample's error %+.2f" % (nm, s, v[:, 0].mean(), e[0] / n ** .5, e[0], np.median(v[:, 1]), v[:, 2].mean(), e[2] / n ** .5, e[2], np.median(v[:, 3]), v[:, 2].mean() / np.median(v[:, 3])))
            print("        mean ring values " + " ".join("%+.4f" % x for x in v[:, 4:].mean(0)))
            print("        their errors     " + " ".join("%7.4f" % x for x in v[:, 4:].std(0, ddof=1) / n ** .5))
            out["%s %s" % (nm, s)] = [v[:, 0].mean(), e[0] / n ** .5, e[0], v[:, 2].mean(), e[2] / n ** .5, e[2], np.median(v[:, 3])]
    save("empty_many", dict(n=n, **out))


# ================================================================ odds of each word, settled before any cluster is read
def _power_job(a):
    """one literal mock with a 40 % scatter of the gas from cluster to cluster (inside and outside apart): results of every set for every truth, with 1,000 resamplings"""
    tag, n = a
    c = sample()
    q, m = np.load(tmp("empty_%s.npz" % tag)), np.load(tmp("mock_%s.npz" % tag))
    E = noise_of(c)
    fin = np.isfinite(q["ra"])
    rng = np.random.default_rng((77, n))
    gi, go = 1 + SCAT * rng.standard_normal(len(fin)), 1 + SCAT * rng.standard_normal(len(fin))
    noise, rms, A = q["y"][0][:, 0].astype(float), q["rms"][0], m["A"]
    yi, yo = m["inside"] * gi[:, None], m["outside"] * go[:, None]
    out = {}
    for s in SETS:
        for nm in ("graded", "heavy"):
            k = (c["set"] == s) & in_bin(c, nm) & fin
            d = sub(c, k)
            d["rms"] = rms[k]
            En, Ak = pick_noise(E, k), A[k].astype(float)
            prof = Ci = None
            for t, si, so in TRUTHS[1:] + (("0.68", .43, .68),) if nm == "graded" else (("heavy", .57, .57),):
                d["y"] = noise[k] + si * yi[k] + so * yo[k]
                r = analyse3(d, Ak, En, BEAMS[s], seed=SEED[s] + 10 * (nm == "heavy"), full=True, prof=prof, Ci=Ci)
                prof, Ci = r["_"]["prof"], r["_"]["Ci"]
                out[s, t] = strip2(r)
    return out


def st_power():
    tags = mock_tags()
    res = pool_map(_power_job, [(t, n) for n, t in enumerate(tags)], chunk=1)
    n = len(res)
    H = half()["as written"]
    print("== POWER AND ODDS: GOC2's half as read, the new sets from %d mocks each (gas planted into the pixels at empty places, 40 %% scatter between clusters), every combination of mocks ==" % n)
    print("   heavy clusters of the new sets at 0.57 inside and outside ; X-ray shares as catalogued")
    out = {}
    rng = np.random.default_rng(1)
    combos = [(i, j, k) for i in range(n) for j in range(n) for k in range(n)]
    if len(combos) > 3000:
        combos = [combos[i] for i in rng.choice(len(combos), 3000, replace=False)]
    for st in SETS:
        v = np.array([[r[st, "0.76"][q] for q in ("s_out", "e_out", "S", "e_S")] for r in res])
        print("  set %s alone, truth 0.76: s_out %.3f, scatter %.3f, resampling error %.3f ; S %+.3f, error %.3f" % (st, v[:, 0].mean(), v[:, 0].std(ddof=1), np.median(v[:, 1]), v[:, 2].mean(), np.median(v[:, 3])))
        out["alone " + st] = v.mean(0)
    for t in ("0.76", "0.68", "as inside", "0.30"):
        w, sg, vals, new = [], [], [], []
        for i, j, k in combos:
            p = [res[i]["S", t], res[j]["D", t], res[k]["N", t]]
            q = [res[i]["S", "heavy"], res[j]["D", "heavy"], res[k]["N", "heavy"]]
            g, h = join([H["graded"]] + p), join([H["heavy"]] + q)
            a, b = word(g, h)
            w.append(a)
            sg.append(g["sig_S"])
            vals.append((g["s_out"], g["e_out"], g["S"], g["e_S"], b["RR"], b["sig_RR"]))
            e = join(p)
            new.append((e["s_out"], e["e_out"], e["S"], e["e_S"], e["sig_S"]))
        vals, new = np.array(vals), np.array(new)
        f = {u: w.count(u) / len(w) for u in ("SHORT ONLY INSIDE", "UNDECIDED", "SHORT OUTSIDE TOO")}
        print("  truth %-9s: graded number s_out %.3f +- %.3f, S %+.3f +- %.3f, %.1f sigma expected (median %.1f, scatter %.1f) ; RR %.2f (%+.1f sigma) ; words: %s" % (t, vals[:, 0].mean(), np.median(vals[:, 1]), vals[:, 2].mean(), np.median(vals[:, 3]), np.mean(sg), np.median(sg), np.std(sg), vals[:, 4].mean(),
              np.median(vals[:, 5]), ", ".join("%s %.0f %%" % (u, 100 * x) for u, x in f.items())))
        print("                    new clusters alone: s_out %.3f +- %.3f, S %+.3f +- %.3f, %.1f sigma" % (new[:, 0].mean(), np.median(new[:, 1]), new[:, 2].mean(), np.median(new[:, 3]), new[:, 4].mean()))
        out[t] = dict(words=f, S=vals[:, 2].mean(), e_S=np.median(vals[:, 3]), sig_S=[np.mean(sg), np.median(sg), np.std(sg)], s_out=vals[:, 0].mean(), e_out=np.median(vals[:, 1]), new_alone=new.mean(0))
    p = out["0.76"]["sig_S"][0]
    print("  expected for S when the truth is 0.76: %.1f sigma -> %s" % (p, "NO POWER" if p < 2.5 else "the word can be given"))
    out["no_power"] = bool(p < 2.5)
    save("power", out)


# ================================================================ check 1: the strip
def st_strip():
    print("== CHECK 1: THE NORTHERN STRIP ==")
    out = {}
    good = actgood()[0]
    for r in (3239, 8041):
        v = act_rows(r - 12, r + 12).astype(float)
        g = np.repeat(good[min(r // CELL, len(good) - 1)], CELL)
        d = np.diff(v[:, g] if g.sum() > 1000 else v, axis=0)
        s, m = d.std(1), v[:, g].mean(1) if g.sum() > 1000 else v.mean(1)
        c = [np.corrcoef(v[i][g], v[i + 1][g])[0, 1] for i in range(len(v) - 1)] if g.sum() > 1000 else [np.nan]
        print("  rows %d and %d (Dec %+.2f), %d columns: scatter of the difference %.3f, of the neighbouring pairs %.3f to %.3f ; mean of the difference %+.4f, of the others %+.4f +- %.4f ; correlation %.3f, others %.3f to %.3f"
              % (r - 1, r, act_dec(r), g.sum(), s[11], np.delete(s, 11).min(), np.delete(s, 11).max(), d.mean(1)[11], np.delete(d.mean(1), 11).mean(), np.delete(d.mean(1), 11).std(ddof=1), c[11], np.min(np.delete(c, 11)), np.max(np.delete(c, 11))))
        out["join %d" % r] = dict(diff=s[11], others=np.delete(s, 11), corr=c[11])
    from scipy.ndimage import gaussian_filter
    print("  known clusters that are not in the catalogue: the three of the frozen file, then six more")
    for nm, ra, dec in (("A401", 44.737, 13.582), ("A2029", 227.734, 5.745), ("A2063", 230.772, 8.609), ("A2052", 229.185, 7.022), ("A2147", 240.571, 15.974), ("A2593", 351.084, 14.647), ("A2657", 356.238, 9.193),
                        ("MKW3s", 230.466, 7.709), ("A2589", 350.989, 16.777)):
        r0, c0 = int(round(dec * 120 + 7559.5)), int(round(21600 - (ra if ra < 180 else ra - 360) * 120))
        v = act_rows(r0 - 80, r0 + 81)[:, c0 - 80:c0 + 81].astype(float)
        v = gaussian_filter(v - np.median(v), 2.)
        y, x = np.mgrid[-80:81, -80:81]
        cd = np.cos(np.radians(dec))
        d = np.hypot((y + r0 - 7559.5) / 120 - dec, ((21600 - (x + c0)) / 120. - (ra if ra < 180 else ra - 360)) * cd) * 60
        k = np.argmax(np.where(d < 15, v, -9))
        out[nm] = dict(distance=float(d.flat[k]), peak=float(v.flat[k]), noise=float(v[d > 25].std()))
        print("  %-6s " % nm + ("the map is blank there (scatter %.2fe-6): cannot be checked" % v[d > 25].std() if v[d > 25].std() < .5 else "peak y %.1fe-6 at %.2f arcmin from its place (scatter of the smoothed map beyond 25 arcmin %.1fe-6)%s"
                             % (v.flat[k], d.flat[k], v[d > 25].std(), "" if d.flat[k] < 1 else "   MORE THAN 1 ARCMIN")))
    save("strip", out)


# ================================================================ added after the clusters had been read: information, moves no word. The stages above are those of the frozen copy.
def st_extrasplit():
    """near and large clusters (z < 0.35, theta500 > 2.5 arcmin) against small or distant ones, light and heavy alike"""
    print("== ADDED AFTER THE READING (information, no word): BY SIZE ON THE SKY ==")
    H = half()["as written"]
    far, near = (lambda c, k: ~near_large(c)), (lambda c, k: near_large(c))
    out, R = {}, {}
    for nm in ("graded", "heavy"):
        a = dict(GOC2=H[nm], N_near=one("real", "N", nm, extra=near), S=one("real", "S", nm, extra=far), D=one("real", "D", nm, extra=far), N_small=one("real", "N", nm, extra=far))
        for q, r in a.items():
            print("  " + show("%s %s" % (q, nm), r))
            out["%s %s" % (q, nm)] = strip(r)
        for q, l in (("near and large", ("GOC2", "N_near")), ("small or distant", ("S", "D", "N_small"))):
            R[q, nm] = join([a[x] for x in l])
            print("  " + show("%s, %s" % (nm, q), R[q, nm]))
            out["%s, %s" % (nm, q)] = strip(R[q, nm])
    for q in ("near and large", "small or distant"):
        v = ratio(R[q, "graded"], R[q, "heavy"])
        print("  %-17s RR %.2f +- %.2f (%+.1f sigma)" % (q, v["RR"], v["e_RR"], v["sig_RR"]))
        out["RR " + q] = v
    a, b = R["small or distant", "graded"], R["near and large", "graded"]
    d = a["s_out"] - b["s_out"], np.hypot(a["e_out"], b["e_out"]), a["s_in"] - b["s_in"], np.hypot(a["e_in"], b["e_in"])
    print("  graded, small or distant less near and large: s_out %+.3f +- %.3f = %+.1f sigma ; s_in %+.3f +- %.3f = %+.1f sigma" % (d[0], d[1], d[0] / d[1], d[2], d[3], d[2] / d[3]))
    save("extra_split", out)


def _massy(seed):
    """true masses scattered about the catalogue's by the catalogue's own errors (lognormal, median kept), and unit shifts of the centre"""
    from astropy.io import fits
    c = sample()
    t = fits.getdata(b2.CAT, 1)
    n = c["num"].astype(int)
    lo, hi = np.array(t["M500_L"], float)[n], np.array(t["M500_H"], float)[n]
    e = np.log(hi / lo) / 2 if np.nanmedian(hi) > np.nanmedian(c["M"]) / 1e13 > np.nanmedian(lo) else (np.abs(lo) + np.abs(hi)) / 2 / (c["M"] / 1e13)
    e = np.where(np.isfinite(e), np.clip(e, 0, 1), np.nanmedian(e))
    rng = np.random.default_rng((55, seed))
    f = np.exp(np.clip(rng.standard_normal(len(n)), -2.5, 2.5) * e)
    return f, e, rng.standard_normal((len(n), 2))


SMEARS = (("true masses scattered", True, 0.), ("centres off by 0.2 arcmin", False, .2), ("centres off by 0.4 arcmin", False, .4), ("both, 0.3 arcmin", True, .3))


def st_extrasmear(case, seed="1"):
    """gas planted with other masses and centres than the catalogue's, read as if the catalogue were right; planted pictures alone"""
    nm, scat, sig = SMEARS[int(case)]
    c = sample()
    f, e, g = _massy(int(seed))
    q = np.load(tmp("empty_m1.npz"))
    ra, dec = q["ra"], q["dec"]
    k = np.where(np.isfinite(ra))[0]
    if scat:
        fn = tmp("pictures_true%s.pkl" % seed)
        if not os.path.exists(fn):
            b2.cosmo()
            pickle.dump(pool_map(_brute_job, [(M * x, z, t * x ** (1 / 3.), BEAMS[s]) for M, x, z, t, s in zip(c["M"], f, c["z"], c["th"], c["set"])], chunk=8), open(fn, "wb"))
        pic = pickle.load(open(fn, "rb"))
    else:
        pic = pictures()
    de = dec + sig * g[:, 1] / 60
    al = ra + sig * g[:, 0] / 60 / np.cos(np.radians(dec))
    out = {}
    for j, w in ((1, "inside"), (2, "outside")):
        y = np.zeros((len(ra), NA))
        y[k] = read_places(c["set"][k], ra[k], dec[k], c["th"][k], use_map=False, plants=(al[k], de[k], [pic[i][0] for i in k], [pic[i][j] for i in k], c["set"][k]))[0][0][:, 0]
        out[w] = y
    np.savez(tmp("smear_%s_%s.npz" % (case, seed)), **out)
    print("planted: %s (median mass error %.0f %%), seed %s" % (nm, 100 * np.median(e), seed))


def _smearsum_job(a):
    s, b, si, so, fn = a
    c = sample()
    q = np.load(tmp("empty_m1.npz"))
    k = (c["set"] == s) & in_bin(c, b)
    d = sub(c, k)
    d["rms"] = q["rms"][0][k]
    m = np.load(tmp(fn))
    d["y"] = si * m["inside"][k] + so * m["outside"][k]
    r = analyse3(d, np.load(tmp("mock_m1.npz"))["A"][k].astype(float), pick_noise(noise_of(c), k), BEAMS[s], nboot=2)
    return r["s_in"], r["s_out"]


def st_extrasmearsum():
    import glob
    print("== ADDED AFTER THE READING (information, no word): WHAT WRONG MASSES AND CENTRES DO (planted pictures alone) ==")
    c, (_, e, _) = sample(), _massy(1)
    print("  scatter of the true mass about the catalogue's: lognormal, each cluster's own catalogue error, cut at 2.5 sigma ; median error " + ", ".join("%s %s %.0f %%" % (s, b, 100 * np.median(e[(c["set"] == s) & in_bin(c, b)])) for s in SETS for b in ("graded", "heavy")))
    out = {}
    rows = [(s, b, si, so) for s in SETS for b, si, so in (("graded", .43, .43), ("graded", .43, .76), ("heavy", .57, .57))]
    for case, (nm, _, _) in enumerate(SMEARS):
        fs = [os.path.basename(f) for f in sorted(glob.glob(tmp("smear_%d_*.npz" % case)))]
        jobs = [r + (f,) for r in rows for f in ["mock_m1.npz"] + fs]
        v = np.array(pool_map(_smearsum_job, jobs, chunk=1)).reshape(len(rows), len(fs) + 1, 2)
        print("  %s, %d drawing(s): s_in / s_out" % (nm, len(fs)))
        out[nm] = {}
        for r, w in zip(rows, v):
            print("     %s %-6s planted %.2f/%.2f | catalogue right %.3f / %.3f | with the errors %s" % (r + tuple(w[0]) + (" ; ".join("%.3f / %.3f" % tuple(x) for x in w[1:]),)))
            out[nm]["%s %s %.2f/%.2f" % r] = w.tolist()
    save("extra_smear", out)


CIBMAP = (("south_ComptonY_deproj_cib_1.0_10.7.f32be", 0, 3239), ("strip_ComptonY_deproj_cib_1.0_10.7.f32be", 3239, 8041))


def st_extracib():
    """set D on the ACT map from which dust emission of a fixed colour has been projected out (on disk south of Dec +4 only): the same clusters, rings, empty places and weights by its own scatter"""
    global PIECES
    print("== ADDED AFTER THE READING (information, no word): SET D ON THE ACT MAP WITH THE DUST BACKGROUND PROJECTED OUT ==")
    c = sample()
    k = (c["set"] == "D") & (c["dec"] + RMAX * c["th"] / 60 < 3.9)
    keep, PIECES = PIECES, CIBMAP
    q = np.load(tmp("empty_w.npz"))
    m = k[q["i"]] & np.isfinite(q["ra"]) & (q["dec"] + RMAX * c["th"][q["i"]] / 60 < 3.9)
    ye, re = act_read(q["ra"][m], q["dec"][m], c["th"][q["i"][m]])
    y, rms = act_read(c["rx"][k], c["dec"][k], c["th"][k])
    PIECES = keep
    std = np.load(tmp("rings_real.npz"))
    A = np.load(tmp("A_real_base.npy"), mmap_mode="r")
    out = {}
    for nm in BINS:
        b = in_bin(c, nm)[k]
        d = sub(sub(c, k), b)
        Ak = np.array(A[np.where(k)[0][b]][:, :NA], float)
        new = np.cumsum(k) - 1
        for t, yy, rr, ee, er in (("dust projected out", y[0][:, 0], rms[0], ye[0][:, 0], re[0]), ("the map of the test", std["y_base"][k][:, 0], std["rms_base"][k], q["y"][0][m][:, 0].astype(float), q["rms"][0][m])):
            d["y"], d["rms"] = yy[b], rr[b]
            En = pick_noise(dict(i=new[q["i"][m]], v=ee, rms=er), b)
            r = analyse3(d, Ak, En, 1.6, seed=22 + 10 * (nm == "heavy"), full=True)
            print("  %-20s %s" % (t, show(nm, r)))
            print("        Y      " + " ".join("%7.4f" % x for x in r["_"]["Ym"]))
            print("        error  " + " ".join("%7.4f" % x for x in r["_"]["err"]))
            out["%s, %s" % (nm, t)] = strip2({a: v for a, v in r.items() if a != "b"})
            if t.startswith("dust"):
                keepb = r["b"]
            else:
                e = keepb["so"] - r["b"]["so"]
                f = keepb["si"] - r["b"]["si"]
                print("        difference (same resamplings): s_in %+.3f +- %.3f ; s_out %+.3f +- %.3f" % (f[0], f[1:].std(ddof=1), e[0], e[1:].std(ddof=1)))
                out[nm + " difference"] = [float(f[0]), float(f[1:].std(ddof=1)), float(e[0]), float(e[1:].std(ddof=1))]
    save("extra_cib", out)


class _Tee:
    """what a stage prints also goes into the scratch folder; blind3.out is put together from these pieces"""

    def __init__(self, fn):
        self.f, self.o = open(fn, "w"), sys.stdout

    def write(self, t):
        self.f.write(t)
        self.o.write(t)

    def flush(self):
        self.f.flush()
        self.o.flush()


if __name__ == "__main__":
    t0 = time.time()
    sys.stdout = _Tee(tmp("out_%s.txt" % "_".join(sys.argv[1:])))
    globals()["st_" + sys.argv[1]](*sys.argv[2:])
    print("[%s: %.0f s]" % (" ".join(sys.argv[1:]), time.time() - t0), flush=True)
