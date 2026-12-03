#!/usr/bin/env python3
"""DR4CS1 field-calibration machinery: the field sample, the field cells (with merging) and the per-cell threshold tables of
the four cleanliness cuts Q1-Q4 (FROZEN_CRITERIA.md section 0, draft sections 1.3 / 1.4, frozen by reference).

  Q1  RUWE <= the field quantile q_R of the star's cell
  Q2  M_G >= ridge - 0.35 mag; ridge = median M_G of FIELD stars in the same 0.1-mag BP-RP bin, the same 25 pc distance bin
      and the same HEALPix level-2 sky cell (DR4HC1's 0.35 mag)
  Q3  S <= the field median of S in the star's cell (DR4PMA1's DR3 -> DR4 proper-motion-change detector, with its frame term
      and k-calibration rebuilt on the field stars given)
  Q4  VET1 vetoes: V1 reading R1 (astro_scanangle_sig35 > 3.7 vetoes a star), V2 as frozen in VET1 (three-condition rule)

Field = every base-extract star that is not a component of any cut-6-surviving candidate pair and passes cuts 1, 2, 4, 7, 8
by itself. Cells = G (0.5 mag) x BP-RP (0.25 mag) x distance (25 pc); a cell with fewer than 200 field stars is merged with
the nearest cell in distance first, then colour (algorithm and readings in DEPARTURES.md).

Everything here is a pure function of FIELD stars (thresholds) plus per-star detector values of the query stars. No pair
velocity, relative proper motion, vtilde, r_b or gamma is formed anywhere in this file. The candidate-pair cuts used to
define the field are cuts 1-6, none of which uses a velocity.

  python3 -I -B cs1_field.py --calib250        (step 2 of the lane brief: q_R from the 250 pc sample; d < 250 pc only)

kappa = 1/2 FITTED; footings never pooled; nothing adopted. No sentence here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, hashlib, json, math, os, socket, time
import numpy as np


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4CS1)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
EXT4 = os.path.join(REPO, "real_research/data/widebinaries/dr4_extract")
EXT3 = os.path.join(REPO, "real_research/data/widebinaries/dr3_extract")
REL = os.path.join(REPO, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02")
CAT250 = os.path.join(REL, "wide_binaries_dr4.csv")
RUNG250 = os.path.join(REL, "nss_off_rung_dr4.csv")
VET1_DR4 = os.path.join(REPO, "..", "_external_data", "vet1", "dr4", "vet1_columns_dr4.csv")
SCR = os.path.join(REPO, "real_research/data/widebinaries/dr4_extract_bulk/cs1")

# ---------------------------------------------------------------- fixed by the criteria (draft 1.3)
GBIN, CBIN, DBIN, NMIN = 0.5, 0.25, 25.0, 200
G_LO, G_HI = 2.0, 17.0              # field and sample stars have G < 17 (cut 2)
C_LO, C_HI = -0.5, 5.0              # BP-RP range of the cell grid; values outside are clipped to the edge bins
RIDGE_CBIN, RIDGE_NSIDE, OVERLUM = 0.1, 4, 0.35
# ---------------------------------------------------------------- implementation choices (DEPARTURES.md, readings)
RIDGE_NMIN = 20                     # a ridge bin needs >= 20 field stars, else the next coarser sky level is used (HC1's 20)
FRAME_GBIN, FRAME_NSIDE, FRAME_NMIN = 0.2, 4, 30          # DR4PMA1 step 2, unchanged
K_CBINS, K_NMIN = [-9, 0.8, 1.2, 1.8, 2.5, 99], 200       # DR4PMA1 step 2, unchanged
DT_EPOCH = 1.5                      # yr, DR3 J2016.0 -> DR4 J2017.5 (DR4PMA1)
POS_TOL_MAS, G_TOL = 50.0, 0.3      # DR4PMA1 match verification
AKM = 4.74047
V1_THR = 3.7                        # VET1 R1 (owner decision 2026-12-02p)
BASE_COLS = ("source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error",
             "pmra_pmdec_corr", "phot_g_mean_mag", "bp_rp", "ruwe", "ipd_frac_multi_peak", "radial_velocity", "l", "b")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def rel(p):
    return os.path.relpath(p, REPO)


# ================================================================ inputs
def load_base(path=os.path.join(EXT4, "stage_A.npz"), cols=BASE_COLS):
    """A base extract as W1 / the builder's stage A writes it (one array per column, one row per star)."""
    z = np.load(path)
    return {k: np.asarray(z[k]) for k in cols if k in z.files}


def star_cuts(B, idx=None):
    """cuts 1, 2, 4, 7, 8 applied to single stars (builder thresholds); returns bool per star."""
    sl = slice(None) if idx is None else idx
    with np.errstate(invalid="ignore", divide="ignore"):
        ok = np.abs(B["b"][sl]) > 15
        ok &= B["phot_g_mean_mag"][sl] < 17
        ok &= B["parallax"][sl] / B["parallax_error"][sl] >= 40
        ok &= B["ruwe"][sl] < 1.4
        ok &= B["ipd_frac_multi_peak"][sl] <= 2
    return ok


def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    s = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(s))) * 3600.0


def candidate_cut_flow(B, a, b, dist_range=None):
    """Cuts 1-6 of the builder's frozen_cuts on candidate pairs (indices a, b into B), cumulatively, WITHOUT any velocity term
    (cut 3 optional: dist_range = (dmin, dmax) or None for any distance). Returns the survivor mask and the flow counts."""
    p1, p2 = B["parallax"][a], B["parallax"][b]
    e1, e2 = B["parallax_error"][a], B["parallax_error"][b]
    d1, d2 = 1000 / p1, 1000 / p2
    dist = 0.5 * (d1 + d2)
    sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2)
    th = ang_sep_arcsec(B["ra"][a], B["dec"][a], B["ra"][b], B["dec"][b])
    sep_au = 1000 / p1 * th
    g1, g2 = B["phot_g_mean_mag"][a], B["phot_g_mean_mag"][b]
    cuts = [("1 |b|>15", np.abs(B["b"][a]) > 15), ("2 G<17 both", (g1 < 17) & (g2 < 17))]
    if dist_range is not None:
        cuts.append((f"3 {dist_range[0]:g}<=d<{dist_range[1]:g}", (dist >= dist_range[0]) & (dist < dist_range[1])))
    cuts += [("4 plx S/N>=40 both", (p1 / e1 >= 40) & (p2 / e2 >= 40)),
             ("5 plx consistency", np.abs(d1 - d2) < np.minimum(4 * sd, 8)),
             ("6 2<s<30 kAU", (sep_au > 2000) & (sep_au < 30000))]
    keep = np.ones(len(a), bool)
    flow = []
    for nm, m in cuts:
        keep &= m
        flow.append((nm, int(keep.sum())))
    return keep, flow


def read_pair_ids(path, cols=("source_id1", "source_id2", "d_pc")):
    """only the named (non-velocity) columns of a pair CSV."""
    out = {c: [] for c in cols}
    with open(path) as f:
        for r in csv.DictReader(f):
            for c in cols:
                out[c].append(r[c])
    return {c: (np.array(v, dtype=np.int64) if c.startswith("source_id") else np.array(v, float)) for c, v in out.items()}


# ================================================================ cells
def raw_bins(G, col, d, drange):
    """raw (iG, iC, iD) indices; NaN colour -> the extra column NC; values outside the grid clipped to the edge bins."""
    NG = int(round((G_HI - G_LO) / GBIN)); NC = int(round((C_HI - C_LO) / CBIN))
    ND = int(round((drange[1] - drange[0]) / DBIN))
    iG = np.clip(np.floor((G - G_LO) / GBIN).astype(int), 0, NG - 1)
    cf = np.isfinite(col)
    iC = np.where(cf, np.clip(np.floor((np.where(cf, col, 0) - C_LO) / CBIN).astype(int), 0, NC - 1), NC)
    iD = np.clip(np.floor((d - drange[0]) / DBIN).astype(int), 0, ND - 1)
    return iG, iC, iD, (NG, NC + 1, ND)


def _distance_groups(v, nmin):
    """contiguous distance groups along one column: walk outward from the inner edge, close a group at >= nmin; a short
    trailing remainder joins the previous group (its nearest neighbour in distance). Returns group index per distance bin."""
    gi = np.zeros(len(v), int); g = 0; acc = 0
    for k in range(len(v)):
        gi[k] = g; acc += v[k]
        if acc >= nmin and k < len(v) - 1:
            g += 1; acc = 0
    if acc < nmin and g > 0 and gi[-1] == g:          # short trailing group -> previous group
        gi[gi == g] = g - 1
    return gi


def build_cells(n, nmin=NMIN):
    """n[g, c, d] field counts (last colour index = NaN colour). Returns cmap[g, c, d] -> merged cell id, the per-cell count,
    and a log of merges. Order: distance first (within a colour column); a column whose total is below nmin is merged with
    its nearest colour column (the more populated neighbour; tie -> bluer), then distance grouping is redone on the merged
    column; a NaN-colour column below nmin joins the most populated column of its G row; a whole G row below nmin (only at
    the bright end) joins the more populated adjacent G row (last resort, not in the criteria; logged)."""
    NG, NCp, ND = n.shape
    NC = NCp - 1
    rows = []                                        # per g: list of column groups (lists of colour indices)
    log = {"colour_merges": 0, "nan_merges": 0, "g_row_merges": 0}
    for g in range(NG):
        cols = [[c] for c in range(NC)]
        while len(cols) > 1:
            sums = [int(n[g, cl, :].sum()) for cl in cols]
            short = [i for i, s in enumerate(sums) if s < nmin]
            if not short:
                break
            i = min(short, key=lambda k: (sums[k], k))
            nb = [j for j in (i - 1, i + 1) if 0 <= j < len(cols)]
            j = max(nb, key=lambda k: (sums[k], -k))
            lo, hi = min(i, j), max(i, j)
            cols[lo] = sorted(cols[lo] + cols[hi]); del cols[hi]
            log["colour_merges"] += 1
        if n[g, NC, :].sum() >= nmin or n[g, NC, :].sum() == 0:
            cols.append([NC])
        else:
            k = int(np.argmax([n[g, cl, :].sum() for cl in cols])); cols[k] = cols[k] + [NC]; log["nan_merges"] += 1
        rows.append(cols)
    # G rows: last resort merge for rows whose total is below nmin
    grow = [[g] for g in range(NG)]
    while len(grow) > 1:
        sums = [int(n[gl, :, :].sum()) for gl in grow]
        short = [i for i, s in enumerate(sums) if 0 < s < nmin]
        if not short:
            break
        i = min(short, key=lambda k: (sums[k], k))
        nb = [j for j in (i - 1, i + 1) if 0 <= j < len(grow)]
        j = max(nb, key=lambda k: (sums[k], -k))
        lo, hi = min(i, j), max(i, j)
        grow[lo] = sorted(grow[lo] + grow[hi]); del grow[hi]
        log["g_row_merges"] += 1
    cmap = -np.ones((NG, NCp, ND), int)
    cid = 0
    for gl in grow:
        if len(gl) == 1:
            colgroups = rows[gl[0]]
            members = [[(gl[0], c) for c in cl] for cl in colgroups]
        else:                                         # a merged G row is one column (all colours pooled)
            members = [[(g, c) for g in gl for c in range(NCp)]]
        for mem in members:
            v = np.zeros(ND, int)
            for g, c in mem:
                v += n[g, c, :]
            gi = _distance_groups(v, nmin)
            for g, c in mem:
                cmap[g, c, :] = cid + gi
            cid += int(gi.max()) + 1
    cnt = np.bincount(cmap.ravel(), weights=n.ravel(), minlength=cid).astype(int)
    log.update(n_cells=int(cid), n_raw=int(NG * NCp * ND), cells_below_nmin=int(np.sum((cnt > 0) & (cnt < nmin))),
               empty_cells=int(np.sum(cnt == 0)))
    return cmap, cnt, log


def cell_of(cmap, iG, iC, iD):
    return cmap[iG, iC, iD]


def grouped_quantiles(key, x, qs):
    """per distinct key: count and the quantiles qs of x (numpy's default linear interpolation)."""
    o = np.lexsort((x, key)); ks, xs = key[o], x[o]
    u, st, cnt = np.unique(ks, return_index=True, return_counts=True)
    out = np.empty((len(u), len(qs)))
    for j, q in enumerate(qs):
        pos = st + q * (cnt - 1)
        lo = np.floor(pos).astype(np.int64); hi = np.minimum(lo + 1, st + cnt - 1); fr = pos - lo
        out[:, j] = xs[lo] * (1 - fr) + xs[hi] * fr
    return u, cnt, out


def per_cell_quantiles(cell, x, ncell, qs):
    """dense (ncell, len(qs)) table; cells without data are NaN."""
    ok = np.isfinite(x) & (cell >= 0)
    u, cnt, qv = grouped_quantiles(cell[ok].astype(np.int64), x[ok].astype(float), qs)
    T = np.full((ncell, len(qs)), np.nan); C = np.zeros(ncell, int)
    T[u] = qv; C[u] = cnt
    return T, C


# ================================================================ Q2: over-luminosity ridge
def ridge_tables(MG, col, dbin, ra, dec, ND):
    """median M_G of field stars per (25 pc distance bin, HEALPix level-2 cell [nested, ICRS], 0.1-mag colour bin), with the
    coarser sky levels (HEALPix level 1, level 0, all sky) and all distances kept for the fallback."""
    import healpy as hp
    NCR = int(round((C_HI - C_LO) / RIDGE_CBIN))
    ok = np.isfinite(MG) & np.isfinite(col)
    ic = np.clip(np.floor((col - C_LO) / RIDGE_CBIN).astype(int), 0, NCR - 1)
    pix = hp.ang2pix(RIDGE_NSIDE, ra, dec, lonlat=True, nest=True)
    T = {}
    for name, npx, pp in (("L2", 192, pix), ("L1", 48, pix // 4), ("L0", 12, pix // 16), ("sky", 1, pix * 0)):
        key = (dbin.astype(np.int64) * npx + pp) * NCR + ic
        u, cnt, med = grouped_quantiles(key[ok], MG[ok].astype(float), [0.5])
        M = np.full(ND * npx * NCR, np.nan); C = np.zeros(ND * npx * NCR, int)
        M[u] = med[:, 0]; C[u] = cnt
        T[name] = (M.reshape(ND, npx, NCR), C.reshape(ND, npx, NCR))
    u, cnt, med = grouped_quantiles(ic[ok].astype(np.int64), MG[ok].astype(float), [0.5])
    M = np.full(NCR, np.nan); C = np.zeros(NCR, int); M[u] = med[:, 0]; C[u] = cnt
    T["all"] = (M, C)
    return T


def ridge_lookup(T, MGq, colq, dbinq, raq, decq):
    """ridge M_G for query stars: the finest sky level whose (distance bin, sky cell, colour bin) holds >= RIDGE_NMIN field
    stars; else all sky and all distances in that colour bin; NaN where nothing qualifies. Also returns the level used."""
    import healpy as hp
    NCR = int(round((C_HI - C_LO) / RIDGE_CBIN))
    cf = np.isfinite(colq)
    ic = np.clip(np.floor((np.where(cf, colq, 0) - C_LO) / RIDGE_CBIN).astype(int), 0, NCR - 1)
    pix = hp.ang2pix(RIDGE_NSIDE, raq, decq, lonlat=True, nest=True)
    out = np.full(len(MGq), np.nan); lev = np.full(len(MGq), -1, int)
    for li, (name, pp) in enumerate((("L2", pix), ("L1", pix // 4), ("L0", pix // 16), ("sky", pix * 0))):
        M, C = T[name]
        m = C[dbinq, pp, ic]; v = M[dbinq, pp, ic]
        take = (lev < 0) & cf & (m >= RIDGE_NMIN)
        out[take] = v[take]; lev[take] = li
    M, C = T["all"]
    take = (lev < 0) & cf & (C[ic] >= RIDGE_NMIN)
    out[take] = M[ic][take]; lev[take] = 4
    return out, lev


# ================================================================ Q3: DR3 -> DR4 proper-motion change (DR4PMA1's S)
def match_dr3(B4, B3):
    """DR4PMA1 step 1: same source_id, verified by the DR3 position propagated to J2017.5 (< 50 mas) and |dG| < 0.3; stars
    whose identifier changed are matched by propagated position and G, unique both ways. Returns (i4, i3, how)."""
    from scipy.spatial import cKDTree
    n4, n3 = len(B4["source_id"]), len(B3["source_id"])
    common, i4, i3 = np.intersect1d(B4["source_id"], B3["source_id"], assume_unique=True, return_indices=True)
    cosd = np.cos(np.radians(B3["dec"][i3]))
    ra3p = B3["ra"][i3] + np.nan_to_num(B3["pmra"][i3]) * DT_EPOCH / 3.6e6 / cosd
    de3p = B3["dec"][i3] + np.nan_to_num(B3["pmdec"][i3]) * DT_EPOCH / 3.6e6
    dpos = ang_sep_arcsec(ra3p, de3p, B4["ra"][i4], B4["dec"][i4]) * 1e3
    okpm = np.isfinite(B4["pmra"][i4]) & np.isfinite(B3["pmra"][i3]) & np.isfinite(B4["pmdec"][i4]) & np.isfinite(B3["pmdec"][i3])
    good = (dpos < POS_TOL_MAS) & (np.abs(B4["phot_g_mean_mag"][i4] - B3["phot_g_mean_mag"][i3]) < G_TOL) & okpm

    def xyz(ra, de):
        r, d = np.radians(ra), np.radians(de)
        return np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], 1)
    r4 = np.setdiff1d(np.arange(n4), i4); r3 = np.setdiff1d(np.arange(n3), i3)
    c3 = np.cos(np.radians(B3["dec"][r3]))
    tree = cKDTree(xyz(B3["ra"][r3] + np.nan_to_num(B3["pmra"][r3]) * DT_EPOCH / 3.6e6 / c3,
                       B3["dec"][r3] + np.nan_to_num(B3["pmdec"][r3]) * DT_EPOCH / 3.6e6))
    dd, ii = tree.query(xyz(B4["ra"][r4], B4["dec"][r4]), k=1, distance_upper_bound=np.radians(POS_TOL_MAS / 3.6e6))
    hit = np.isfinite(dd); ii = np.where(hit, ii, 0)
    hit &= np.abs(B4["phot_g_mean_mag"][r4] - B3["phot_g_mean_mag"][r3[ii]]) < G_TOL
    hit &= np.isfinite(B4["pmra"][r4]) & np.isfinite(B3["pmra"][r3[ii]])
    u, cnt = np.unique(ii[hit], return_counts=True)
    hit &= ~np.isin(ii, u[cnt > 1])
    J4 = np.concatenate([i4[good], r4[hit]]); J3 = np.concatenate([i3[good], r3[ii[hit]]])
    how = np.concatenate([np.zeros(int(good.sum()), np.int8), np.ones(int(hit.sum()), np.int8)])
    return J4, J3, how


def motion_change_S(B4, B3, J4, J3, field_m):
    """DR4PMA1 step 2 on the matched stars (J4 / J3), with the frame term (median per 0.2-mag G bin x HEALPix nside-4 cell,
    >= 30 stars, else per G bin) and the k scale (median chi2 per G bin x colour bin, >= 200 stars, else per G bin, / 2 ln 2)
    computed on FIELD stars only (field_m: bool over J4) and applied to every matched star. Returns S and the calibration."""
    import healpy as hp
    G4 = B4["phot_g_mean_mag"][J4].astype(float); col = B4["bp_rp"][J4].astype(float); plx = B4["parallax"][J4]
    rv = B4["radial_velocity"][J4].astype(float)
    fac = np.where(np.isfinite(rv), -2 * rv * plx / (AKM * 2.06265e8) * DT_EPOCH, 0.0)
    dE = B4["pmra"][J4] - B3["pmra"][J3] * (1 + fac)
    dN = B4["pmdec"][J4] - B3["pmdec"][J3] * (1 + fac)
    gb = np.clip(np.floor((G4 - 3.0) / FRAME_GBIN).astype(int), 0, int((21.5 - 3.0) / FRAME_GBIN))
    pix = hp.ang2pix(FRAME_NSIDE, B4["ra"][J4], B4["dec"][J4], lonlat=True)
    key = gb.astype(np.int64) * hp.nside2npix(FRAME_NSIDE) + pix
    cal = {}
    off = {}
    for nm, arr in (("E", dE), ("N", dN)):
        u, cnt, med = grouped_quantiles(key[field_m], arr[field_m], [0.5])
        ug, cg, medg = grouped_quantiles(gb[field_m].astype(np.int64), arr[field_m], [0.5])
        lut = dict(zip(u[cnt >= FRAME_NMIN].tolist(), med[cnt >= FRAME_NMIN, 0].tolist()))
        lutg = dict(zip(ug.tolist(), medg[:, 0].tolist()))
        gkeys = np.array(sorted(lutg))
        def gfall(g):
            return lutg[g] if g in lutg else lutg[int(gkeys[np.argmin(np.abs(gkeys - g))])]
        off[nm] = np.array([lut[k] if k in lut else gfall(g) for k, g in zip(key.tolist(), gb.tolist())])
        cal[f"frame_{nm}"] = dict(keys=list(lut), vals=list(lut.values()), gkeys=list(lutg), gvals=list(lutg.values()))
    eE, eN = dE - off["E"], dN - off["N"]
    sa, sd = B3["pmra_error"][J3].astype(float), B3["pmdec_error"][J3].astype(float)
    rr = np.nan_to_num(B3["pmra_pmdec_corr"][J3].astype(float))
    det = sa ** 2 * sd ** 2 * (1 - rr ** 2)
    chi2 = (eE ** 2 * sd ** 2 - 2 * eE * eN * rr * sa * sd + eN ** 2 * sa ** 2) / det
    cb = np.where(np.isfinite(col), np.digitize(np.nan_to_num(col), K_CBINS), 0)
    ckey = gb.astype(np.int64) * 10 + cb
    fk = field_m & np.isfinite(chi2)
    u, cnt, med = grouped_quantiles(ckey[fk], chi2[fk], [0.5])
    ug, cg, medg = grouped_quantiles(gb[fk].astype(np.int64), chi2[fk], [0.5])
    lutc = {k: v for k, v, c in zip(u.tolist(), med[:, 0].tolist(), cnt.tolist()) if c >= K_NMIN}
    lutg = dict(zip(ug.tolist(), medg[:, 0].tolist())); gkeys = np.array(sorted(lutg))
    def kfall(g):
        return lutg[g] if g in lutg else lutg[int(gkeys[np.argmin(np.abs(gkeys - g))])]
    kscale = np.array([lutc[k] if k in lutc else kfall(g) for k, g in zip(ckey.tolist(), gb.tolist())]) / (2 * np.log(2))
    S = np.sqrt(chi2 / kscale)
    cal["k"] = dict(keys=list(lutc), vals=list(lutc.values()), gkeys=list(lutg), gvals=list(lutg.values()))
    return S, kscale, cal, dict(sa=sa, sd=sd)


# ================================================================ Q4: VET1 vetoes (R1 and V2, three-condition rule)
def vet1_flags(sids, path=VET1_DR4):
    """per query star: V1 (R1) veto, V2 veto (rv_nb_transits >= 10 and rv_renormalised_gof > 4 and rv_chisq_pvalue <= 0.01,
    all from gaiadr4.all_source_rvs); null never vetoes; a star without a row is not vetoed. Returns (v1, v2, has_row)."""
    rows = {}
    with open(path) as f:
        for r in csv.DictReader(f):
            rows[int(r["source_id"])] = r

    def fnum(x):
        try:
            v = float(x)
            return v if math.isfinite(v) else float("nan")
        except (TypeError, ValueError):
            return float("nan")
    v1 = np.zeros(len(sids), bool); v2 = np.zeros(len(sids), bool); has = np.zeros(len(sids), bool)
    for i, s in enumerate(sids.tolist()):
        r = rows.get(int(s))
        if r is None:
            continue
        has[i] = True
        sig = fnum(r.get("gaiadr4.spurious_signal.astro_scanangle_sig35"))
        v1[i] = math.isfinite(sig) and sig > V1_THR
        nb = fnum(r.get("gaiadr4.all_source_rvs.rv_nb_transits"))
        gof = fnum(r.get("gaiadr4.all_source_rvs.rv_renormalised_gof"))
        p = fnum(r.get("gaiadr4.all_source_rvs.rv_chisq_pvalue"))
        v2[i] = math.isfinite(nb) and nb >= 10 and math.isfinite(gof) and gof > 4 and math.isfinite(p) and p <= 0.01
    return v1, v2, has


# ================================================================ the whole field build (pure function of field stars)
def build_field_tables(B4, cand_ids, cat_ids, drange, B3=None, qs=None):
    """B4: base extract (dict of arrays). cand_ids: source_ids of every component of a cut-6-surviving candidate pair.
    cat_ids: the catalogue's component ids (excluded from the field as well). drange: (dmin, dmax) of the sample (pc).
    B3: DR3 proper motions (dict as the DR3 base extract) for Q3, or None (Q3 not built). Returns a dict of tables."""
    qs = np.round(np.arange(0.005, 0.9951, 0.005), 3) if qs is None else np.asarray(qs)
    with np.errstate(divide="ignore", invalid="ignore"):
        dstar = 1000.0 / B4["parallax"]
    inr = (dstar >= drange[0]) & (dstar < drange[1])
    exc = np.isin(B4["source_id"], np.union1d(cand_ids, cat_ids))
    field = inr & star_cuts(B4) & ~exc
    fi = np.flatnonzero(field)
    G = B4["phot_g_mean_mag"].astype(float); col = B4["bp_rp"].astype(float)
    iG, iC, iD, shape = raw_bins(G[fi], col[fi], dstar[fi], drange)
    n = np.zeros(shape, int); np.add.at(n, (iG, iC, iD), 1)
    cmap, ccnt, clog = build_cells(n)
    cell = cmap[iG, iC, iD]
    ruwe = B4["ruwe"][fi].astype(float)
    Q1T, Q1C = per_cell_quantiles(cell, ruwe, len(ccnt), qs)
    # single-star RUWE model for H4 (lower quantiles per 0.5-mag G bin, field): Q05, Q25, Q50
    gq = np.clip(np.floor((G[fi] - G_LO) / GBIN).astype(int), 0, shape[0] - 1)
    ru_g, ru_gc, ru_gq = grouped_quantiles(gq.astype(np.int64), ruwe, [0.05, 0.25, 0.5, 0.75, 0.95])
    # Q2 ridge
    MG = G + 5 * np.log10(np.where(B4["parallax"] > 0, B4["parallax"], np.nan) / 100.0)
    RT = ridge_tables(MG[fi], col[fi], iD, B4["ra"][fi], B4["dec"][fi], shape[2])
    rf, rlev = ridge_lookup(RT, MG[fi], col[fi], iD, B4["ra"][fi], B4["dec"][fi])
    dev = MG[fi] - rf                                                  # field offsets from their own ridge (positive = fainter)
    NCR = int(round((C_HI - C_LO) / RIDGE_CBIN))
    icr = np.clip(np.floor((np.nan_to_num(col[fi]) - C_LO) / RIDGE_CBIN).astype(int), 0, NCR - 1)
    okd = np.isfinite(dev)
    ov_c, ov_cc, ov_q = grouped_quantiles(icr[okd].astype(np.int64), dev[okd], [0.05, 0.25, 0.5, 0.75, 0.95])
    out = dict(drange=list(drange), qs=qs, field_idx=fi, cmap=cmap, ccnt=ccnt, cell_log=clog, Q1T=Q1T, Q1C=Q1C,
               ruwe_single=dict(gbin=ru_g, n=ru_gc, q=ru_gq), ridge=RT, overlum=dict(cbin=ov_c, n=ov_cc, q=ov_q),
               n_field=int(field.sum()), n_inrange=int(inr.sum()), n_excluded_inrange=int((inr & exc).sum()),
               n_starcuts_inrange=int((inr & star_cuts(B4)).sum()),
               dr4_spm_by_G=grouped_quantiles(gq.astype(np.int64), np.hypot(B4["pmra_error"][fi], B4["pmdec_error"][fi]).astype(float) / math.sqrt(2), [0.5]))
    if B3 is not None:
        ir = np.flatnonzero(inr)                                       # match only the stars inside the sample's range
        B4s = {k: v[ir] for k, v in B4.items()}
        J4s, J3, how = match_dr3(B4s, B3)
        del B4s
        J4 = ir[J4s]
        o = np.argsort(J4); J4, J3, how = J4[o], J3[o], how[o]
        fm = field[J4]
        S, kscale, cal, e3 = motion_change_S(B4, B3, J4, J3, fm)
        Sfull = np.full(len(B4["source_id"]), np.nan); Sfull[J4] = S
        kfull = np.full(len(B4["source_id"]), np.nan); kfull[J4] = kscale
        s3full = np.full(len(B4["source_id"]), np.nan); s3full[J4] = np.sqrt(0.5 * (e3["sa"] ** 2 + e3["sd"] ** 2))
        hasS = np.isfinite(Sfull[fi])
        n3 = np.zeros(shape, int); np.add.at(n3, (iG[hasS], iC[hasS], iD[hasS]), 1)
        cmap3, ccnt3, clog3 = build_cells(n3)
        cell3 = cmap3[iG, iC, iD]
        Q3T, Q3C = per_cell_quantiles(np.where(hasS, cell3, -1), Sfull[fi], len(ccnt3), [0.5])
        s3_g, _, s3_q = grouped_quantiles(gq[hasS].astype(np.int64), s3full[fi][hasS], [0.5])
        out.update(S=Sfull, kscale=kfull, sig3=s3full, match=dict(n_matched=int(len(J4)), by_position=int(how.sum())),
                   cmap3=cmap3, ccnt3=ccnt3, cell_log3=clog3, Q3T=Q3T[:, 0], Q3C=Q3C, S_cal=cal,
                   dr3_spm_by_G=(s3_g, s3_q[:, 0]), n_field_withS=int(hasS.sum()))
    return out


def query_cuts(T, B4, idx, q_level, vet=None):
    """per-star pass flags for query stars (indices idx into B4) against the tables T at RUWE quantile level q_level.
    Returns dict of bool arrays Q1, Q2, Q3 (None if T has no Q3), Q4 (None if vet is None) and the diagnostics."""
    d = 1000.0 / B4["parallax"][idx]
    G = B4["phot_g_mean_mag"][idx].astype(float); col = B4["bp_rp"][idx].astype(float)
    iG, iC, iD, shape = raw_bins(G, col, d, T["drange"])
    j = int(np.argmin(np.abs(T["qs"] - q_level)))
    assert abs(T["qs"][j] - q_level) < 1e-9, "q_level not on the table's grid"
    thr = T["Q1T"][T["cmap"][iG, iC, iD], j]
    ru = B4["ruwe"][idx].astype(float)
    q1 = np.isfinite(ru) & (ru <= thr)
    MG = G + 5 * np.log10(B4["parallax"][idx] / 100.0)
    rq, lev = ridge_lookup(T["ridge"], MG, col, iD, B4["ra"][idx], B4["dec"][idx])
    q2 = np.isfinite(rq) & (MG >= rq - OVERLUM)
    out = dict(Q1=q1, Q2=q2, ruwe_thr=thr, ridge=rq, ridge_level=lev, MG=MG)
    if "Q3T" in T:
        S = T["S"][idx]
        thr3 = T["Q3T"][T["cmap3"][iG, iC, iD]]
        out.update(Q3=np.isfinite(S) & (S <= thr3), S=S, S_thr=thr3, S_missing=~np.isfinite(S))
    else:
        out["Q3"] = None
    if vet is not None:
        v1, v2, has = vet
        out.update(Q4=~(v1 | v2), V1=v1, V2=v2, vet_row=has)
    else:
        out["Q4"] = None
    return out


def save_tables(T, path, q_level=None):
    """compact NPZ of the threshold tables (no per-star arrays) and its sha256."""
    keep = dict(drange=np.array(T["drange"]), qs=T["qs"], cmap=T["cmap"], ccnt=T["ccnt"], Q1C=T["Q1C"],
                ruwe_single_gbin=T["ruwe_single"]["gbin"], ruwe_single_n=T["ruwe_single"]["n"], ruwe_single_q=T["ruwe_single"]["q"],
                overlum_cbin=T["overlum"]["cbin"], overlum_n=T["overlum"]["n"], overlum_q=T["overlum"]["q"],
                dr4_spm_gbin=T["dr4_spm_by_G"][0], dr4_spm_med=T["dr4_spm_by_G"][2][:, 0])
    if q_level is not None:
        j = int(np.argmin(np.abs(T["qs"] - q_level)))
        keep["Q1_thr_at_qR"] = T["Q1T"][:, j]; keep["q_R"] = np.array(q_level)
    else:
        keep["Q1T"] = T["Q1T"]
    for nm, (M, C) in T["ridge"].items():
        keep[f"ridge_{nm}_med"] = M.astype(np.float32); keep[f"ridge_{nm}_n"] = C.astype(np.int32)
    if "Q3T" in T:
        keep.update(cmap3=T["cmap3"], ccnt3=T["ccnt3"], Q3T=T["Q3T"], Q3C=T["Q3C"],
                    dr3_spm_gbin=T["dr3_spm_by_G"][0], dr3_spm_med=T["dr3_spm_by_G"][1])
        for nm in ("frame_E", "frame_N", "k"):
            c = T["S_cal"][nm]
            keep[f"{nm}_keys"] = np.array(c["keys"], np.int64); keep[f"{nm}_vals"] = np.array(c["vals"])
            keep[f"{nm}_gkeys"] = np.array(c["gkeys"], np.int64); keep[f"{nm}_gvals"] = np.array(c["gvals"])
    np.savez_compressed(path, **keep)
    return sha256(path)


def load_tables(path):
    """the inverse of save_tables, enough for query_cuts-style lookups and for cs1_h4 (no per-star S)."""
    z = np.load(path)
    T = dict(drange=tuple(z["drange"].tolist()), qs=z["qs"], cmap=z["cmap"], ccnt=z["ccnt"],
             ruwe_single=dict(gbin=z["ruwe_single_gbin"], n=z["ruwe_single_n"], q=z["ruwe_single_q"]),
             overlum=dict(cbin=z["overlum_cbin"], n=z["overlum_n"], q=z["overlum_q"]),
             dr4_spm=(z["dr4_spm_gbin"], z["dr4_spm_med"]))
    if "Q1_thr_at_qR" in z.files:
        T["Q1_thr"] = z["Q1_thr_at_qR"]; T["q_R"] = float(z["q_R"])
    T["ridge"] = {nm: (z[f"ridge_{nm}_med"].astype(float), z[f"ridge_{nm}_n"]) for nm in ("L2", "L1", "L0", "sky", "all")}
    if "Q3T" in z.files:
        T.update(cmap3=z["cmap3"], Q3T=z["Q3T"], dr3_spm=(z["dr3_spm_gbin"], z["dr3_spm_med"]),
                 k=(z["k_keys"], z["k_vals"], z["k_gkeys"], z["k_gvals"]))
    return T


# ================================================================ step 2 of the brief: q_R from the 250 pc sample
def calib250(args):
    t0 = time.time()
    OUT = []

    def P(s=""):
        print(s, flush=True); OUT.append(s)
    os.makedirs(SCR, exist_ok=True)
    P("DR4CS1 cs1_field.py --calib250: field tables inside 250 pc and the RUWE quantile level q_R (draft 1.3 Q1).")
    P("No pair velocity, relative proper motion, vtilde, r_b or gamma is formed here. kappa = 1/2 FITTED; footings never pooled.")
    P("Inputs (sha256):")
    for p in (os.path.join(EXT4, "stage_A.npz"), os.path.join(EXT4, "stage_F.npz"), os.path.join(EXT3, "stage_A.npz"), CAT250, VET1_DR4):
        P(f"  {rel(p)}  {sha256(p)}")
    B4 = load_base()
    F = np.load(os.path.join(EXT4, "stage_F.npz"))
    a, b = F["a"], F["b"]                                   # indices into stage A; F's feature matrix (velocity terms) is not read
    keep6, flow = candidate_cut_flow(B4, a, b, dist_range=None)
    cand = np.unique(np.concatenate([B4["source_id"][a[keep6]], B4["source_id"][b[keep6]]]))
    keep6r, flowr = candidate_cut_flow(B4, a, b, dist_range=(0.0, 250.0))
    P(f"[candidates] stage F {len(a)} pairs; cuts 1,2,4,5,6 (cut 3 dropped, any distance): {int(keep6.sum())} survivors, "
      f"{len(cand)} distinct component stars; flow " + ", ".join(f"{nm}: {c}" for nm, c in flow))
    P(f"[candidates] for reference, with cut 3 = d < 250: {int(keep6r.sum())} survivors (" + ", ".join(f"{nm}: {c}" for nm, c in flowr) + ")")
    cat = read_pair_ids(CAT250)
    cat_ids = np.unique(np.concatenate([cat["source_id1"], cat["source_id2"]]))
    P(f"[catalogue] {len(cat['source_id1'])} pairs, {len(cat_ids)} distinct stars; every one a cut-6 survivor component: "
      f"{bool(np.all(np.isin(cat_ids, cand)))}")
    B3 = load_base(os.path.join(EXT3, "stage_A.npz"), cols=BASE_COLS)
    T = build_field_tables(B4, cand, cat_ids, (0.0, 250.0), B3=B3)
    del B3
    cl = T["cell_log"]
    P(f"[field] stars with 1000/plx < 250 pc: {T['n_inrange']}; passing cuts 1,2,4,7,8 alone: {T['n_starcuts_inrange']}; "
      f"field (not a candidate or catalogue component): {T['n_field']}")
    P(f"[cells Q1/Q2] raw cells {cl['n_raw']}, merged cells {cl['n_cells']} (empty {cl['empty_cells']}, below 200: {cl['cells_below_nmin']}); "
      f"colour merges {cl['colour_merges']}, NaN-colour merges {cl['nan_merges']}, G-row merges {cl['g_row_merges']}")
    cl3 = T["cell_log3"]
    P(f"[Q3] DR3 match {T['match']['n_matched']} stars ({T['match']['by_position']} by position); field stars with S {T['n_field_withS']}; "
      f"cells {cl3['n_cells']} (below 200: {cl3['cells_below_nmin']}); median field S {np.nanmedian(T['S'][T['field_idx']]):.4f} "
      f"(chi_2 expectation 1.1774)")
    # ---------------------------------------------------------------- catalogue stars
    sid = B4["source_id"]; o = np.argsort(sid)
    def idx_of(x):
        k = o[np.searchsorted(sid[o], x)]
        assert np.all(sid[k] == x)
        return k
    k1, k2 = idx_of(cat["source_id1"]), idx_of(cat["source_id2"])
    vet = vet1_flags(np.concatenate([cat["source_id1"], cat["source_id2"]]))
    n = len(k1)
    ru1, ru2 = B4["ruwe"][k1].astype(float), B4["ruwe"][k2].astype(float)
    rmax = np.fmax(ru1, ru2)
    edge = float(np.nanquantile(rmax, 1 / 3))                     # DR4HC1 / DR4BT1 tercile edge, unrounded
    target = rmax <= edge
    P(f"[target] pair-max RUWE tercile edge {edge:.6f} (DR4HC1 / DR4BT1 print 1.0127); cleanest third {int(target.sum())} of {n} pairs")
    # thresholds at every level for the 14,832 stars
    kk = np.concatenate([k1, k2])
    d_ = 1000.0 / B4["parallax"][kk]
    iG, iC, iD, _ = raw_bins(B4["phot_g_mean_mag"][kk].astype(float), B4["bp_rp"][kk].astype(float), d_, (0.0, 250.0))
    thr = T["Q1T"][T["cmap"][iG, iC, iD]]                         # (2n, nq)
    ru = np.concatenate([ru1, ru2])
    passS = ru[:, None] <= thr
    passP = passS[:n] & passS[n:]
    sd = np.sum(passP != target[:, None], axis=0)
    inter = np.sum(passP & target[:, None], axis=0); uni = np.sum(passP | target[:, None], axis=0)
    jac = inter / np.maximum(uni, 1)
    frac = passP.mean(0)
    j_sd = int(np.argmin(sd)); j_fr = int(np.argmin(np.abs(frac - target.mean())))
    qs = T["qs"]
    q_R = float(qs[j_sd])
    P(f"[q_R] objective: minimise the number of pairs whose Q1 pair selection (both stars RUWE <= field quantile q of their "
      f"cell) differs from the target set (pair-max RUWE <= {edge:.4f}), over q = 0.005 ... 0.995 in steps of 0.005")
    P(f"[q_R] minimum at q_R = {q_R:.3f}: {int(sd[j_sd])} pairs differ ({sd[j_sd]/n:.4f} of {n}); Q1 passes {int(passP[:, j_sd].sum())} "
      f"pairs (target {int(target.sum())}); Jaccard {jac[j_sd]:.4f}; agreement {1 - sd[j_sd]/n:.4f}")
    P(f"[q_R] information: the level that matches the target's pair count is q = {qs[j_fr]:.3f} (passes {int(passP[:, j_fr].sum())}, "
      f"{int(sd[j_fr])} differ, Jaccard {jac[j_fr]:.4f}); best Jaccard at q = {qs[int(np.argmax(jac))]:.3f} ({jac.max():.4f})")
    win = [(float(qs[j]), int(sd[j]), int(passP[:, j].sum())) for j in range(max(0, j_sd - 4), min(len(qs), j_sd + 5))]
    P("[q_R] neighbourhood (q, pairs differing, pairs passing): " + "; ".join(f"{a_:.3f} {b_} {c_}" for a_, b_, c_ in win))
    thr_med = float(np.median(thr[:, j_sd]))
    P(f"[q_R] per-star RUWE threshold at q_R over the catalogue's stars: median {thr_med:.4f}, 5-95 % "
      f"{np.percentile(thr[:, j_sd], 5):.4f}-{np.percentile(thr[:, j_sd], 95):.4f}")
    # ---------------------------------------------------------------- pass fractions at q_R
    Qa = query_cuts(T, B4, kk, q_R, vet=vet)
    def pair(x):
        return x[:n] & x[n:]
    q1, q2, q3, q4 = pair(Qa["Q1"]), pair(Qa["Q2"]), pair(Qa["Q3"]), pair(Qa["Q4"])
    c1 = q1 & q2; c2 = c1 & q3 & q4
    fr = dict(Q1=float(q1.mean()), Q2=float(q2.mean()), C1=float(c1.mean()), Q3=float(q3.mean()), Q4=float(q4.mean()), C2=float(c2.mean()))
    P(f"[fractions] 250 pc catalogue, {n} pairs, both stars pass: Q1 {fr['Q1']:.4f} ({int(q1.sum())}), Q2 {fr['Q2']:.4f} ({int(q2.sum())}), "
      f"C1 = Q1+Q2 {fr['C1']:.4f} ({int(c1.sum())}; planning 0.26), Q3 {fr['Q3']:.4f} ({int(q3.sum())}), Q4 {fr['Q4']:.4f} ({int(q4.sum())}), "
      f"C2 = C1+Q3+Q4 {fr['C2']:.4f} ({int(c2.sum())}; planning 0.10)")
    P(f"[fractions] Q2 stars without a ridge (fail Q2): {int(np.sum(~np.isfinite(Qa['ridge'])))}; ridge level used (L2/L1/L0/sky/all): "
      + " ".join(str(int(np.sum(Qa['ridge_level'] == v))) for v in range(5)))
    P(f"[fractions] Q3 stars without S (unmatched in DR3; fail Q3): {int(Qa['S_missing'].sum())}; Q4 stars vetoed V1 {int(Qa['V1'].sum())}, "
      f"V2 {int(Qa['V2'].sum())} (VET1 RESULT: 398 / 222); stars with no VET1 row {int((~Qa['vet_row']).sum())}")
    P(f"[fractions] field false-positive check: field stars failing Q1 at q_R {1 - np.mean(B4['ruwe'][T['field_idx']] <= T['Q1T'][T['cmap'][raw_bins(B4['phot_g_mean_mag'][T['field_idx']].astype(float), B4['bp_rp'][T['field_idx']].astype(float), 1000.0/B4['parallax'][T['field_idx']], (0.0, 250.0))[:3]], j_sd]):.4f} "
      f"(expected about {1 - q_R:.3f})")
    # overlap of the clean sets with DR4BT1's sets (non-velocity)
    P(f"[overlap] C1 pairs inside the cleanest third: {int((c1 & target).sum())} of {int(c1.sum())}; Q1 pairs inside it: {int((q1 & target).sum())}")
    # ---------------------------------------------------------------- outputs
    tab = os.path.join(HERE, "cs1_field_250pc_tables.npz")
    h_tab = save_tables(T, tab, q_level=q_R)
    full = os.path.join(SCR, "cs1_field_250pc_tables_allq.npz")
    h_full = save_tables(T, full, q_level=None)
    np.savez_compressed(os.path.join(SCR, "cs1_field_250pc_stars.npz"), field_idx=T["field_idx"], S=T["S"].astype(np.float32),
                        kscale=T["kscale"].astype(np.float32), sig3=T["sig3"].astype(np.float32))
    res = dict(lane="DR4CS1", file="cs1_field.py --calib250", note="no pair velocity formed; d < 250 pc only; kappa = 1/2 FITTED; footings never pooled",
               target_edge=edge, target_pairs=int(target.sum()), n_pairs=n,
               objective="minimise #pairs where (both stars RUWE <= per-cell field quantile q) != (pair-max RUWE <= tercile edge), q on a 0.005 grid",
               q_R=q_R, pairs_differ=int(sd[j_sd]), q1_pairs=int(passP[:, j_sd].sum()), jaccard=float(jac[j_sd]),
               q_match_count=float(qs[j_fr]), q_best_jaccard=float(qs[int(np.argmax(jac))]),
               scan=dict(q=qs.tolist(), pairs_differ=sd.tolist(), q1_pairs=passP.sum(0).tolist(), jaccard=jac.tolist()),
               fractions=fr, planning=dict(C1=0.26, C2=0.10),
               counts=dict(Q1=int(q1.sum()), Q2=int(q2.sum()), C1=int(c1.sum()), Q3=int(q3.sum()), Q4=int(q4.sum()), C2=int(c2.sum())),
               field=dict(n_field=T["n_field"], n_inrange=T["n_inrange"], n_starcuts=T["n_starcuts_inrange"], n_candidate_stars=int(len(cand)),
                          candidate_flow=flow, cells=cl, cells_Q3=cl3, match=T["match"], n_field_withS=T["n_field_withS"]),
               tables=dict(path=rel(tab), sha256=h_tab, full_scratch=rel(full), full_sha256=h_full),
               threshold_at_qR=dict(median=thr_med))
    json.dump(res, open(os.path.join(HERE, "cs1_qR.json"), "w"), indent=1)
    P(f"[out] {rel(tab)} sha256 {h_tab}")
    P(f"[out] scratch {rel(full)} sha256 {h_full}")
    P(f"[done] {time.time() - t0:.0f} s")
    open(os.path.join(HERE, "cs1_qR.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--calib250", action="store_true")
    a = ap.parse_args()
    if a.calib250:
        calib250(a)
    else:
        ap.print_help()
