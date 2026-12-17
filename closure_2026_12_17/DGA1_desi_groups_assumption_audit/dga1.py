#!/usr/bin/env python3
"""DGA1: audit of the assumptions under the DESI groups quiescence lead.

Implements FROZEN_CRITERIA.md (commit b5ab3139ad); readings and departures in DEPARTURES.md.
Own implementation of the finder-free measurement (QW21 Part A), s_q (QW24) and Model S (QW26),
written from their criteria texts; imports no record code.

  nice -n 15 python3 -B -W ignore dga1.py            -> dga1_results.json / dga1_results.out
  DGA1_MUTATE=1 nice -n 15 python3 -B -W ignore dga1.py   -> dga1_mut_results.json / .out (T4b only)

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
"""
import hashlib, json, os, sys, time
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
import healpy as hp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CAT = os.path.join(ROOT, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits")
SHA = "fa209a94993c9500ef04960b367ec55dcc799e9a3d0ac00bf2af762add39368b"
ECAT = os.path.join(ROOT, "_external_data", "erass1_clusters_bulbul2024", "erass1cl_primary_v3.2.fits")
MUTATE = os.environ.get("DGA1_MUTATE") == "1"
C = 299792.458; G_SI = 6.674e-11; MSUN = 1.98892e30; KPC = 3.085678e19
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
REF_S, REF_Z, REF_N, REF_F4 = 0.0570, 25.17, 9855, 0.0655   # record: QW26 Model S, QW21 Part A
PLANT = 0.0570
SEED = 20261217
LOG = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()


# ------------------------------------------------------------------ cosmology (flat, Om 0.3, H0 70)
_zg = np.linspace(0.0, 0.6, 6001)
_dc = np.concatenate([[0.0], np.cumsum(0.5 * (1 / np.sqrt(0.3 * (1 + _zg[1:]) ** 3 + 0.7) +
                                               1 / np.sqrt(0.3 * (1 + _zg[:-1]) ** 3 + 0.7)) * np.diff(_zg))])
_dc *= C / 70.0 * 1e3  # kpc


def DA_kpc(z):
    return np.interp(z, _zg, _dc) / (1 + z)


def unitvec(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])


def gapper(v):
    v = np.sort(v); n = len(v); i = np.arange(1, n)
    return np.sqrt(np.pi) / (n * (n - 1)) * np.sum(i * (n - i) * np.diff(v))


def clip3(v):
    keep = np.ones(len(v), bool)
    for _ in range(3):
        if keep.sum() < 2: break
        keep = np.abs(v) <= 3 * gapper(v[keep])
    return keep


def circ_median(ra):
    ref = ra[0]
    return (np.median((ra - ref + 180.0) % 360.0 - 180.0) + ref) % 360.0


def trunc_normal(rng, sd, n, lim=1000.0):
    out = rng.normal(0, sd, int(1.5 * n) + 20); out = out[np.abs(out) < lim]
    while len(out) < n:
        e = rng.normal(0, sd, int(1.5 * n) + 20); out = np.concatenate([out, e[np.abs(e) < lim]])
    return out[:n]


def sig_law(M, a0):
    """km/s; sigma^4 = (4/81) G M a0, M in solar masses."""
    return (4 / 81 * G_SI * M * MSUN * a0) ** 0.25 / 1e3


# ------------------------------------------------------------------ regression with pixel jackknife
def fit(y, X, pix):
    A = np.column_stack([np.ones(len(y)), X])
    o = np.argsort(pix, kind="stable"); A = A[o]; yy = y[o]; pp = pix[o]
    XtX = A.T @ A; Xty = A.T @ yy
    b = np.linalg.solve(XtX, Xty)
    up, st = np.unique(pp, return_index=True); en = np.append(st[1:], len(pp))
    B = np.empty((len(up), A.shape[1]))
    for j, (s, e) in enumerate(zip(st, en)):
        Ap = A[s:e]
        B[j] = np.linalg.solve(XtX - Ap.T @ Ap, Xty - Ap.T @ yy[s:e])
    n = len(up)
    se = np.sqrt((n - 1) / n * ((B - B.mean(0)) ** 2).sum(0))
    return b, se


def zs_(x, ref=None):
    ref = x if ref is None else ref
    return (x - np.mean(ref)) / np.std(ref)


# ------------------------------------------------------------------ load
t0 = time.time()
assert sha256(CAT) == SHA, "catalogue hash mismatch: stop"
P(f"DGA1{' [MUTATE]' if MUTATE else ''}. DESI catalogue sha256 verified.")
NEED = ["RA", "DEC", "Z", "ABS_MAG_R", "APP_MAG_R", "IGRP", "WEIGHT", "Z_ASSIGNED_FLAG", "G_R", "IS_SAT",
        "QUIESCENT", "LOGMSTAR"]
with fits.open(CAT, memmap=True) as h:
    d = h[1].data
    COL = {c: np.asarray(d[c]).astype(np.asarray(d[c]).dtype.newbyteorder("="), copy=True) for c in NEED}
NROW = len(COL["Z"])
spec = COL["Z_ASSIGNED_FLAG"] == 0
mstar = np.where(np.isfinite(COL["LOGMSTAR"]) & (COL["LOGMSTAR"] > 0), 10.0 ** np.clip(COL["LOGMSTAR"], 0, 15), 0.0)
wm_all = COL["WEIGHT"] * mstar
P(f"rows {NROW}; spectroscopic (Z_ASSIGNED_FLAG == 0) {int(spec.sum())} ({spec.mean():.3f})")

# ------------------------------------------------------------------ step 1: own group list
order = np.argsort(COL["IGRP"], kind="stable")
ig_s = COL["IGRP"][order]
gid, start, cnt = np.unique(ig_s, return_index=True, return_counts=True)
nspec = np.add.reduceat(spec[order].astype(int), start)
L = dict(ra=[], dec=[], zg=[], sig=[])
for gi in np.where(nspec >= 5)[0]:
    rows = order[start[gi]:start[gi] + cnt[gi]]; rows = rows[spec[rows]]
    zv = COL["Z"][rows]; zg = np.median(zv)
    if not (0.02 <= zg <= 0.25): continue
    v = C * (zv - zg) / (1 + zg); keep = clip3(v)
    if keep.sum() < 5: continue
    sg = gapper(v[keep])
    if not (50 <= sg <= 1500): continue
    L["ra"].append(circ_median(COL["RA"][rows][keep])); L["dec"].append(float(np.median(COL["DEC"][rows][keep])))
    L["zg"].append(zg); L["sig"].append(sg)
L = {k: np.array(v) for k, v in L.items()}
NG = len(L["zg"]); L["DA"] = DA_kpc(L["zg"]); L["pix"] = hp.ang2pix(8, L["ra"], L["dec"], lonlat=True)
Ug = unitvec(L["ra"], L["dec"])
P(f"own group list: {NG} groups (record's QW18 list: 13,226) ({time.time()-t0:.0f} s)")

# ------------------------------------------------------------------ tracers and cached apertures
si = np.where(spec)[0]
Us = unitvec(COL["RA"][si], COL["DEC"][si]); zs = COL["Z"][si].astype(float)
ms = mstar[si]; wt = COL["WEIGHT"][si].astype(float); wms = wt * ms
qu = COL["QUIESCENT"][si].astype(float); sat = COL["IS_SAT"][si].astype(bool)
absm = COL["ABS_MAG_R"][si].astype(float); gr = COL["G_R"][si].astype(float); igs = COL["IGRP"][si]
T = cKDTree(Us)
AP = [None] * NG; ANG = [None] * NG
for i in range(NG):
    a = 500.0 / L["DA"][i]
    idx = np.array(T.query_ball_point(Ug[i], 2 * np.sin(a / 2)), int)
    ang = 2 * np.arcsin(np.clip(np.linalg.norm(Us[idx] - Ug[i], axis=1) / 2, 0, 1)) * L["DA"][i]
    w = ang <= 500.0
    AP[i] = idx[w]; ANG[i] = ang[w]
P(f"apertures cached ({time.time()-t0:.0f} s)")

# T5 colour class: redder than the median G_R of its 0.5-mag ABS_MAG_R bin
edges = np.arange(-24.0, -13.99, 0.5)
b_all = np.clip(np.digitize(absm, edges) - 1, 0, len(edges) - 2)
med_gr = np.full(len(edges) - 1, np.nan); nb = np.bincount(b_all, minlength=len(edges) - 1)
for b in range(len(edges) - 1):
    if nb[b] >= 1000: med_gr[b] = np.median(gr[b_all == b])
good = np.where(np.isfinite(med_gr))[0]
for b in range(len(edges) - 1):
    if not np.isfinite(med_gr[b]): med_gr[b] = med_gr[good[np.argmin(np.abs(good - b))]]
red = (gr > med_gr[b_all]).astype(float)
P(f"T5 colour class: agreement of 'redder than bin median' with QUIESCENT {np.mean(red == qu):.3f}")

# ------------------------------------------------------------------ bias table (declared departure 3)
BN = np.array([5, 6, 7, 8, 9, 10, 12, 14, 16, 20, 25, 30, 40, 50, 70, 100, 150, 200, 300, 500])
BS = np.array([50, 75, 100, 150, 200, 300, 400, 500, 650, 800, 1000, 1250, 1500.0])
rb = np.random.default_rng(SEED)
BT = np.zeros((len(BN), len(BS))); SK = np.zeros_like(BT)
for a_, n0 in enumerate(BN):
    for b_, sd in enumerate(BS):
        vals = []; skip = 0
        for _ in range(400):
            dd = trunc_normal(rb, sd, n0); kp = clip3(dd)
            if kp.sum() < 5: skip += 1; continue
            vals.append(np.log10(gapper(dd[kp])))
        BT[a_, b_] = (np.mean(vals) - np.log10(sd)) if vals else np.nan; SK[a_, b_] = skip / 400
lBN, lBS = np.log(BN), np.log(BS)


def _interp2(Tb, n0, sd):
    x = np.clip(np.log(n0), lBN[0], lBN[-1]); y = np.clip(np.log(sd), lBS[0], lBS[-1])
    i = np.clip(np.searchsorted(lBN, x) - 1, 0, len(BN) - 2); j = np.clip(np.searchsorted(lBS, y) - 1, 0, len(BS) - 2)
    fx = (x - lBN[i]) / (lBN[i + 1] - lBN[i]); fy = (y - lBS[j]) / (lBS[j + 1] - lBS[j])
    return ((1 - fx) * (1 - fy) * Tb[i, j] + fx * (1 - fy) * Tb[i + 1, j] + (1 - fx) * fy * Tb[i, j + 1] + fx * fy * Tb[i + 1, j + 1])


def bias_of(n0, sd):
    return _interp2(BT, n0, sd), _interp2(SK, n0, sd)


P(f"bias table built: {len(BN)} x {len(BS)} nodes, 400 mocks each; range {np.nanmin(BT):+.4f} .. {np.nanmax(BT):+.4f} "
  f"({time.time()-t0:.0f} s)")


# ------------------------------------------------------------------ measurement
def stats(i, k, vk, n0, zc, ang_k):
    """k = survivor tracer indices, vk their velocities; returns the per-group row or None."""
    sg = gapper(vk)
    if not (50 <= sg <= 1500): return None
    Map = np.sum(wms[k])
    if Map <= 0: return None
    bi, sk = bias_of(n0, sg)
    if sk > 0.2 or not np.isfinite(bi): return None
    st = sat[k]; w = wt[k]
    sq = np.sum(w[st] * qu[k][st]) / np.sum(w[st]) if st.any() else np.nan
    sqc = np.sum(w[st] * red[k][st]) / np.sum(w[st]) if st.any() else np.nan
    top = np.argmax(wms[k]); rest = np.ones(len(k), bool); rest[top] = False
    sqf = np.sum(w[rest] * qu[k][rest]) / np.sum(w[rest]) if rest.any() else np.nan
    return dict(i=i, sig=sg, N=len(k), N0=n0, Map=Map, rr=np.sqrt(np.mean(ang_k ** 2)), zc=zc, bias=bi,
                f4=np.sum(w * qu[k]) / np.sum(w), sq=sq, sqc=sqc, sqf=sqf)


def window(i, z_use, mask=None):
    idx = AP[i]; ang = ANG[i]
    if mask is not None:
        m = mask[idx]; idx = idx[m]; ang = ang[m]
    if len(idx) < 5: return None
    zc = L["zg"][i]
    for _ in range(3):
        w = np.abs(C * (z_use[idx] - zc) / (1 + zc)) < 1000
        if w.sum() == 0: break
        zc = np.median(z_use[idx][w])
    v = C * (z_use[idx] - zc) / (1 + zc); w = np.abs(v) < 1000
    if w.sum() < 5: return None
    return idx[w], v[w], ang[w], zc


def measure(z_use=None, mask=None, groups=None, keep_members=False):
    z_use = zs if z_use is None else z_use
    rows = []; mem = {}
    for i in (range(NG) if groups is None else groups):
        wv = window(i, z_use, mask)
        if wv is None: continue
        idw, vw, angw, zc = wv
        kp = clip3(vw)
        if kp.sum() < 5: continue
        r = stats(i, idw[kp], vw[kp], len(vw), zc, angw[kp])
        if r is None: continue
        rows.append(r)
        if keep_members: mem[i] = (idw, vw, angw, kp)
    A = {k: np.array([r[k] for r in rows]) for k in rows[0]} if rows else {}
    return (A, mem) if keep_members else A


def model_S(A, a0, sqkey="sq", extra=None, Mkey="Map", rows=None, pix=None, zref=None, quartile=None):
    """Returns dict(s, se, z, n, b, sel). extra: list of arrays appended before s_q. rows: boolean pre-selection."""
    M = A[Mkey]
    reg = G_SI * M * MSUN / (A["rr"] * KPC) ** 2 < 0.5 * a0
    sel = reg & np.isfinite(A[sqkey]) & (M > 0)
    if extra is not None:
        for e in extra: sel &= np.isfinite(e)
    if rows is not None: sel &= rows
    if sel.sum() < 30: return dict(n=int(sel.sum()), s=np.nan, se=np.nan, z=np.nan, sel=sel)
    r = np.log10(A["sig"]) - np.log10(sig_law(M, a0)) - A["bias"]
    lM = np.log10(M); lgR = np.log10(A["rr"])
    ref = sel if zref is None else zref
    zR = zs_(lgR, lgR[ref]); zz = zs_(A["zc"], A["zc"][ref]); zq = zs_(A[sqkey], A[sqkey][ref])
    cols = [lM, lM ** 2, A["N"], np.log10(A["N"]), zR, zR ** 2, zz]
    if extra is not None: cols += [zs_(e, e[ref]) if np.std(e[ref]) > 0 else e for e in extra]
    cols.append(zq)
    X = np.column_stack(cols)
    use = sel if quartile is None else (sel & quartile)
    px = (L["pix"][A["i"]] if pix is None else pix)
    b, se = fit(r[use], X[use], px[use])
    return dict(s=float(b[-1]), se=float(se[-1]), z=float(b[-1] / se[-1]), n=int(use.sum()), b=b.tolist(),
                bse=se.tolist(), sel=sel, r=r, zq=zq, X=X)


def word3(z, s, hi="SURVIVES", lo="ABSORBED", mid="PARTIAL"):
    return hi if (z >= 5 and s > 0) else (lo if z < 2 else mid)


def clean(o):
    if isinstance(o, dict): return {k: clean(v) for k, v in o.items() if k not in ("sel", "r", "zq", "X")}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, np.ndarray): return o.tolist()
    if isinstance(o, (np.floating,)): return float(o)
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, (np.bool_,)): return bool(o)
    return o


# magnitude limits from the catalogue itself (T1 rule) and class offsets (T4b)
def dmk(z, q=None, pct=95):
    m = np.abs(zs - z) <= 0.005
    if q is not None: m &= (qu == q)
    return float(np.percentile(COL["APP_MAG_R"][si][m] - absm[m], pct))


def mlim(z):
    return 19.5 - dmk(z, pct=95) - 0.10


# ================================================================== base measurement
BASE, MEM = measure(keep_members=True)
P(f"base finder-free measurement: {len(BASE['i'])} groups ({time.time()-t0:.0f} s)")
RES = {"mutate": MUTATE, "n_list": NG, "n_base": int(len(BASE["i"])), "criteria_commit": "b5ab3139ad"}
RES["footings"] = {}


def t4b(a0, z_par, mutate, nreal=20, seed_off=0):
    """Flux-limit null on law-abiding parents. Returns dict."""
    M_par = mlim(z_par)
    zgrid = [0.10, 0.12, 0.14, 0.16, 0.18, 0.20, 0.22, 0.24]
    off = {z: (dmk(z, q=0.0, pct=50), dmk(z, q=1.0, pct=50)) for z in zgrid}
    par = []
    for j, i in enumerate(BASE["i"]):
        if BASE["zc"][j] > z_par or i not in MEM: continue
        idw, vw, angw, kp = MEM[i]
        k = idw[kp]; ak = angw[kp]; m = absm[k] <= M_par
        if m.sum() < 5: continue
        k = k[m]; ak = ak[m]
        st = sat[k]
        sqp = np.sum(wt[k][st] * qu[k][st]) / np.sum(wt[k][st]) if st.any() else np.nan
        par.append(dict(i=i, k=k, ang=ak, zc=BASE["zc"][j], Mtrue=np.sum(wms[k]), sqp=sqp))
    out = dict(z_par=z_par, M_par=M_par, n_parents=len(par))
    if len(par) < 300:
        out["word"] = "NO-DATA"; return out
    sqp = np.array([p["sqp"] for p in par]); okp = np.isfinite(sqp)
    zsq = np.where(okp, (sqp - sqp[okp].mean()) / sqp[okp].std(), 0.0)
    rng = np.random.default_rng(SEED + 400 + seed_off)
    S, Zc, LN, NR = [], [], [], []
    for _ in range(nreal):
        rows = []
        for jp, p in enumerate(par):
            sd = 10 ** 0.25 * sig_law(p["Mtrue"], a0) * (10 ** (PLANT * zsq[jp]) if mutate else 1.0)
            k = p["k"]; v = trunc_normal(rng, sd, len(k))
            for zt in [None] + zgrid:
                if zt is None:
                    m = np.ones(len(k), bool); zobs = p["zc"]
                else:
                    if zt <= p["zc"]: continue
                    o = np.where(qu[k] > 0.5, off[zt][1], off[zt][0]); m = absm[k] + o <= 19.5; zobs = zt
                if m.sum() < 5: continue
                vv = v[m]; kk = k[m]; aa = p["ang"][m]; kp = clip3(vv)
                if kp.sum() < 5: continue
                r = stats(p["i"], kk[kp], vv[kp], int(m.sum()), zobs, aa[kp])
                if r is not None: rows.append(r)
        if len(rows) < 1500:
            out["word"] = "NO-DATA"; out["n_rows"] = len(rows); return out
        A = {k_: np.array([r[k_] for r in rows]) for k_ in rows[0]}
        f = model_S(A, a0)
        S.append(f["s"]); Zc.append(f["b"][7]); LN.append(f["b"][4]); NR.append(f["n"])
        if len(S) == 1: out["first_se"] = f["se"]; out["rows_by_z"] = {str(z): int(np.sum(np.isclose(A["zc"], z))) for z in zgrid}
    out.update(mean_s=float(np.mean(S)), sd_s=float(np.std(S, ddof=1)), n_rows=int(np.mean(NR)),
               mean_zc_coef=float(np.mean(Zc)), mean_logN_coef=float(np.mean(LN)), all_s=[float(x) for x in S])
    return out


if MUTATE:
    norm = json.load(open(os.path.join(HERE, "dga1_results.json")))
    bites = True
    for foot, a0 in FOOT.items():
        o = t4b(a0, 0.08, True)
        base = norm["footings"][foot]["T4b"]["z_par_0.08"]["mean_s"]
        diff = o.get("mean_s", np.nan) - base
        ok = bool(diff >= 0.0114)
        bites &= ok
        P(f"[{foot}] MUTATE T4b (z_par 0.08): parents {o['n_parents']}, mean s {o.get('mean_s', float('nan')):+.4f} "
          f"(normal {base:+.4f}); difference {diff:+.4f} vs line +0.0114 -> {'BITES' if ok else 'DOES NOT BITE'}")
        RES["footings"][foot] = dict(T4b_mutate=o, normal_mean_s=base, diff=diff, bites=ok)
    P(f"MUTATE: {'BITES (exit 1 as declared)' if bites else 'DOES NOT BITE -> T4b VOID'}; runtime {time.time()-t0:.0f} s")
    json.dump(clean(RES), open(os.path.join(HERE, "dga1_mut_results.json"), "w"), indent=1)
    open(os.path.join(HERE, "dga1_mut_results.out"), "w").write("\n".join(LOG) + "\n")
    sys.exit(1 if bites else 0)

# non-spectroscopic rows for T3
ni = np.where(~spec)[0]
Un = unitvec(COL["RA"][ni], COL["DEC"][ni]); Tn = cKDTree(Un); wmn = wm_all[ni]; ign = COL["IGRP"][ni]
nsp = np.array([len(AP[i]) for i in BASE["i"]], float)
nns = np.zeros(len(BASE["i"])); mfill = np.zeros(len(BASE["i"]))
for j, i in enumerate(BASE["i"]):
    a = 500.0 / L["DA"][i]
    idx = np.array(Tn.query_ball_point(Ug[i], 2 * np.sin(a / 2)), int)
    if len(idx):
        ang = 2 * np.arcsin(np.clip(np.linalg.norm(Un[idx] - Ug[i], axis=1) / 2, 0, 1)) * L["DA"][i]
        idx = idx[ang <= 500.0]
    nns[j] = len(idx)
    idw, vw, angw, kp = MEM[i]
    vals, cts = np.unique(igs[idw[kp]], return_counts=True); modal = vals[np.argmax(cts)]
    mfill[j] = np.sum(wmn[idx][ign[idx] == modal]) if len(idx) else 0.0
comp = nsp / (nsp + nns)
BASE["comp"] = comp; BASE["Mcorr"] = BASE["Map"] / comp; BASE["Mfill"] = BASE["Map"] + mfill
P(f"T3 inputs: projected completeness c median {np.median(comp):.3f} (p5 {np.percentile(comp,5):.3f}, p95 "
  f"{np.percentile(comp,95):.3f}); median mass added by modal-group lost rows {np.median(mfill/BASE['Map']):.3f} of M_ap")

# eRASS1 for T8
ESHA = sha256(ECAT)
with fits.open(ECAT, memmap=True) as h:
    e = h[1].data
    ERA = np.asarray(e["RA"], float); EDEC = np.asarray(e["DEC"], float); EZ = np.asarray(e["BEST_Z"], float)
    EMG = np.asarray(e["MGAS500"], float) * 1e11
P(f"eRASS1 sha256 {ESHA}; rows {len(ERA)}")
Ue = unitvec(ERA, EDEC); Te = cKDTree(Ue)
mgas = np.full(len(BASE["i"]), np.nan)
for j, i in enumerate(BASE["i"]):
    a = 500.0 / L["DA"][i]
    idx = np.array(Te.query_ball_point(Ug[i], 2 * np.sin(a / 2)), int)
    if not len(idx): continue
    ang = 2 * np.arcsin(np.clip(np.linalg.norm(Ue[idx] - Ug[i], axis=1) / 2, 0, 1)) * L["DA"][i]
    ok = (ang <= 500.0) & (np.abs(EZ[idx] - BASE["zc"][j]) <= 0.01) & (EMG[idx] > 0)
    if ok.any(): mgas[j] = EMG[idx][ok][np.argmin(ang[ok])]
BASE["Mgas"] = mgas

for foot, a0 in FOOT.items():
    P(f"\n================ footing {foot} (a0 = {a0:.4e}) ================")
    R = {}
    # ---------------- T0
    S0 = model_S(BASE, a0)
    reg = G_SI * BASE["Map"] * MSUN / (BASE["rr"] * KPC) ** 2 < 0.5 * a0
    r0 = np.log10(BASE["sig"]) - np.log10(sig_law(BASE["Map"], a0)) - BASE["bias"]
    lM = np.log10(BASE["Map"]); f4z = zs_(BASE["f4"], BASE["f4"][reg])
    bq, sq_ = fit(r0[reg], np.column_stack([lM, lM ** 2, BASE["N"], np.log10(BASE["N"]), f4z])[reg], L["pix"][BASE["i"]][reg])
    f4s, f4z_ = float(bq[-1]), float(bq[-1] / sq_[-1])
    rep = (abs(S0["s"] - REF_S) <= 0.15 * REF_S and S0["z"] >= 15 and abs(S0["n"] - REF_N) <= 0.05 * REF_N
           and abs(f4s - REF_F4) <= 0.15 * REF_F4)
    sS = S0["s"]; sel0 = S0["sel"]
    R["T0"] = dict(word="REPRODUCED" if rep else "NOT-REPRODUCED", model_S=S0, f4_coef=f4s, f4_z=f4z_, f4_n=int(reg.sum()),
                   mean_r=float(np.mean(S0["r"][sel0])), median_y=float(np.median((G_SI * BASE["Map"] * MSUN / (BASE["rr"] * KPC) ** 2 / a0)[sel0])))
    names = ["const", "lM", "lM2", "N", "logN", "lgR", "lgR2", "zc", "sq"]
    P(f"T0: own Model S s_q {S0['s']:+.4f} SE {S0['se']:.4f} z {S0['z']:+.2f} n {S0['n']} (record +0.0570, z +25.17, n 9,855); "
      f"QW21 form F4 {f4s:+.4f} z {f4z_:+.2f} n {int(reg.sum())} (record +0.0655, z +28.42, n 9,854) -> {R['T0']['word']}")
    P("    Model S coefficients (z): " + ", ".join(f"{n} {b:+.4f} ({b/s:+.1f})" for n, b, s in zip(names[1:], S0["b"][1:], S0["bse"][1:])))
    P(f"    mean r {R['T0']['mean_r']:+.3f} dex; median y {R['T0']['median_y']:.4f}")
    # ---------------- K1
    rk = np.random.default_rng(SEED + 1); n5 = n3 = 0
    Xs = S0["X"][sel0]; rs = S0["r"][sel0]; ps = L["pix"][BASE["i"]][sel0]
    for _ in range(200):
        Xp = Xs.copy(); Xp[:, -1] = rk.permutation(Xp[:, -1]); b_, s_ = fit(rs, Xp, ps); zz_ = b_[-1] / s_[-1]
        n5 += zz_ >= 5; n3 += zz_ >= 3
    R["K1"] = dict(z_ge5=int(n5), z_ge3=int(n3), pass_=bool(n5 == 0 and n3 <= 10))
    P(f"K1 permutation: z >= 5 in {n5}/200, z >= 3 in {n3}/200 -> {'PASS' if R['K1']['pass_'] else 'VOID'}")
    # ---------------- T1
    R["T1"] = {}
    for zmax in (0.10, 0.15):
        Ml = mlim(zmax); gl = np.where(L["zg"] <= zmax)[0]
        V = measure(mask=absm <= Ml, groups=gl)
        out = dict(z_max=zmax, M_lim=Ml)
        if not V:
            out.update(word="NO-DATA", n=0)
        else:
            ok = V["zc"] <= zmax
            f = model_S(V, a0, rows=ok)
            out.update(n=f["n"])
            if f["n"] < 500:
                out["word"] = "NO-DATA"
            else:
                same = np.isin(BASE["i"], V["i"][f["sel"]])
                fr = model_S(BASE, a0, rows=same)
                s, se = f["s"], f["se"]; sref = fr["s"]
                w = ("SURVIVES-VL" if (f["z"] >= 5 and s > 0) else "ABSORBED-VL" if s + 2 * se < 0.5 * sref else
                     "UNDERPOWERED-CONSISTENT" if abs(s - sref) <= 2 * se else "WEAKENED-VL")
                out.update(word=w, s=s, se=se, z=f["z"], s_ref=sref, se_ref=fr["se"], z_ref=fr["z"], n_ref=fr["n"],
                           zc_coef=f["b"][7], zc_z=f["b"][7] / f["bse"][7], logN_coef=f["b"][4])
        R["T1"][f"z_max_{zmax:.2f}"] = out
        if "s" in out:
            P(f"T1 volume limit z <= {zmax:.2f} (M_r <= {Ml:.2f}): n {out['n']}; s_q {out['s']:+.4f} SE {out['se']:.4f} z {out['z']:+.2f}; "
              f"same groups flux-limited s_ref {out['s_ref']:+.4f} (z {out['z_ref']:+.2f}, n {out['n_ref']}); zc coef {out['zc_coef']:+.4f} "
              f"(z {out['zc_z']:+.1f}) -> {out['word']}")
        else:
            P(f"T1 volume limit z <= {zmax:.2f} (M_r <= {Ml:.2f}): n {out['n']} -> {out['word']}")
    # ---------------- T2
    zq_ = np.quantile(BASE["zc"][sel0], [0.25, 0.5, 0.75]); qb = np.digitize(BASE["zc"], zq_)
    sk, sek, zmed = [], [], []
    for q in range(4):
        f = model_S(BASE, a0, zref=sel0, quartile=(qb == q))
        sk.append(f["s"]); sek.append(f["se"]); zmed.append(float(np.median(BASE["zc"][sel0 & (qb == q)])))
    sk, sek, zmed = np.array(sk), np.array(sek), np.array(zmed)
    w_ = 1 / sek ** 2; xm = np.sum(w_ * zmed) / np.sum(w_)
    slope = np.sum(w_ * (zmed - xm) * sk) / np.sum(w_ * (zmed - xm) ** 2); slope_se = 1 / np.sqrt(np.sum(w_ * (zmed - xm) ** 2))
    imx, imn = int(np.argmax(sk)), int(np.argmin(sk))
    stable = bool(np.all(sk > 0) and np.all(sk / sek >= 3) and (sk[imx] - sk[imn]) <= 3 * np.hypot(sek[imx], sek[imn]))
    w2a = "Z-STABLE" if stable else ("Z-TREND" if abs(slope / slope_se) >= 3 else "MIXED")
    zz = zs_(BASE["zc"], BASE["zc"][sel0])
    f2b = model_S(BASE, a0, extra=[zz ** 2, zz ** 3])
    R["T2"] = dict(a=dict(word=w2a, s=sk.tolist(), se=sek.tolist(), z_median=zmed.tolist(), trend=float(slope), trend_z=float(slope / slope_se)),
                   b=dict(word=word3(f2b["z"], f2b["s"]), s=f2b["s"], se=f2b["se"], z=f2b["z"], n=f2b["n"]))
    P("T2a redshift quartiles (median z: s_q, z): " + "; ".join(f"{zm:.3f}: {s:+.4f} ({s/e:+.1f})" for zm, s, e in zip(zmed, sk, sek)) +
      f"; trend {slope:+.3f} per unit z (z {slope/slope_se:+.2f}) -> {w2a}")
    P(f"T2b Model S + zc^2 + zc^3: s_q {f2b['s']:+.4f} SE {f2b['se']:.4f} z {f2b['z']:+.2f} -> {R['T2']['b']['word']}")
    # ---------------- T3
    fa = model_S(BASE, a0, extra=[BASE["comp"]])
    fb = model_S(BASE, a0, Mkey="Mcorr")
    hi = BASE["comp"] >= 0.9
    fc = model_S(BASE, a0, rows=hi)
    fd = model_S(BASE, a0, Mkey="Mfill")
    wc = ("NO-DATA" if fc["n"] < 1000 else "SURVIVES" if (fc["z"] >= 5 and fc["s"] > 0) else
          "ABSORBED" if fc["s"] + 2 * fc["se"] < 0.5 * sS else "UNDERPOWERED-CONSISTENT" if abs(fc["s"] - sS) <= 2 * fc["se"] else "WEAKENED")
    surv = all(f["z"] >= 5 and f["s"] > 0 for f in (fa, fb, fd)) and wc != "ABSORBED"
    absb = any(f["z"] < 2 for f in (fa, fb, fd)) or wc == "ABSORBED"
    w3 = "SURVIVES-COMPLETENESS" if surv else ("ABSORBED-BY-COMPLETENESS" if absb else "PARTIAL")
    rho_c = spearmanr(BASE["sq"][sel0], BASE["comp"][sel0])
    R["T3"] = dict(word=w3, a=dict(s=fa["s"], se=fa["se"], z=fa["z"], n=fa["n"], c_coef=fa["b"][-2], c_z=fa["b"][-2] / fa["bse"][-2]),
                   b=dict(s=fb["s"], se=fb["se"], z=fb["z"], n=fb["n"]), c=dict(word=wc, s=fc["s"], se=fc["se"], z=fc["z"], n=fc["n"]),
                   d=dict(s=fd["s"], se=fd["se"], z=fd["z"], n=fd["n"]), spearman_sq_c=float(rho_c[0]))
    P(f"T3 completeness: (a) + z(c): s_q {fa['s']:+.4f} z {fa['z']:+.2f} (c coef {fa['b'][-2]:+.4f}, z {fa['b'][-2]/fa['bse'][-2]:+.1f}); "
      f"(b) M/c: {fb['s']:+.4f} z {fb['z']:+.2f} n {fb['n']}; (c) c >= 0.9: {fc['s']:+.4f} z {fc['z']:+.2f} n {fc['n']} [{wc}]; "
      f"(d) + lost rows of the modal group: {fd['s']:+.4f} z {fd['z']:+.2f} n {fd['n']}; Spearman(s_q, c) {rho_c[0]:+.3f} -> {w3}")
    # ---------------- T5, T6
    f5 = model_S(BASE, a0, sqkey="sqc"); f6 = model_S(BASE, a0, sqkey="sqf")
    R["T5"] = dict(word=word3(f5["z"], f5["s"], "COLOUR-ROBUST", "FLAG-DEPENDENT"), s=f5["s"], se=f5["se"], z=f5["z"], n=f5["n"])
    R["T6"] = dict(word=word3(f6["z"], f6["s"], "FINDER-FREE-ROBUST", "FINDER-DEPENDENT"), s=f6["s"], se=f6["se"], z=f6["z"], n=f6["n"])
    P(f"T5 colour-defined quiescence: s {f5['s']:+.4f} SE {f5['se']:.4f} z {f5['z']:+.2f} n {f5['n']} -> {R['T5']['word']}")
    P(f"T6 satellites without IS_SAT: s {f6['s']:+.4f} SE {f6['se']:.4f} z {f6['z']:+.2f} n {f6['n']} -> {R['T6']['word']}")
    # ---------------- T4a / T4c
    sq_all = np.full(NG, np.nan); sq_all[BASE["i"]] = BASE["sq"]
    mu, sdv = np.mean(BASE["sq"][sel0]), np.std(BASE["sq"][sel0])
    zsq_all = np.where(np.isfinite(sq_all), (sq_all - mu) / sdv, 0.0)

    def null_run(rng, plant):
        rows = []
        for i, (idw, vw, angw, kp0) in MEM.items():
            sd = 10 ** 0.25 * sig_law(np.sum(wms[idw]), a0) * (10 ** (PLANT * zsq_all[i]) if plant else 1.0)
            v = trunc_normal(rng, sd, len(idw)); kp = clip3(v)
            if kp.sum() < 5: continue
            j = np.searchsorted(BASE["i"], i)
            r = stats(i, idw[kp], v[kp], len(idw), BASE["zc"][j], angw[kp])
            if r is not None: rows.append(r)
        A = {k_: np.array([r[k_] for r in rows]) for k_ in rows[0]}
        return model_S(A, a0)

    rng = np.random.default_rng(SEED + 40)
    n4 = [null_run(rng, False) for _ in range(20)]
    s4 = np.array([f["s"] for f in n4]); z4 = np.array([f["z"] for f in n4])
    w4a = "PIPELINE-CLEAN" if abs(s4.mean()) <= 0.10 * sS else ("PIPELINE-ARTEFACT" if s4.mean() >= 0.5 * sS else "PIPELINE-PARTIAL")
    R["T4a"] = dict(word=w4a, mean_s=float(s4.mean()), sd_s=float(s4.std(ddof=1)), max_abs_z=float(np.abs(z4).max()), n=int(np.mean([f["n"] for f in n4])),
                    mean_zc_coef=float(np.mean([f["b"][7] for f in n4])), mean_logN_coef=float(np.mean([f["b"][4] for f in n4])),
                    mean_N_coef=float(np.mean([f["b"][3] for f in n4])))
    P(f"T4a pipeline null (20 realisations): mean s_q {s4.mean():+.5f} (SD {s4.std(ddof=1):.5f}, max |z| {np.abs(z4).max():.2f}, n ~{R['T4a']['n']}); "
      f"null zc coef {R['T4a']['mean_zc_coef']:+.4f}, logN coef {R['T4a']['mean_logN_coef']:+.4f}, N coef {R['T4a']['mean_N_coef']:+.5f} "
      f"(real: zc {S0['b'][7]:+.4f}, logN {S0['b'][4]:+.4f}, N {S0['b'][3]:+.5f}) -> {w4a}")
    rng = np.random.default_rng(SEED + 41)
    n4c = [null_run(rng, True) for _ in range(5)]
    s4c = np.array([f["s"] for f in n4c]); frac = float(s4c.mean() / PLANT)
    R["T4c"] = dict(word="RECOVERS" if 0.7 <= frac <= 1.3 else "PARTIAL-RECOVERY", mean_s=float(s4c.mean()), recovery=frac)
    P(f"T4c planted +0.0570: recovered {s4c.mean():+.4f} (fraction {frac:.2f}) -> {R['T4c']['word']}")
    # ---------------- T4b
    R["T4b"] = {}
    for k_, zp in enumerate((0.08, 0.06)):
        o = t4b(a0, zp, False, seed_off=k_)
        if "mean_s" in o:
            o["word"] = ("FLUX-LIMIT-CLEAN" if o["mean_s"] <= 0.2 * sS else "FLUX-LIMIT-ARTEFACT" if o["mean_s"] >= 0.5 * sS else "FLUX-LIMIT-PARTIAL")
            P(f"T4b flux-limit null (parents z <= {zp:.2f}, M_r <= {o['M_par']:.2f}): parents {o['n_parents']}, mock rows ~{o['n_rows']} "
              f"{o['rows_by_z']}; mean s_q {o['mean_s']:+.4f} (SD {o['sd_s']:.4f}; one-run SE {o['first_se']:.4f}); "
              f"mock zc coef {o['mean_zc_coef']:+.4f}, logN coef {o['mean_logN_coef']:+.4f} -> {o['word']}")
        else:
            P(f"T4b flux-limit null (parents z <= {zp:.2f}): parents {o['n_parents']}, rows {o.get('n_rows', 0)} -> {o['word']}")
        R["T4b"][f"z_par_{zp:.2f}"] = o
    # ---------------- T7
    isq = qu > 0.5; ds = {}
    for eps in (20.0, 40.0, 80.0):
        vals = []
        for rr_ in range(5):
            rng = np.random.default_rng(SEED + 700 + int(eps) + rr_)
            zn = zs + np.where(isq, rng.normal(0, eps, len(zs)), 0.0) * (1 + zs) / C
            vals.append(model_S(measure(z_use=zn), a0)["s"])
        ds[eps] = float(np.mean(vals) - sS)
    ee = np.array(list(ds)); dd = np.array([ds[x] for x in ee]); k7 = float(np.sum(dd * ee ** 2) / np.sum(ee ** 4))
    eps_star = float(np.sqrt(sS / k7)) if k7 > 0 else None
    w7 = "Z-ERROR-NEGLIGIBLE" if (k7 <= 0 or eps_star >= 50) else "Z-ERROR-POSSIBLE"
    R["T7"] = dict(word=w7, delta_s={str(int(k)): v for k, v in ds.items()}, k=k7, eps_star=eps_star)
    P(f"T7 quiescent-only redshift noise: change of s_q at 20/40/80 km/s {ds[20.0]:+.5f} / {ds[40.0]:+.5f} / {ds[80.0]:+.5f}; "
      f"k {k7:+.3e}; eps* {('%.0f km/s' % eps_star) if eps_star else 'none (noise does not raise s)'} -> {w7}")
    # ---------------- T8
    mt = sel0 & np.isfinite(BASE["Mgas"]); un = sel0 & ~np.isfinite(BASE["Mgas"])
    T8 = dict(n_matched=int(mt.sum()), n_kept=int(sel0.sum()))
    if mt.sum() < 100:
        T8["word_G1"] = T8["word_G2"] = "NO-DATA"
    else:
        r = S0["r"]; lMk = np.log10(BASE["Map"]); lN = np.log10(BASE["N"])
        F = np.column_stack([zs_(lMk, lMk[sel0]), zs_(lN, lN[sel0]), zs_(BASE["zc"], BASE["zc"][sel0])])
        Tu = cKDTree(F[un]); _, nn = Tu.query(F[mt], k=5)
        rm = r[mt]; rc = r[un][nn].mean(1); dlt = rm - rc
        rbt = np.random.default_rng(SEED + 8); bs = [np.mean(dlt[rbt.integers(0, len(dlt), len(dlt))]) for _ in range(1000)]
        D, Dse = float(dlt.mean()), float(np.std(bs))
        g1 = ("XRAY-REPRESENTATIVE" if (abs(D) < 0.03 and abs(D) < 2 * Dse) else "XRAY-HOTTER" if (D >= 0.03 and D >= 2 * Dse) else
              "XRAY-COLDER" if (D <= -0.03 and D <= -2 * Dse) else "MIXED")
        rg = np.log10(BASE["sig"][mt]) - np.log10(sig_law(BASE["Map"][mt] + BASE["Mgas"][mt], a0)) - BASE["bias"][mt]
        bm = [np.median(rg[rbt.integers(0, len(rg), len(rg))]) for _ in range(1000)]
        med = float(np.median(rg)); g2 = "GAS-CLOSES-MATCHED" if abs(med) <= 0.05 else ("GAS-SHORT" if med > 0.05 else "GAS-OVERSHOOTS")
        ratio = BASE["Mgas"][mt] / BASE["Map"][mt]; rho = spearmanr(ratio, BASE["sq"][mt])
        # what the unmatched groups would need: mean stars-only residual converted to a baryon factor
        need_un = float(10 ** (4 * np.mean(r[un]))); need_mt = float(10 ** (4 * np.mean(rm)))
        T8.update(word_G1=g1, delta_r=D, delta_r_se=Dse, mean_r_matched=float(rm.mean()), mean_r_controls=float(rc.mean()),
                  word_G2=g2, median_r_gas=med, r_gas_ci=[float(np.percentile(bm, 2.5)), float(np.percentile(bm, 97.5))], mean_r_gas=float(rg.mean()),
                  median_ratio=float(np.median(ratio)), spearman_ratio_sq=float(rho[0]), spearman_p=float(rho[1]),
                  matched_fraction=float(mt.sum() / sel0.sum()), median_lM_matched=float(np.median(lMk[mt])), median_lM_unmatched=float(np.median(lMk[un])),
                  median_N_matched=float(np.median(BASE["N"][mt])), median_N_unmatched=float(np.median(BASE["N"][un])),
                  baryon_factor_needed_unmatched=need_un, baryon_factor_needed_matched=need_mt)
        P(f"T8 hot gas: matched {mt.sum()} of {sel0.sum()} kept ({100*mt.sum()/sel0.sum():.1f} %); median M_gas/M_ap {np.median(ratio):.2f}; "
          f"matched median log M_ap {np.median(lMk[mt]):.2f}, N {np.median(BASE['N'][mt]):.0f} vs unmatched {np.median(lMk[un]):.2f}, N {np.median(BASE['N'][un]):.0f}")
        P(f"   G1 matched vs 5 twins each: Delta r {D:+.4f} +- {Dse:.4f} (matched {rm.mean():+.3f}, twins {rc.mean():+.3f}) -> {g1}")
        P(f"   G2 stars + gas in the law, matched groups: median r {med:+.3f} [{np.percentile(bm,2.5):+.3f}, {np.percentile(bm,97.5):+.3f}], mean {rg.mean():+.3f} -> {g2}")
        P(f"   G3 Spearman(M_gas/M_ap, s_q) {rho[0]:+.3f} (p {rho[1]:.2g}); baryon factor the stars-only residual asks for: "
          f"matched x{need_mt:.1f}, unmatched x{need_un:.1f} (10^(4 mean r))")
    R["T8"] = T8
    # ---------------- lane word
    t1w = [R["T1"][k]["word"] for k in R["T1"]]
    t4bw = [R["T4b"][k]["word"] for k in R["T4b"]]
    art = ("ABSORBED-VL" in t1w or R["T2"]["b"]["word"] == "ABSORBED" or w3 == "ABSORBED-BY-COMPLETENESS" or w4a == "PIPELINE-ARTEFACT"
           or "FLUX-LIMIT-ARTEFACT" in t4bw or R["T5"]["word"] == "FLAG-DEPENDENT" or R["T6"]["word"] == "FINDER-DEPENDENT")
    surv_all = (rep and "SURVIVES-VL" in t1w and not any(w in t1w for w in ("ABSORBED-VL", "WEAKENED-VL")) and R["T2"]["b"]["word"] == "SURVIVES"
                and w3 == "SURVIVES-COMPLETENESS" and w4a == "PIPELINE-CLEAN" and all(w in ("FLUX-LIMIT-CLEAN", "NO-DATA") for w in t4bw)
                and R["T5"]["word"] == "COLOUR-ROBUST" and R["T6"]["word"] == "FINDER-FREE-ROBUST")
    lane = "NOT-REPRODUCED" if not rep else ("ARTEFACT-FOUND" if art else "SURVIVES-AUDIT" if surv_all else "PARTLY-ARTEFACT")
    if not R["K1"]["pass_"]: lane = "VOID (K1)"
    R["word"] = lane
    P(f"LANE WORD ({foot}) slope: {lane}; gas: {T8.get('word_G1')} / {T8.get('word_G2')}")
    RES["footings"][foot] = R

P(f"\nLANE: {' / '.join(RES['footings'][f]['word'] for f in FOOT)} (canonical / alt)")
P(f"runtime {time.time()-t0:.0f} s")
P("Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
json.dump(clean(RES), open(os.path.join(HERE, "dga1_results.json"), "w"), indent=1)
open(os.path.join(HERE, "dga1_results.out"), "w").write("\n".join(LOG) + "\n")
