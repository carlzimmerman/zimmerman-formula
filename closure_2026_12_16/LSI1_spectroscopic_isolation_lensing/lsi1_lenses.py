#!/usr/bin/env python3
"""LSI1 step 2 (FROZEN_CRITERIA.md section 2, committed alone first): the lens sets ISO1 (1-Mpc spectroscopic veto,
PRIMARY), ISO2 (2-Mpc veto, information) and PHOTO (Li et al.'s reverse experiment: the same veto on redshifts given
KiDS-like errors), and the neighbour recounts the form B model needs, made with ISO1's counting code (iso1_nb.py,
executed from its own source up to its known-answer block, exactly as HFG1 does).
No shear is read here.
  nice -n 17 python3 -I -B lsi1_lenses.py
    -> lsi1_lenses.npz (union of the three sets, with masks), lsi1_lenses.out / .json
    -> real_research/data/lensing_rar/lsi1/lsi1_nb_{ISO1,ISO2}.npz (same keys as sls1_nb.npz)
Departure D2 (DEPARTURES.md): a lens must match a KiDS bright-sample pool galaxy within 1 arcsec, because the model's
neighbour counting code excludes the lens itself by its catalogue index and types it by KiDS u - r. Unmatched lenses
are dropped and counted.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a
particle. Adopts nothing; changes no gate word."""
import contextlib, hashlib, io, json, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar"); NBDIR = os.path.join(DATA, "lsi1")
ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection")
GRP = os.path.join(REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits")
GRP_SHA = "fa209a94993c9500ef04960b367ec55dcc799e9a3d0ac00bf2af762add39368b"
SEED = 20261216; C_KMS = 299792.458; DV = 1000.0; GUARD = 0.80; MATCH_ARCSEC = 1.0
EDG = (8.5, 11.0)
T0 = time.time(); OUT = []; RES = dict(lane="LSI1", stage="lens sets", checks={}, counts={})
def P(s=""):
    s = f"[{time.time() - T0:6.0f} s] {s}"; print(s, flush=True); OUT.append(s)
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, "lsi1_lenses.json"), "w"), indent=1,
              default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
    open(os.path.join(HERE, "lsi1_lenses.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)

sha = hashlib.sha256(open(GRP, "rb").read()).hexdigest(); RES["checks"]["desi_sha256"] = dict(value=sha, pass_=sha == GRP_SHA)
P(f"DESI DR1 BGS groups sha256 {sha[:16]}... -> {'PASS' if sha == GRP_SHA else 'FAIL'}")
if sha != GRP_SHA: finish(1)

# ---------------- ISO1's counting code (iso1_nb.py up to its known-answer block, as HFG1 executes it)
NBF = os.path.join(ISOD, "iso1_nb.py"); src = open(NBF).read(); cut = src.index("# ---------------- (b) known answer: host-free set")
NB = {"__file__": os.path.join(HERE, "_iso1_nb_exec.py"), "__name__": "iso1_nb_lib"}; _a = sys.argv; sys.argv = [NBF]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], NBF, "exec"), NB)
sys.argv = _a
P(f"ISO1 counting code loaded; its flag check reproduces lr_lenses.npz: {NB['RES']['checks']['flag']['reproduces_lr_lenses']}")
ra_, dec_, ur_, ip = NB["ra_"], NB["dec_"], NB["ur_"], NB["ip"]

# ---------------- DESI rows
d = fits.open(GRP, memmap=True)[1].data
ra = np.asarray(d["RA"], float); de = np.asarray(d["DEC"], float); z = np.asarray(d["Z"], float)
zaf = np.asarray(d["Z_ASSIGNED_FLAG"]).astype(int); lm = np.asarray(d["LOGMSTAR"], float); rmag = np.asarray(d["APP_MAG_R"], float)
sat = np.asarray(d["IS_SAT"]).astype(bool); tid = np.asarray(d["TARGETID"]).astype(np.int64)
N = len(z); P(f"DESI rows {N:,}")
cell = lambda a, b: np.floor(a / 0.5).astype(np.int64) * 1000 + np.floor((b + 90) / 0.5).astype(np.int64)
foot = np.unique(cell(ra_, dec_)); infoot = np.isin(cell(ra, de), foot)
zz = np.linspace(0, 1.2, 4801); Ez = np.sqrt(0.3 * (1 + zz) ** 3 + 0.7)
chiz = np.concatenate([[0], np.cumsum(0.5 * (1 / Ez[1:] + 1 / Ez[:-1]) * np.diff(zz))]) * C_KMS / 70.0
dA = lambda zv: np.interp(np.maximum(zv, 0.01), zz, chiz) / (1 + np.maximum(zv, 0.01))   # D4: noisy PHOTO z <= 0 clipped
def uv(a, b):
    a, b = np.radians(a), np.radians(b); return np.c_[np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)]
X = uv(ra, de); hasm = np.isfinite(lm); TREE = cKDTree(X)
cand = (~sat) & (zaf == 0) & (z >= 0.05) & (z <= 0.50) & (rmag <= 18.75) & hasm & infoot
P(f"lens candidates (centrals, reliable z, 0.05-0.50, r <= 18.75, in KiDS footprint): {int(cand.sum()):,}")

def veto(zuse, Rv):
    """True where no catalogue row (any Z_ASSIGNED_FLAG) above half the lens mass lies within Rv Mpc projected and 1000 km/s."""
    L = np.where(cand)[0]; ok = np.ones(len(L), bool); DAl = dA(zuse[L])
    for i0 in range(0, len(L), 2000):
        sl = slice(i0, min(i0 + 2000, len(L))); Li = L[sl]
        lists = TREE.query_ball_point(X[Li], r=2 * np.sin(Rv / DAl[sl] / 2))
        for k, (i, js) in enumerate(zip(Li, lists)):
            if len(js) < 2: continue
            j = np.asarray(js); j = j[j != i]
            dv = np.abs(C_KMS * (zuse[j] - zuse[i]) / (1 + zuse[i]))
            if np.any((dv < DV) & hasm[j] & (lm[j] > lm[i] + np.log10(0.5))): ok[i0 + k] = False
    out = np.zeros(N, bool); out[L[ok]] = True; return out
def guard():
    L = np.where(cand)[0]; ok = np.ones(len(L), bool); DAl = dA(z[L])
    lists = TREE.query_ball_point(X[L], r=2 * np.sin(1.0 / DAl / 2))
    for k, (i, js) in enumerate(zip(L, lists)):
        j = np.asarray(js); j = j[j != i]
        if j.size == 0: continue
        j = j[np.abs(C_KMS * (z[j] - z[i]) / (1 + z[i])) < DV]
        if j.size and (zaf[j] == 0).mean() < GUARD: ok[k] = False
    out = np.zeros(N, bool); out[L[ok]] = True; return out
G_OK = guard(); P(f"completeness guard (>= 80% reliable z within 1 Mpc, 1000 km/s): drops {int((cand & ~G_OK).sum()):,}")
V1 = veto(z, 1.0); P(f"1-Mpc veto passes {int(V1.sum()):,}")
V2 = veto(z, 2.0); P(f"2-Mpc veto passes {int(V2.sum()):,}")
rng = np.random.default_rng(SEED); zp = z + 0.018 * (1 + z) * rng.standard_normal(N)
VP = veto(zp, 1.0); P(f"PHOTO twin (sigma_z 0.018 (1+z), seed {SEED}): 1-Mpc veto passes {int(VP.sum()):,}")
inm = (lm >= EDG[0]) & (lm < EDG[1])

# ---------------- D2: match to the KiDS bright pool (1 arcsec)
XK = uv(ra_[ip], dec_[ip]); TK = cKDTree(XK)
anyset = cand & G_OK & inm & (V1 | V2 | VP); A = np.where(anyset)[0]
dd, jj = TK.query(X[A], k=1); sep = 2 * np.degrees(np.arcsin(dd / 2)) * 3600
mt = (sep <= MATCH_ARCSEC) & np.isfinite(ur_[ip][np.minimum(jj, len(ip) - 1)])
P(f"KiDS bright pool match within {MATCH_ARCSEC} arcsec (D2): {int(mt.sum()):,} of {len(A):,}")
U = A[mt]; catl = ip[jj[mt]]
dup = len(np.unique(catl)) != len(catl); RES["checks"]["unique_match"] = dict(pass_=not dup)
if dup:                                                    # keep the first DESI row per KiDS object (sorted by index)
    _, first = np.unique(catl, return_index=True); keep = np.sort(first); U = U[keep]; catl = catl[keep]
    P(f"  duplicate KiDS matches resolved: {len(U):,} kept")
zl = z[U]; chil = NB["DC_iso"](zl); lmL = lm[U]; MgL = NB["mgal_of"](lmL); urL = ur_[catl]; typL = np.where(urL > 2.0, 1, 0)
M = {"ISO1": V1[U], "ISO2": V2[U], "PHOTO": VP[U]}
for k, m in M.items():
    RES["counts"][k] = dict(before_match=int((cand & G_OK & inm & {"ISO1": V1, "ISO2": V2, "PHOTO": VP}[k]).sum()), lenses=int(m.sum()),
                            early_frac=float(typL[m].mean()), z_median=float(np.median(zl[m])), logM_median=float(np.median(lmL[m])))
    P(f"  {k}: {int(m.sum()):,} lenses (8.5 <= log M* < 11.0, matched); early fraction {typL[m].mean():.2f}; median z {np.median(zl[m]):.3f}; median log M* {np.median(lmL[m]):.2f}")
both = M["ISO1"] & M["PHOTO"]; RES["counts"]["PHOTO_fail_spec_veto"] = float(1 - both.sum() / max(M["PHOTO"].sum(), 1))
P(f"  PHOTO lenses failing the spectroscopic 1-Mpc veto: {100 * RES['counts']['PHOTO_fail_spec_veto']:.1f}% (Li et al.: about 3 in 4 before footprint cuts)")
k1 = int(M["ISO1"].sum()) >= 5000; RES["checks"]["K1_count_prestage"] = dict(n=int(M["ISO1"].sum()), pass_=k1)
P(f"K1 (pre-stage count, >= 5,000 ISO1 lenses): {'PASS' if k1 else 'FAIL'}")
np.savez(os.path.join(HERE, "lsi1_lenses.npz"), ra=ra[U], dec=de[U], z=zl, chi=chil, logM=lmL, Mgal=MgL, typ=typL, ur=urL, catl=catl,
         targetid=tid[U], **{f"m_{k}": v for k, v in M.items()})
P(f"wrote lsi1_lenses.npz ({len(U):,} lenses in the union)")

def lsi_patches(r, d, npatch=50):
    """D4: KSY1 / agentK patches need lenses north and south of dec -15; every DESI lens here is north, so the same RA
    quantile rule is applied to the one region (50 patches). Identical to the original when both regions are present."""
    if (d < -15).any() and (d >= -15).any(): return NB["assign_patches"](r, d)
    q = np.quantile(r, np.linspace(0, 1, npatch + 1)); q[0] -= 1e-6; q[-1] += 1e-6
    return np.clip(np.searchsorted(q, r, side="right") - 1, 0, npatch - 1)
# ---------------- neighbour recounts (ISO1's count(), the lens set the only parameter)
os.makedirs(NBDIR, exist_ok=True); NB0 = np.load(os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_nb.npz"))
for k in ("ISO1", "ISO2"):
    idx = np.where(M[k])[0]
    Lset = dict(z=zl[idx], chi=chil[idx], typ=typL[idx], Mgal=MgL[idx], patch=lsi_patches(ra[U][idx], de[U][idx]), catl=catl[idx], ur=urL[idx])
    o, s_, n_ = NB["count"](Lset)
    np.savez_compressed(os.path.join(NBDIR, f"lsi1_nb_{k}.npz"), I=idx, zb=NB0["zb"], mlim=NB0["mlim"], **o)
    exb = float((o["ex230"].astype(np.float64).sum((0, 1)) * 10 ** (o["ME"][:-1] + 0.05)).sum()) / len(idx)
    RES["counts"][f"nb_{k}"] = dict(excess_Mb_per_lens_W230=exb, summary=s_)
    P(f"  recount {k}: excess M_b per lens (W 230) {exb:.3e} Msun -> lsi1_nb_{k}.npz")
P("done. No shear read.")
finish(0)
