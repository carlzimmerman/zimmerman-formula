#!/usr/bin/env python3
"""RAW11 staging (FROZEN_CRITERIA.md section 1 and controls K-repro, K-plant, K-mutant, K-rot): one pass over a raw KiDS
shear catalogue around the 181,477 W10 lenses and one uniform random per binned lens. Per position and per staged
variant, sums in B21's 15 R bins: WGt = sum w_ls e_t Sigma_crit, WGx (cross), WW = sum w_ls, NN (pairs).
Staged variants (24 graded, true angular geometry; + 1 in KSY1's flat-metric geometry for K-repro): lens z A = ANNz2: dz {0.1, 0.2, 0.3} x Sigma_crit {point, pdf} x additive {none, tile} (12);
lens z ANNz2 +- 0.01 (1 + z) (P, M) at (0.2, point, none) (D5: LePhare's REDSHIFT equals ANNz2). Controls on the lens rows of (A, 0.2, point, none): rotated ellipticities (RGt), rotated + planted
CENTRAL-M per footing (PG*), rotated + mutant (MG*), noise-free planted sums (XG*).
Prints controls and counts only, never an ESD.
  nice -n 17 python3 -I -B raw11_stage.py --cat <plain .fits> --label K1000|LEGACY
     -> raw/raw11_stage_<label>.npz, raw11_stage_<label>.out / .json
Checkpoint every 60,000 positions; SIGTERM saves and exits (rerun resumes).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import argparse, os, sys, time, signal, json
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

ap = argparse.ArgumentParser(); ap.add_argument("--cat", required=True); ap.add_argument("--label", required=True, choices=("K1000", "LEGACY"))
ap.add_argument("--part", default="0/1", help="worker i/n: positions with index % n == i")
ap.add_argument("--limit", type=int, default=0, help="test only: stop after this many positions (no outputs kept)")
a = ap.parse_args()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
D = os.path.join(REPO, "real_research", "data", "lensing_rar"); RAW = os.path.join(HERE, "raw")
PI, PN = (int(x) for x in a.part.split("/")); SUF = "" if PN == 1 else f"_part{PI}of{PN}"
OUTF = os.path.join(RAW, f"raw11_stage_{a.label}{SUF}.npz"); CKPT = os.path.join(RAW, f"raw11_stage_{a.label}{SUF}_ckpt.npz")
c = 2.998e8; G = 6.674e-11; Msun = 1.989e30; Mpc = 3.0857e22; H0 = 70 * 1e3 / Mpc
KG2SUN = (3.0857e16) ** 2 / Msun
T0 = time.time(); LOG = []; RES = dict(lane="RAW11", stage=a.label, checks={}, counts={})
def say(s):
    s = f"[{time.time() - T0:7.1f} s] {s}"; print(s, flush=True); LOG.append(s)
def DC(z, n=2048):                     # agentK / KSY1 verbatim (used for the reproduced variant only)
    zz = np.linspace(0, np.max(z), n); E = np.sqrt(0.3 * (1 + zz) ** 3 + 0.7)
    chi = np.concatenate([[0], np.cumsum(0.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(zz))]) * (c / H0) / Mpc
    return np.interp(z, zz, chi)
ZT = np.linspace(0, 8.0, 160001); _E = np.sqrt(0.3 * (1 + ZT) ** 3 + 0.7)
CT = np.concatenate([[0], np.cumsum(0.5 * (1 / _E[1:] + 1 / _E[:-1]) * np.diff(ZT))]) * (c / H0) / Mpc
def DCt(z): return np.interp(z, ZT, CT)          # fixed fine table (every other variant)
def patch_edges(ra, dec, npatch):      # KSY1's scheme (RA-quantile strips per hemisphere)
    south = dec < -15.0; ra_u = np.where(south, (ra + 180.0) % 360.0, ra); patch = np.zeros(len(ra), dtype=np.int64); off = 0; Q = []
    for m in (~south, south):
        npr = npatch // 2
        q = np.quantile(ra_u[m], np.linspace(0, 1, npr + 1)); q[0] -= 1e-6; q[-1] += 1e-6
        patch[m] = off + np.clip(np.searchsorted(q, ra_u[m], side='right') - 1, 0, npr - 1); Q.append(q); off += npr
    return patch, Q
def apply_edges(ra, dec, Q, npatch):
    south = dec < -15.0; ra_u = np.where(south, (ra + 180.0) % 360.0, ra); patch = np.zeros(len(ra), dtype=np.int64); off = 0
    for m, q in zip((~south, south), Q):
        npr = npatch // 2; patch[m] = off + np.clip(np.searchsorted(q, ra_u[m], side='right') - 1, 0, npr - 1); off += npr
    return patch
def unitvec(ra, dec):
    r, d = np.radians(ra), np.radians(dec); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]

# ---------------- lenses, bins, LePhare match
ln = np.load(os.path.join(D, "lr_lenses.npz")); NL = len(ln["z"])
lra, ldec = np.asarray(ln["ra"], "f8"), np.asarray(ln["dec"], "f8"); zA = np.asarray(ln["z"], "f8"); chiA = np.asarray(ln["chi"], "f8")
EDG = [8.5, 10.3, 10.6, 10.8, 11.0]; lbin = np.full(NL, -1, np.int64)
for i in range(4): lbin[(ln["logM"] >= EDG[i]) & (ln["logM"] < EDG[i + 1])] = i
lp = fits.open(os.path.join(D, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True)[1].data
pra, pdec, pz = np.asarray(lp["RAJ2000"], "f8"), np.asarray(lp["DECJ2000"], "f8"), np.asarray(lp["REDSHIFT"], "f8")
dd, jj = cKDTree(unitvec(pra, pdec)).query(unitvec(lra, ldec))
sep = 2 * np.arcsin(np.clip(dd / 2, 0, 1)) * 206264.806
mt = (sep <= 0.5) & np.isfinite(pz[jj]) & (pz[jj] > 0)
zL = np.where(mt, pz[jj], zA)
zP = zA + 0.01 * (1 + zA); zM = zA - 0.01 * (1 + zA); chiP = DCt(zP); chiM = DCt(zM)      # D5: lens photo-z bias sweep
RES["counts"]["lephare_matched"] = int(mt.sum()); RES["counts"]["lephare_dz_median_abs"] = float(np.median(np.abs(zL[mt] - zA[mt]))); RES["counts"]["lephare_dz_max_abs"] = float(np.max(np.abs(zL[mt] - zA[mt])))
say(f"lenses {NL:,}; binned {int((lbin >= 0).sum()):,}; LePhare matched within 0.5 arcsec with z > 0: {int(mt.sum()):,} (median |z_L - z_A| {RES['counts']['lephare_dz_median_abs']:.4f}, max {RES['counts']['lephare_dz_max_abs']:.2e}); not a second photo-z (D5)")
# ---------------- randoms: one per binned lens, uniform in the lens bounding boxes, kept within 0.05 deg of a lens
rng = np.random.default_rng(20261209)
ltree = cKDTree(unitvec(lra, ldec)); chord = 2 * np.sin(np.radians(0.05) / 2)
south = ldec < -15.0; boxes = []
for m in (~south, south):
    ra_u = np.where(ldec[m] < -15.0, (lra[m] + 180.0) % 360.0, lra[m])
    boxes.append((ra_u.min(), ra_u.max(), ldec[m].min(), ldec[m].max(), bool(m is south), int(m.sum())))
NRb = [int((lbin == b).sum()) for b in range(4)]; NR = sum(NRb)
rra = np.empty(0); rdec = np.empty(0)
while len(rra) < NR:
    k = 400000; pick = rng.random(k) < boxes[0][5] / NL
    out_ra = np.empty(k); out_dec = np.empty(k)
    for bi, sel in ((0, pick), (1, ~pick)):
        r0, r1, d0, d1, is_s, _ = boxes[bi]; n = int(sel.sum())
        ru = rng.uniform(r0, r1, n); s0, s1 = np.sin(np.radians(d0)), np.sin(np.radians(d1)); de = np.degrees(np.arcsin(rng.uniform(s0, s1, n)))
        out_ra[sel] = ((ru - 180.0) % 360.0) if is_s else ru; out_dec[sel] = de
    keep = ltree.query_ball_point(unitvec(out_ra, out_dec), chord, return_length=True) > 0
    rra = np.concatenate([rra, out_ra[keep]]); rdec = np.concatenate([rdec, out_dec[keep]])
rra, rdec = rra[:NR], rdec[:NR]
rbin = np.concatenate([np.full(n, b) for b, n in enumerate(NRb)])
rsrc = np.concatenate([rng.choice(np.where(lbin == b)[0], n, replace=True) for b, n in enumerate(NRb)])
rzA, rchiA = zA[rsrc], chiA[rsrc]
say(f"randoms {NR:,} (per bin {NRb}), seed 20261209")
NPATCH = 200
patch, Q = patch_edges(lra, ldec, NPATCH); rpatch = apply_edges(rra, rdec, Q, NPATCH)
# positions: lenses then randoms
PRA = np.concatenate([lra, rra]); PDEC = np.concatenate([ldec, rdec]); NP_ = NL + NR
PZ = {"A": np.concatenate([zA, rzA]), "P": np.concatenate([zP, zP[rsrc]]), "M": np.concatenate([zM, zM[rsrc]])}
PCHI = {"A": np.concatenate([chiA, rchiA]), "P": np.concatenate([chiP, chiP[rsrc]]), "M": np.concatenate([chiM, chiM[rsrc]])}
PBIN = np.concatenate([lbin, rbin])
# ---------------- plant profiles (K-plant / K-mutant)
PL = np.load(os.path.join(RAW, "raw11_plant.npz")); RRp = PL["RR"]; lR = np.log(RRp)
def plant_fun(prof):                    # linear in log R (the model changes sign beyond 1.4 Mpc in bin 1), linear extrapolation in log R
    ly = np.asarray(prof, float)
    def f(R):
        x = np.log(R); y = np.interp(x, lR, ly)
        lo = x < lR[0]; hi = x > lR[-1]
        y[lo] = ly[0] + (x[lo] - lR[0]) * (ly[1] - ly[0]) / (lR[1] - lR[0]); y[hi] = ly[-1] + (x[hi] - lR[-1]) * (ly[-1] - ly[-2]) / (lR[-1] - lR[-2])
        return y
    return f
PF = {f: [plant_fun(PL[f][b]) for b in range(4)] for f in ("canonical", "alt")}
# ---------------- sources
h = fits.open(a.cat, memmap=True); s = h[1].data
raS = np.array(s["RAJ2000"], "f8"); decS = np.array(s["DECJ2000"], "f8")
e1 = np.array(s["e1"], "f8"); e2 = np.array(s["e2"], "f8"); w = np.array(s["weight"], "f8"); zB = np.array(s["Z_B"], "f8")
names = [cc.name for cc in h[1].columns]
if "Z_B_MIN" in names: sigz = np.clip(0.5 * (np.array(s["Z_B_MAX"], "f8") - np.array(s["Z_B_MIN"], "f8")), 1e-3, None); sigsrc = "Z_B_MAX - Z_B_MIN"
else: sigz = 0.05 * (1 + zB); sigsrc = "0.05 (1 + Z_B)"
_, tile = np.unique(np.asarray(s["THELI_NAME"]), return_inverse=True)
sw = np.bincount(tile, weights=w); m1 = np.bincount(tile, weights=w * e1) / np.where(sw > 0, sw, 1); m2 = np.bincount(tile, weights=w * e2) / np.where(sw > 0, sw, 1)
e1c, e2c = e1 - m1[tile], e2 - m2[tile]
alpha = np.random.default_rng(20261209).uniform(0, np.pi, len(raS))
er1 = e1 * np.cos(2 * alpha) - e2 * np.sin(2 * alpha); er2 = e1 * np.sin(2 * alpha) + e2 * np.cos(2 * alpha)
GHX, GHW = np.polynomial.hermite.hermgauss(5); GHX = GHX * np.sqrt(2); GHW = GHW / np.sqrt(np.pi)
RES["counts"].update(sources=int(len(raS)), tiles=int(tile.max() + 1), pdf_width=sigsrc)
say(f"sources {len(raS):,}; tiles {tile.max() + 1:,}; pdf width from {sigsrc}")
SRA, SDEC = np.radians(raS), np.radians(decS)
treeS = cKDTree(unitvec(raS, decS)); say("source tree built (unit vectors; true angles)")
# ---------------- accumulators
R_edges = np.logspace(np.log10(0.03), np.log10(3.0), 16)
VARS = [("A", dz, sc, ad) for dz in (0.1, 0.2, 0.3) for sc in ("pt", "pdf") for ad in ("none", "tile")] + [("P", 0.2, "pt", "none"), ("M", 0.2, "pt", "none"), ("A", 0.2, "pt", "ksy1")]
VREP = VARS.index(("A", 0.2, "pt", "ksy1"))       # KSY1's flat-metric query geometry, verbatim (K-repro; one-at-a-time move)
KEYS = ("WGt", "WGx", "WW", "NN")
CK = ("RGt", "PGc", "PGa", "MGc", "MGa", "XGc", "XGa")
if os.path.exists(CKPT) and not a.limit:
    ck = np.load(CKPT); ACC = ck["ACC"].copy(); CON = ck["CON"].copy(); start = int(ck["next"]); say(f"resumed at position {start:,}")
else:
    ACC = np.zeros((len(VARS), len(KEYS), NP_, 15), np.float64); CON = np.zeros((len(CK), NL, 15), np.float64); start = 0
def save_ckpt(nxt):
    np.savez(CKPT, next=nxt, ACC=ACC, CON=CON); say(f"checkpoint at position {nxt:,}")
STOP = {"flag": False}; signal.signal(signal.SIGTERM, lambda *x: STOP.__setitem__("flag", True))
K4 = 4 * np.pi * G / c ** 2 * Mpc
def binsum(k, wts): return np.bincount(k, weights=wts, minlength=15)[:15]
with np.errstate(divide="ignore", invalid="ignore"):
    gi = start; stop_at = (start + a.limit) if a.limit else NP_
    while gi < stop_at:
        if STOP["flag"]: save_ckpt(gi); say("SIGTERM: stopped; rerun to resume"); sys.exit(3)
        if gi % PN != PI:
            gi += 1
            if gi % 60000 == 0 and not a.limit: save_ckpt(gi)          # review R2: every worker checkpoints
            continue
        rl, dl = np.radians(PRA[gi]), np.radians(PDEC[gi])
        th = {zs: 3.0 * (1 + PZ[zs][gi]) / PCHI[zs][gi] for zs in ("A", "P", "M")}
        tq = max(th.values()) * 1.0001
        ii0 = np.array(treeS.query_ball_point(unitvec(PRA[gi:gi + 1], PDEC[gi:gi + 1])[0], 2 * np.sin(tq / 2)), dtype=np.int64)
        if ii0.size:
            dra_raw = SRA[ii0] - rl; dde = SDEC[ii0] - dl
            dflat = np.hypot(dra_raw, dde)                                   # KSY1's query metric (no cos dec, no RA wrap)
            draw = (dra_raw + np.pi) % (2 * np.pi) - np.pi                   # true tangent-plane offsets
            dra = draw * np.cos(dl); ang = np.hypot(dra, dde); phi = np.arctan2(dde, dra)
            c2, s2 = np.cos(2 * phi), np.sin(2 * phi)
            ET = {"none": -(e1[ii0] * c2 - e2[ii0] * s2), "tile": -(e1c[ii0] * c2 - e2c[ii0] * s2)}
            EX = {"none": e1[ii0] * s2 + e2[ii0] * c2, "tile": e1c[ii0] * s2 + e2c[ii0] * c2}
            zb = zB[ii0]; chis_t = DCt(zb)
            # ---- the KSY1 variant, verbatim geometry and arithmetic (dra without wrap, as KSY1)
            zl_, chil_ = PZ["A"][gi], PCHI["A"][gi]
            inq = dflat <= th["A"]
            if inq.sum() >= 5:
                cut = inq & (zb > zl_ + 0.2)
                if cut.sum() >= 5:
                    ic = ii0[cut]; dra_k = dra_raw[cut] * np.cos(dl); dde_k = dde[cut]
                    Rk = np.hypot(dra_k, dde_k) * chil_ / (1 + zl_); phk = np.arctan2(dde_k, dra_k)
                    etk = -(e1[ic] * np.cos(2 * phk) - e2[ic] * np.sin(2 * phk)); exk = e1[ic] * np.sin(2 * phk) + e2[ic] * np.cos(2 * phk)
                    chis = DC(zB[ic]); Dls = (chis - chil_) / (1 + zB[ic]); Ds = chis / (1 + zB[ic]); Dl = chil_ / (1 + zl_)
                    invk = np.clip(4 * np.pi * G / (c ** 2) * (Dl * Mpc) * (Dls / Ds), 0, None)
                    kq = np.digitize(Rk, R_edges) - 1; okk = (kq >= 0) & (kq < 15) & (invk > 0); kk = kq[okk]
                    wwk = w[ic][okk] * invk[okk] ** 2; denk = invk[okk]
                    ACC[VREP, 0, gi] += binsum(kk, wwk * etk[okk] / denk); ACC[VREP, 1, gi] += binsum(kk, wwk * exk[okk] / denk)
                    ACC[VREP, 2, gi] += binsum(kk, wwk); ACC[VREP, 3, gi] += binsum(kk, np.ones(kk.size))
            # ---- the 24 graded variants, true angles
            for zs in ("A", "P", "M"):
                zl_, chil_ = PZ[zs][gi], PCHI[zs][gi]
                inq = ang <= th[zs]
                if inq.sum() < 5: continue
                R = ang * chil_ / (1 + zl_); k = np.digitize(R, R_edges) - 1; okR = (k >= 0) & (k < 15)
                Dl = chil_ / (1 + zl_)
                f_pdf = np.zeros(ii0.size)
                for xk, wk in (zip(GHX, GHW) if zs == "A" else ()):
                    zk = np.clip(zb + sigz[ii0] * xk, 1e-3, None); f_pdf += wk * np.clip(1 - chil_ / DCt(zk), 0, None)
                for dz in ((0.1, 0.2, 0.3) if zs == "A" else (0.2,)):
                    cut = inq & (zb > zl_ + dz)
                    if cut.sum() < 5: continue
                    for sc in (("pt", "pdf") if zs == "A" else ("pt",)):
                        inv = np.where(cut, np.clip(K4 * Dl * ((1 - chil_ / chis_t) if sc == "pt" else f_pdf), 0, None), 0.0)
                        ok = cut & okR & (inv > 0); kk = k[ok]; ww = w[ii0][ok] * inv[ok] ** 2; den = inv[ok]
                        vn = VARS.index((zs, dz, sc, "none")); vt = VARS.index((zs, dz, sc, "tile")) if zs == "A" else None
                        WWb = binsum(kk, ww); NNb = binsum(kk, np.ones(kk.size))
                        for v, ad in (((vn, "none"), (vt, "tile")) if zs == "A" else ((vn, "none"),)):
                            ACC[v, 0, gi] += binsum(kk, ww * ET[ad][ok] / den); ACC[v, 1, gi] += binsum(kk, ww * EX[ad][ok] / den)
                            ACC[v, 2, gi] += WWb; ACC[v, 3, gi] += NNb
                        if zs == "A" and dz == 0.2 and sc == "pt" and gi < NL and PBIN[gi] >= 0:      # controls (true geometry)
                            b = PBIN[gi]; Ro = R[ok]; etr = -(er1[ii0][ok] * c2[ok] - er2[ii0][ok] * s2[ok]); base = ww * etr / den
                            CON[0, gi] += binsum(kk, base)
                            for j, f in ((0, "canonical"), (1, "alt")):
                                ds = PF[f][b](Ro) / KG2SUN; mut = ds * np.where((Ro >= 0.5) & (Ro <= 1.1), 10 ** 0.142, 1.0)
                                CON[1 + j, gi] += binsum(kk, base + ww * ds)            # e_t + g_t, g_t = DeltaSigma inv_sc; / den -> DeltaSigma
                                CON[3 + j, gi] += binsum(kk, base + ww * mut)
                                CON[5 + j, gi] += binsum(kk, ww * ds)
        gi += 1
        if gi % 60000 == 0 and not a.limit:
            say(f"  positions {gi:,}/{NP_:,}"); save_ckpt(gi)
if a.limit:
    say(f"test run of {a.limit} positions finished; nothing written"); sys.exit(0)
say(f"  positions {NP_:,}/{NP_:,}")
np.savez(OUTF, VARS=np.array([f"{x[0]}|{x[1]}|{x[2]}|{x[3]}" for x in VARS]), KEYS=np.array(KEYS), CK=np.array(CK),
         L=ACC[:, :, :NL].astype(np.float64), Rn=ACC[:, :, NL:].astype(np.float64), CON=CON, R_edges=R_edges, KG2SUN=KG2SUN,
         lbin=lbin, rbin=rbin, patch=patch, rpatch=rpatch, lephare_matched=mt, zL=zL)
say(f"wrote {os.path.basename(OUTF)}")
if PN > 1:
    json.dump(RES, open(os.path.join(HERE, f"raw11_stage_{a.label}{SUF}.json"), "w"), indent=1)
    open(os.path.join(HERE, f"raw11_stage_{a.label}{SUF}.out"), "w").write("\n".join(LOG) + "\n")
    if os.path.exists(CKPT): os.remove(CKPT)
    sys.exit(0)
# ---------------- K-repro: lens rows of (A, 0.2, pt, none) against KSY1 (K1000) / KLG1 (LEGACY)
ref = np.load(os.path.join(D, "ksy1_perlens_R.npz") if a.label == "K1000" else os.path.join(D, "klg1_kids_legacy", "klg1_perlens_LEGACY.npz"))
dmax = 0.0; zeq = True
for kk_, rk in ((0, "WGt"), (2, "WW"), (3, "NN")):
    mine = ACC[VREP, kk_, :NL]; theirs = ref[rk]
    nz = np.abs(theirs) > 0; dmax = max(dmax, float(np.max(np.abs(mine[nz] / theirs[nz] - 1)))); zeq &= bool(np.array_equal(mine == 0, theirs == 0))
RES["checks"]["K-repro"] = dict(max_rel=dmax, zero_pattern_equal=zeq, ref=("ksy1_perlens_R.npz" if a.label == "K1000" else "klg1_perlens_LEGACY.npz"), pass_=bool(dmax <= 1e-6 and zeq))
say(f"K-repro lens rows (A, 0.2, point, KSY1 geometry) vs {RES['checks']['K-repro']['ref']}: max rel {dmax:.1e}, zero pattern equal {zeq} -> {'PASS' if RES['checks']['K-repro']['pass_'] else 'FAIL'}")
VC = VARS.index(("A", 0.2, "pt", "none")); RES["counts"]["lenses_with_pairs"] = int((ACC[VC, 2, :NL].sum(1) > 0).sum()); RES["counts"]["randoms_with_pairs"] = int((ACC[VC, 2, NL:].sum(1) > 0).sum())
say(f"positions with pairs (A, 0.2, point, true geometry): lenses {RES['counts']['lenses_with_pairs']:,}, randoms {RES['counts']['randoms_with_pairs']:,}")
json.dump(RES, open(os.path.join(HERE, f"raw11_stage_{a.label}.json"), "w"), indent=1)
open(os.path.join(HERE, f"raw11_stage_{a.label}.out"), "w").write("\n".join(LOG) + "\n")
if os.path.exists(CKPT): os.remove(CKPT)
