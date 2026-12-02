#!/usr/bin/env python3
"""DR4PMA1 steps 1-3: match stars DR3 -> DR4, build the proper-motion-change detector S, validate it.
No wide-binary excess statistic is computed here (step 4 lives in pma1_run.py, after FROZEN_CRITERIA.md).
Read-only on every input; writes pma1_build.out / pma1_build.json here, per-star arrays to the git-ignored scratch
real_research/data/widebinaries/dr4_extract_bulk/pma1/.
POST HOC, information only; statistical errors only; no registered label changes. Adopts nothing.
  nice -n 10 python3 -B pma1_build.py
Epochs: DR4 reference epoch J2017.5 (DR4 data model, dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/datamodel/
gdr4_doc_index.html: "The reference epoch for Gaia DR4 is J2017.5"); DR3 reference epoch J2016.0 (Gaia DR3 documentation;
used in the record at closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md item I3). dt = 1.5 yr.
"""
import sys
sys.dont_write_bytecode = True
import csv, glob, json, os, time
import numpy as np
import healpy as hp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02")
CAT = os.path.join(REL, "wide_binaries_dr4.csv")
RUNG = os.path.join(REL, "nss_off_rung_dr4.csv")
E4 = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract")
E3 = os.path.join(ROOT, "real_research/data/widebinaries/dr3_extract")
SCR = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/pma1")
DT = 1.5                     # yr, J2016.0 -> J2017.5
POS_TOL_MAS = 50.0           # match verification: propagated position within 50 mas
G_TOL = 0.3                  # and |G4 - G3| < 0.3 mag
GBIN = 0.2                   # calibration: G bins of 0.2 mag
CBINS = [-9, 0.8, 1.2, 1.8, 2.5, 99]   # x bp_rp (DR4) bins; NaN colour = own bin
NSIDE_OFF = 4                # median offset (frame) subtracted per G bin x HEALPix nside 4 cell (192 cells)
AKM = 4.74047
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(s)


def sep_mas(ra1, de1, ra2, de2):
    r1, d1, r2, d2 = map(np.radians, (ra1, de1, ra2, de2))
    s = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(s))) * 3.6e6


def main():
    t0 = time.time()
    os.makedirs(SCR, exist_ok=True)
    A4 = np.load(os.path.join(E4, "stage_A.npz")); A4 = {k: A4[k] for k in A4.files}
    A3 = np.load(os.path.join(E3, "stage_A.npz")); A3 = {k: A3[k] for k in A3.files}
    n4, n3 = len(A4["source_id"]), len(A3["source_id"])
    P(f"[load] DR4 stage_A {n4} stars; DR3 stage_A {n3} stars ({time.time()-t0:.0f} s)")
    assert len(np.unique(A4["source_id"])) == n4 and len(np.unique(A3["source_id"])) == n3
    # ---------------- step 1: source_id equality, verified by propagated position and G
    common, i4, i3 = np.intersect1d(A4["source_id"], A3["source_id"], assume_unique=True, return_indices=True)
    cosd = np.cos(np.radians(A3["dec"][i3]))
    pm3a, pm3d = A3["pmra"][i3], A3["pmdec"][i3]
    ra3p = A3["ra"][i3] + np.where(np.isfinite(pm3a), pm3a, 0) * DT / 3.6e6 / cosd
    de3p = A3["dec"][i3] + np.where(np.isfinite(pm3d), pm3d, 0) * DT / 3.6e6
    dpos = sep_mas(ra3p, de3p, A4["ra"][i4], A4["dec"][i4])
    dG = A4["phot_g_mean_mag"][i4] - A3["phot_g_mean_mag"][i3]
    ok_pos = dpos < POS_TOL_MAS
    ok_G = np.abs(dG) < G_TOL
    okpm = np.isfinite(A4["pmra"][i4]) & np.isfinite(A3["pmra"][i3]) & np.isfinite(A4["pmdec"][i4]) & np.isfinite(A3["pmdec"][i3])
    good = ok_pos & ok_G & okpm
    q = np.nanpercentile(dpos, [50, 90, 99, 99.9])
    P(f"[match] common source_id {len(common)} ({len(common)/n4:.4f} of DR4, {len(common)/n3:.4f} of DR3); propagated-position offset "
      f"percentiles 50/90/99/99.9 = {q[0]:.2f}/{q[1]:.2f}/{q[2]:.2f}/{q[3]:.2f} mas; |dG| median {np.nanmedian(np.abs(dG)):.4f}; "
      f"fail position {int((~ok_pos).sum())}, fail G {int((~ok_G).sum())}, missing pm {int((~okpm).sum())}; verified {int(good.sum())}")
    # identifiers that did not persist: positional match of the remaining DR4 stars to the remaining DR3 stars
    # (DR3 position propagated to J2017.5 with DR3 motion; within POS_TOL_MAS and |dG| < G_TOL; unique both ways),
    # false-match rate from the same query with the DR4 positions moved 30 arcsec north
    from scipy.spatial import cKDTree
    def xyz(ra, de):
        r, d = np.radians(ra), np.radians(de)
        return np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], 1)
    r4 = np.setdiff1d(np.arange(n4), i4); r3 = np.setdiff1d(np.arange(n3), i3)
    c3 = np.cos(np.radians(A3["dec"][r3]))
    ra3r = A3["ra"][r3] + np.nan_to_num(A3["pmra"][r3]) * DT / 3.6e6 / c3
    de3r = A3["dec"][r3] + np.nan_to_num(A3["pmdec"][r3]) * DT / 3.6e6
    tree = cKDTree(xyz(ra3r, de3r))
    rad = np.radians(POS_TOL_MAS / 3.6e6)
    def posmatch(dde):
        dd, ii = tree.query(xyz(A4["ra"][r4], A4["dec"][r4] + dde), k=1, distance_upper_bound=rad)
        hit = np.isfinite(dd)
        ii = np.where(hit, ii, 0)
        hit &= np.abs(A4["phot_g_mean_mag"][r4] - A3["phot_g_mean_mag"][r3[ii]]) < G_TOL
        hit &= np.isfinite(A4["pmra"][r4]) & np.isfinite(A3["pmra"][r3[ii]])
        # unique: a DR3 star claimed once only
        u, cnt = np.unique(ii[hit], return_counts=True)
        dup = np.isin(ii, u[cnt > 1]) & hit
        return hit & ~dup, ii, int(dup.sum())
    hit, ii, ndup = posmatch(0.0)
    hitc, _, _ = posmatch(30 / 3600.)
    P(f"[posmatch] DR4 stars without a common id {len(r4)}; matched by propagated position (< {POS_TOL_MAS:.0f} mas, |dG| < {G_TOL}) {int(hit.sum())} "
      f"(dropped as non-unique {ndup}); offset-position control (30 arcsec north): {int(hitc.sum())} false matches, rate {hitc.sum()/max(hit.sum(),1):.2e} per match")
    i4 = np.concatenate([i4[good], r4[hit]]); i3 = np.concatenate([i3[good], r3[ii[hit]]])
    how = np.concatenate([np.zeros(int(good.sum()), np.int8), np.ones(int(hit.sum()), np.int8)])
    o_ = np.argsort(A4["source_id"][i4]); i4, i3, how = i4[o_], i3[o_], how[o_]
    common = A4["source_id"][i4]
    good = np.ones(len(i4), bool)
    # ---------------- step 2: detector
    sid = common[good]; j4, j3 = i4[good], i3[good]
    G4 = A4["phot_g_mean_mag"][j4]; col = A4["bp_rp"][j4]
    plx = A4["parallax"][j4]
    rv = np.where(np.isfinite(A4["radial_velocity"][j4]), A4["radial_velocity"][j4], A3["radial_velocity"][j3])
    # perspective acceleration over dt (the tabulated motions are referred to different epochs): mudot = -2 mu v_r plx / (A * 2.06265e8)
    fac = np.where(np.isfinite(rv), -2 * rv * plx / (AKM * 2.06265e8) * DT, 0.0)
    dE = A4["pmra"][j4] - A3["pmra"][j3] * (1 + fac)
    dN = A4["pmdec"][j4] - A3["pmdec"][j3] * (1 + fac)
    persp = np.hypot(A3["pmra"][j3] * fac, A3["pmdec"][j3] * fac)
    P(f"[persp] perspective-acceleration term applied to {int(np.isfinite(rv).sum())} stars with an RV; median {np.median(persp[np.isfinite(rv)])*1e3:.3f} uas/yr, "
      f"99th pct {np.percentile(persp[np.isfinite(rv)], 99)*1e3:.2f} uas/yr")
    gb = np.clip(np.floor((G4 - 3.0) / GBIN).astype(int), 0, int((21.5 - 3.0) / GBIN))
    pix = hp.ang2pix(NSIDE_OFF, A4["ra"][j4], A4["dec"][j4], lonlat=True)
    # frame offsets: median dE, dN per (G bin, sky cell) with >= 30 stars, else per G bin
    key = gb * hp.nside2npix(NSIDE_OFF) + pix
    offE, offN = np.zeros(len(sid)), np.zeros(len(sid))
    def grouped_median(k, x):
        o = np.argsort(k, kind="stable"); ks = k[o]; xs = x[o]
        u, st, cnt = np.unique(ks, return_index=True, return_counts=True)
        med = np.array([np.median(xs[a:a + c]) for a, c in zip(st, cnt)])
        return u, med, cnt
    for arr, off in ((dE, offE), (dN, offN)):
        u, med, cnt = grouped_median(key, arr)
        ug, medg, _ = grouped_median(gb, arr)
        lut = dict(zip(u[cnt >= 30].tolist(), med[cnt >= 30].tolist())); lutg = dict(zip(ug.tolist(), medg.tolist()))
        off[:] = [lut.get(k, lutg[g]) for k, g in zip(key.tolist(), gb.tolist())]
    eE, eN = dE - offE, dN - offN
    # DR3 covariance as the base metric (the dominant term), then empirical rescaling per G x colour bin
    sa, sd, rr = A3["pmra_error"][j3], A3["pmdec_error"][j3], A3["pmra_pmdec_corr"][j3]
    rr = np.where(np.isfinite(rr), rr, 0.0)
    det = sa ** 2 * sd ** 2 * (1 - rr ** 2)
    chi2 = (eE ** 2 * sd ** 2 - 2 * eE * eN * rr * sa * sd + eN ** 2 * sa ** 2) / det
    cb = np.where(np.isfinite(col), np.digitize(col, CBINS), 0)
    ckey = gb * 10 + cb
    u, med, cnt = grouped_median(ckey, chi2)
    lutc = dict(zip(u.tolist(), med.tolist())); cntc = dict(zip(u.tolist(), cnt.tolist()))
    ug, medg, _ = grouped_median(gb, chi2); lutg = dict(zip(ug.tolist(), medg.tolist()))
    kscale = np.array([lutc[k] if cntc[k] >= 200 else lutg[g] for k, g in zip(ckey.tolist(), gb.tolist())]) / (2 * np.log(2))
    S = np.sqrt(chi2 / kscale)
    # per-axis empirical width (for the physical sensitivity): robust width of eE, eN per G bin
    wE = np.zeros(len(sid))
    for g in np.unique(gb):
        m = gb == g
        wE[m] = 1.4826 * np.median(np.abs(np.concatenate([eE[m], eN[m]])))
    dv_kms = AKM * np.hypot(eE, eN) / plx          # km/s (mas/yr / mas)
    np.savez(os.path.join(SCR, "pma1_stars.npz"), source_id=sid, S=S, eE=eE, eN=eN, G=G4, bp_rp=col, plx=plx, dv_kms=dv_kms,
             ra=A4["ra"][j4], dec=A4["dec"][j4], ruwe4=A4["ruwe"][j4], ruwe3=A3["ruwe"][j3], w_axis=wE, gb=gb,
             pm3a=A3["pmra"][j3], pm3d=A3["pmdec"][j3], pm4a=A4["pmra"][j4], pm4d=A4["pmdec"][j4],
             cov3=np.stack([sa, sd, rr]), cov4=np.stack([A4["pmra_error"][j4], A4["pmdec_error"][j4], A4["pmra_pmdec_corr"][j4]]),
             nss3=A3["non_single_star"][j3], how=how, kscale=kscale, chi2=chi2, l=A4["l"][j4], b=A4["b"][j4], ipd4=A4["ipd_frac_multi_peak"][j4])
    res = dict(n4=n4, n3=n3, matched=len(common), by_position=int(how.sum()), posmatch_false_control=int(hitc.sum()), fail_pos=int((~ok_pos).sum()),
               fail_G=int((~ok_G).sum()), missing_pm=int((~okpm).sum()), dpos_pct=q.tolist())
    # ---------------- the catalogue's stars
    def pairs(path):
        rows = list(csv.DictReader(open(path)))
        return np.array([int(r["source_id1"]) for r in rows]), np.array([int(r["source_id2"]) for r in rows])
    c1, c2 = pairs(CAT)
    cs = np.unique(np.concatenate([c1, c2]))
    in3id = np.isin(cs, A3["source_id"]); ing = np.isin(cs, sid)
    hw = np.zeros(len(cs), int) - 1
    o_ = np.searchsorted(sid, cs); okk = ing
    hw[okk] = how[o_[okk]]
    P(f"[catalogue] {len(cs)} distinct stars (pairs {len(c1)}); same source_id in DR3 extract {int(in3id.sum())} ({in3id.mean():.4f}); "
      f"matched {int(ing.sum())} ({ing.mean():.4f}): by id {int((hw==0).sum())}, by propagated position (id changed) {int((hw==1).sum())}; unmatched {int((~ing).sum())}")
    both = np.isin(c1, sid) & np.isin(c2, sid)
    P(f"[catalogue] pairs with both stars matched {int(both.sum())} of {len(c1)}")
    res.update(cat_stars=int(len(cs)), cat_same_id=int(in3id.sum()), cat_matched=int(ing.sum()), cat_by_pos=int((hw == 1).sum()), cat_pairs_both=int(both.sum()))
    # ---------------- step 3: validation (field calibration from all verified stars)
    v = {}
    fS3 = float(np.mean(S > 3))
    P(f"[S] field: median S {np.median(S):.4f} (chi_2 expectation 1.1774); fraction S > 3 {fS3:.4f} (Gaussian 2-D 0.0111); S > 5 {np.mean(S>5):.4f}")
    v["field_fS3"] = fS3
    # (a) known multiple-star solutions
    nss = set()
    for f in sorted(glob.glob(os.path.join(E4, "nss_ids", "*.fits"))):
        from astropy.io import fits
        dd = fits.getdata(f)
        for nmc in dd.columns.names:
            if "source_id" in nmc.lower():
                nss |= set(int(x) for x in dd[nmc])
    r1, r2 = pairs(RUNG)
    catk = set(zip(c1.tolist(), c2.tolist()))
    extra = [(a, b) for a, b in zip(r1.tolist(), r2.tolist()) if (a, b) not in catk]
    extra_stars = set(a for a, b in extra) | set(b for a, b in extra)
    is_nss = np.isin(sid, np.array(sorted(nss), dtype=np.int64))
    is_extra = np.isin(sid, np.array(sorted(extra_stars), dtype=np.int64))
    is_extra_nss = is_extra & is_nss
    nss3 = A3["non_single_star"][j3] > 0
    rng = np.random.default_rng(3)
    ru_ = A4["ruwe"][j4]
    rbin = np.digitize(ru_, [0.95, 0.98, 1.0, 1.02, 1.05, 1.1, 1.2, 1.4, 2.0, 4.0])
    def draw_ctl(m, cell):
        pool_ = ~is_nss & ~nss3
        ctl = []
        for g in np.unique(cell[m]):
            cand_ = np.where(pool_ & (cell == g))[0]
            k_ = int(np.sum(m & (cell == g)))
            if len(cand_):
                ctl.append(rng.choice(cand_, 20 * k_, replace=True))
        return np.concatenate(ctl)
    def matched_control(m, label):
        # field controls (stars in no nss_ids file, DR3 non_single_star = 0): matched in G bin (frozen); matched in G and RUWE bin (information)
        a = float(np.mean(S[m] > 3)); ea = np.sqrt(a * (1 - a) / m.sum())
        cG = draw_ctl(m, gb); cGR = draw_ctl(m, gb * 16 + rbin)
        b, b2 = float(np.mean(S[cG] > 3)), float(np.mean(S[cGR] > 3))
        P(f"[3a] {label}: n {int(m.sum())}; frac S>3 {a:.4f} +- {ea:.4f}; G-matched field {b:.4f} ({(a-b)/ea:+.1f} sigma); G+RUWE-matched field {b2:.4f} "
          f"({(a-b2)/ea:+.1f} sigma); median S {np.median(S[m]):.3f} vs {np.median(S[cG]):.3f} / {np.median(S[cGR]):.3f}")
        return dict(n=int(m.sum()), f3=a, f3_err=ea, f3_ctlG=b, f3_ctlGR=b2, medS=float(np.median(S[m])), medS_ctlG=float(np.median(S[cG])), medS_ctlGR=float(np.median(S[cGR])))
    v["nss_any"] = matched_control(is_nss, "any star in a DR4 nss_ids file")
    v["rung_extra"] = matched_control(is_extra, "components of NSS-off-rung pairs absent from the catalogue")
    v["rung_extra_nss"] = matched_control(is_extra_nss, "  ... of those, the listed star itself")
    v["dr3_nss"] = matched_control(nss3, "DR3 non_single_star > 0 (DR3's own multiple-star flag)")
    # nss table by table
    from astropy.io import fits
    v["by_table"] = {}
    for f in sorted(glob.glob(os.path.join(E4, "nss_ids", "*.fits"))):
        dd = fits.getdata(f); ids = set()
        for nmc in dd.columns.names:
            if "source_id" in nmc.lower():
                ids |= set(int(x) for x in dd[nmc])
        m = np.isin(sid, np.array(sorted(ids), dtype=np.int64))
        if m.sum() >= 20:
            v["by_table"][os.path.basename(f)] = dict(n=int(m.sum()), f3=float(np.mean(S[m] > 3)), medS=float(np.median(S[m])))
            P(f"    {os.path.basename(f):45s} n {int(m.sum()):7d}  frac S>3 {np.mean(S[m]>3):.3f}  median S {np.median(S[m]):.2f}")
        me = m & is_extra
        if me.sum() > 0:
            P(f"        of which rung-extra components: n {int(me.sum())}  frac S>3 {np.mean(S[me]>3):.3f}")
            v["by_table"].setdefault(os.path.basename(f), {})["rung_extra"] = dict(n=int(me.sum()), f3=float(np.mean(S[me] > 3)))
    # catalogue stars that are listed anywhere (HC1 counted 222 pairs)
    cat_listed = np.isin(sid, cs) & is_nss
    P(f"[3a info] registered-catalogue stars with an nss_ids entry: {int(cat_listed.sum())}; frac S>3 {np.mean(S[cat_listed]>3) if cat_listed.any() else float('nan'):.3f}")
    # G-bin field percentile of S (variant score, information): rank among non-listed field stars of the same G bin
    pct = np.zeros(len(sid))
    for g in np.unique(gb):
        m = gb == g
        ref = np.sort(S[m & ~is_nss])
        pct[m] = np.searchsorted(ref, S[m]) / max(len(ref), 1)
    np.save(os.path.join(SCR, "pma1_pct.npy"), pct)
    np.save(os.path.join(SCR, "pma1_isnss.npy"), is_nss)
    # (b) RUWE and over-luminosity in the field (no nss stars)
    fld = ~is_nss
    ru = A4["ruwe"][j4]
    qs = np.nanquantile(ru[fld], [0.25, 0.5, 0.75, 0.95])
    v["ruwe"] = []
    for lo, hi, nmr in ((0, qs[0], "RUWE q1"), (qs[0], qs[1], "q2"), (qs[1], qs[2], "q3"), (qs[2], 1.2, "q4 to 1.2"), (1.2, 1.4, "1.2 to 1.4"), (1.4, 99, "> 1.4")):
        m = fld & (ru >= lo) & (ru < hi)
        v["ruwe"].append(dict(bin=nmr, lo=float(lo), hi=float(hi), n=int(m.sum()), f3=float(np.mean(S[m] > 3)), medS=float(np.median(S[m]))))
        P(f"[3b] {nmr:12s} RUWE [{lo:.3f},{hi:.3f}) n {int(m.sum()):8d} frac S>3 {np.mean(S[m]>3):.4f} median S {np.median(S[m]):.3f}")
    from scipy.stats import spearmanr
    sub = np.where(fld & np.isfinite(ru))[0]; sub = rng.choice(sub, 400000, replace=False)
    v["spearman_S_ruwe"] = float(spearmanr(S[sub], ru[sub])[0])
    # over-luminosity: M_G above the main-sequence ridge (field ridge by colour, median per 0.1 bp_rp)
    MG = G4 + 5 * np.log10(plx / 100.0)
    okc = np.isfinite(col) & np.isfinite(MG) & (plx > 0) & (A4["parallax_error"][j4] / plx < 0.05) & (col > 0.5) & (col < 3.5)
    edges = np.arange(0.5, 3.5001, 0.1)
    cen, medr = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = okc & (col >= lo) & (col < hi)
        # ridge = median M_G of the main-sequence locus: restrict to within 1.5 mag of the bin's mode via a two-pass median
        x = MG[m]; mm = np.median(x); x = x[np.abs(x - mm) < 1.5]
        cen.append(0.5 * (lo + hi)); medr.append(np.median(x))
    ridge = np.interp(np.where(okc, col, 1.0), cen, medr)
    dMG = ridge - MG       # positive = brighter than the ridge
    v["overlum"] = []
    for lo, hi, nmr in ((-1.5, -0.2, "below ridge"), (-0.2, 0.2, "on ridge"), (0.2, 0.35, "0.20-0.35 above"), (0.35, 0.6, "0.35-0.60 above"), (0.6, 0.9, "0.60-0.90 above"), (0.9, 1.5, "0.90-1.50 above")):
        m = fld & okc & (dMG >= lo) & (dMG < hi)
        v["overlum"].append(dict(bin=nmr, n=int(m.sum()), f3=float(np.mean(S[m] > 3)), medS=float(np.median(S[m]))))
        P(f"[3b] {nmr:16s} n {int(m.sum()):8d} frac S>3 {np.mean(S[m]>3):.4f} median S {np.median(S[m]):.3f}")
    # (c) dependence on G, distance, sky after calibration
    v["by_G"] = []
    for lo in np.arange(4, 21, 1.0):
        m = (G4 >= lo) & (G4 < lo + 1)
        if m.sum() > 100:
            v["by_G"].append(dict(G=float(lo), n=int(m.sum()), medS=float(np.median(S[m])), f3=float(np.mean(S[m] > 3)), w_axis_uas=float(np.median(wE[m]) * 1e3)))
    P("[3c] by G: " + "; ".join(f"G{x['G']:.0f} n{x['n']} medS {x['medS']:.3f} f3 {x['f3']:.4f} w {x['w_axis_uas']:.1f}uas" for x in v["by_G"]))
    v["by_dist"] = []
    for lo, hi in ((3.5, 5), (5, 7), (7, 10), (10, 20), (20, 1000)):
        m = (plx >= lo) & (plx < hi)
        v["by_dist"].append(dict(plx=[lo, hi], n=int(m.sum()), medS=float(np.median(S[m])), f3=float(np.mean(S[m] > 3))))
    P("[3c] by parallax (mas): " + "; ".join(f"[{x['plx'][0]},{x['plx'][1]}) n{x['n']} medS {x['medS']:.3f} f3 {x['f3']:.4f}" for x in v["by_dist"]))
    bb = A4["b"][j4]
    v["by_b"] = []
    for lo, hi in ((-90, -30), (-30, -10), (-10, 10), (10, 30), (30, 90)):
        m = (bb >= lo) & (bb < hi)
        v["by_b"].append(dict(b=[lo, hi], n=int(m.sum()), medS=float(np.median(S[m])), f3=float(np.mean(S[m] > 3))))
    P("[3c] by galactic b: " + "; ".join(f"[{x['b'][0]},{x['b'][1]}) medS {x['medS']:.3f} f3 {x['f3']:.4f}" for x in v["by_b"]))
    pix12 = hp.ang2pix(1, A4["ra"][j4], A4["dec"][j4], lonlat=True)
    v["by_pix12"] = [dict(pix=int(p), medS=float(np.median(S[pix12 == p])), f3=float(np.mean(S[pix12 == p] > 3))) for p in range(12)]
    P("[3c] by HEALPix nside-1 cell: medS " + " ".join(f"{x['medS']:.3f}" for x in v["by_pix12"]) + "; f3 " + " ".join(f"{x['f3']:.4f}" for x in v["by_pix12"]))
    res["validation"] = v
    json.dump(res, open(os.path.join(HERE, "pma1_build.json"), "w"), indent=1)
    open(os.path.join(HERE, "pma1_build.out"), "w").write("\n".join(OUT) + "\n")
    P(f"[done] {time.time()-t0:.0f} s")


if __name__ == "__main__":
    main()
