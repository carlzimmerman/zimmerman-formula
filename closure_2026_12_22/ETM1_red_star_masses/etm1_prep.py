#!/usr/bin/env python3
"""ETM1 step 1 (FROZEN_CRITERIA.md): brings MaNGA's weighed galaxies, Wisconsin's, DESI's, GAMA's and KiDS's star masses together. Prints counts and colour cuts only; no weighed mass is compared with any star mass here.
    ETM1_TMP=... nice -n 10 python3 -W ignore -B etm1_prep.py   -> $ETM1_TMP/prep.npz (outside git), etm1_prep.out
Gate's published scale = MASS_BEST + flux scale + 0.056 (NWT32R, r32_blind.py; the same lines). kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import os, sys, csv, json
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
from astropy.io import fits
from astropy.cosmology import FlatLambdaCDM
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.environ.get("ETM1_REPO") or os.path.abspath(os.path.join(HERE, "..", "..")); X = os.path.join(REPO, "_external_data"); Y = os.path.join(REPO, "..", "_external_data"); LR = os.path.join(REPO, "real_research", "data", "lensing_rar"); TMP = os.environ["ETM1_TMP"]; OUT = []
def P(s): print(s, flush=True); OUT.append(s)
U = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]
C7 = FlatLambdaCDM(H0=70, Om0=0.3); zz = np.linspace(1e-4, .7, 7001); DLg = C7.luminosity_distance(zz).value; DL = lambda z: np.interp(z, zz, DLg)
g = lambda t, c: np.array(t[c], "f8"); o = {}
# KiDS, the gate's published scale
b = fits.open(os.path.join(LR, "KiDS_DR4_brightsample.fits"), memmap=True)[1].data; L = fits.open(os.path.join(LR, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True)[1].data
kr, kd, rmag, kz, msk = g(b, "RAJ2000"), g(b, "DECJ2000"), g(b, "MAG_AUTO_CALIB"), g(b, "zphot_ANNz2"), np.array(b["masked"], int); best, Mr, kc, zl = g(L, "MASS_BEST"), g(L, "MAG_ABS_r"), g(L, "K_COR_r"), g(L, "REDSHIFT"); ur = g(L, "MAG_ABS_u") - Mr; best = np.where(best > 0, best, np.nan)
ok = np.isfinite(Mr) & (Mr > -40) & (Mr < 0) & (zl > .002) & np.isfinite(kc); dm = np.full(len(kz), np.nan); dm[ok] = C7.distmod(zl[ok]).value; fs = (Mr + dm + kc + .0441 - rmag) / 2.5; fs = np.where(np.isfinite(fs), fs, np.nanmedian(fs)); pub = best + fs + .056; ktyp = (ur > 2.).astype(int); kml = np.where(ok, best + .4 * (Mr - 4.65), np.nan)        # log M / L_r, r light of the same small aperture
GL = np.load(os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT32R_blind_review", "cache", "lists.npz")); same = np.max(np.abs(pub[GL["idx"]] - GL["lm"])); P(f"published mass rebuilt: largest difference from NWT32R's list {same:.1e} dex over {len(GL['idx']):,} lenses; types equal: {bool(np.all(ktyp[GL['idx']] == GL['typ']))}"); assert same < 1e-6
TK = cKDTree(U(kr, kd))
def tokids(r, d, z, dzmax=.03, sep=1.5):
    e, i = TK.query(U(r, d), distance_upper_bound=np.radians(sep / 3600)); m = np.isfinite(e); i = np.where(m, i, 0); m &= (msk[i] == 0) & (np.abs(kz[i] - z) < dzmax) & np.isfinite(pub[i]) & (zl[i] > .002); return m, i, np.where(m, pub[i] + 2 * np.log10(DL(z) / DL(np.maximum(zl[i], .003))), np.nan)
# GAMA G09
q = [(float(r["RA"]), float(r["DEC"]), float(r["redshift"]), float(r["logmstar"] or "nan")) for r in csv.DictReader(open(os.path.join(Y, "gama_dr4_gkv", "gkv_stellarmass_g09.csv")))]; G9 = np.array(q); G9 = G9[G9[:, 3] > 7]; TG = cKDTree(U(G9[:, 0], G9[:, 1]))
def togama(r, d, z, sep=1.5, dz=.003):
    e, i = TG.query(U(r, d), distance_upper_bound=np.radians(sep / 3600)); m = np.isfinite(e); i = np.where(m, i, 0); m &= np.abs(G9[i, 2] - z) < dz; return m, np.where(m, G9[i, 3], np.nan)
# Wisconsin (SDSS)
w = fits.open(os.path.join(Y, "sdss_wisconsin_pca", "wisconsin_pca_bc03-26.fits.gz"))[1].data; W = {n: np.array(w[n]).astype(float) for n in ("RA", "DEC", "Z", "MSTELLAR_MEDIAN", "VDISP_MEDIAN", "VDISP_ERR", "WARNING", "PLATE")}; k = (W["Z"] > .005) & (W["Z"] < .33) & (W["MSTELLAR_MEDIAN"] > 7); W = {n: v[k] for n, v in W.items()}
fib = np.where(W["PLATE"] > 3509, 1.0, 1.5); sig = np.where((W["VDISP_MEDIAN"] > 40) & (W["VDISP_MEDIAN"] < 450) & (W["WARNING"] == 0), W["VDISP_MEDIAN"], np.nan); rk = fib / 206265 * DL(W["Z"]) / (1 + W["Z"]) ** 2 * 1e3; lsig = np.log10(sig) + .066 * np.log10(rk / 5.)      # central speed moved to one physical aperture, 5 kpc (DEPARTURES 1)
P(f"Wisconsin galaxies at z 0.005 to 0.33 with a star mass: {k.sum():,}")
for nm, (r, d, z, mc) in {"W": (W["RA"], W["DEC"], W["Z"], W["MSTELLAR_MEDIAN"])}.items():
    m, i, p = tokids(r, d, z); mg, gm = togama(r, d, z); j = np.flatnonzero(m); o.update({nm + "K_c": mc[j], nm + "K_g": p[j], nm + "K_z": z[j], nm + "K_t": ktyp[i[j]]}); e, i2 = TK.query(U(r, d), distance_upper_bound=np.radians(1.5 / 3600)); a = np.isfinite(e) & mg; i2 = np.where(a, i2, 0); a &= msk[i2] == 0; j = np.flatnonzero(a); o.update({nm + "G_c": mc[j], nm + "G_g": gm[j], nm + "G_z": z[j], nm + "G_t": ktyp[i2[j]]}); P(f"Wisconsin and KiDS: {m.sum():,}; Wisconsin and GAMA G09 (with KiDS colour): {a.sum():,}")
# DESI's own masses (flag 0 only: flag -1 rows carry Wisconsin's)
D = fits.open(os.path.join(X, "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; fl = np.array(D["Z_ASSIGNED_FLAG"]); dz_ = g(D, "Z"); dl = g(D, "LOGMSTAR"); k = (fl == 0) & (dz_ > .005) & (dz_ < .33) & (dl > 7); dr, dd, dz_, dl, dq = g(D, "RA")[k], g(D, "DEC")[k], dz_[k], dl[k], np.array(D["QUIESCENT"])[k].astype(int)
m, i, p = tokids(dr, dd, dz_); j = np.flatnonzero(m); o.update(DK_c=dl[j], DK_g=p[j], DK_z=dz_[j], DK_t=ktyp[i[j]]); mg, gm = togama(dr, dd, dz_); e, i2 = TK.query(U(dr, dd), distance_upper_bound=np.radians(1.5 / 3600)); a = np.isfinite(e) & mg; i2 = np.where(a, i2, 0); a &= msk[i2] == 0; j = np.flatnonzero(a); o.update(DG_c=dl[j], DG_g=gm[j], DG_z=dz_[j], DG_t=ktyp[i2[j]]); P(f"DESI (own redshifts) and KiDS: {m.sum():,}; DESI and GAMA G09: {a.sum():,}")
# MaNGA
J = fits.open(os.path.join(X, "lam1_dynpop_2026_11_03", "SDSSDR17_MaNGA_JAM_v2.fits")); t = J[1].data; r, d, z = g(t, "obj_ra"), g(t, "obj_dec"), g(t, "z"); am = np.array(t["nsa_elpetro_absmag"], float); f0 = FlatLambdaCDM(H0=67.7, Om0=.307); s = z > .01
P(f"MaNGA {len(z):,}; table's distances over h = 0.677 ones: median {np.nanmedian(g(t, 'DA')[s] / f0.angular_diameter_distance(z[s]).value):.4f}")
for n in ("Re_arcsec_MGE", "Lum_tot_MGE", "Lambda_Re", "Sigma_Re", "Eps_MGE", "DA", "z", "nsa_elpetro_mass", "nsa_sersic_n", "nsa_sersic_th50", "Qual"): o["m_" + n] = g(t, n)
o["m_ebv"] = g(t, "ebvgal"); o["m_ur"] = am[:, 2] - am[:, 4]; o["m_gr"] = am[:, 3] - am[:, 4]; o["m_Mr"] = am[:, 4]
for h in range(2, 12):
    e_ = J[h].data
    for n in ("log_Mt_rhalf", "log_Mt_Re", "rhalf_arcsec", "chi2_dof", "log_Ms_rhalf", "log_Ms_Re", "log_ML_dyn", "log_ML_stellar", "fdm_Re"):
        if n in e_.columns.names: o[f"h{h}_{n}"] = g(e_, n)
TW = cKDTree(U(W["RA"], W["DEC"])); e, i = TW.query(U(r, d), distance_upper_bound=np.radians(2.5 / 3600)); a = np.isfinite(e); i = np.where(a, i, 0); a &= np.abs(W["Z"][i] - z) < .003; o["m_W"] = np.where(a, W["MSTELLAR_MEDIAN"][i], np.nan); o["m_lsig"] = np.where(a, lsig[i], np.nan)
TD = cKDTree(U(dr, dd)); e, i = TD.query(U(r, d), distance_upper_bound=np.radians(2.5 / 3600)); b_ = np.isfinite(e); i = np.where(b_, i, 0); b_ &= np.abs(dz_[i] - z) < .003; o["m_D"] = np.where(b_, dl[i], np.nan); o["m_Dq"] = np.where(b_, dq[i], -1)
c_, o["m_G"] = togama(r, d, z, 2.5); mk, i, o["m_K"] = tokids(r, d, z, .03, 2.5); o["m_Kt"] = np.where(mk, ktyp[i], -1); Q = o["m_Qual"] >= 1; P(f"MaNGA quality 1 or better {Q.sum():,}: with Wisconsin {(a & Q).sum():,}, DESI's own {(b_ & Q).sum():,}, GAMA {(c_ & Q).sum()}, KiDS with a good photometric redshift {(mk & Q).sum()}")
# colour cut: NSA u - r that best returns KiDS's u - r > 2
j = np.flatnonzero(mk & np.isfinite(o["m_ur"])); cs = np.arange(1.6, 2.9, .02); ag = np.array([np.mean((o["m_ur"][j] > c) == (o["m_Kt"][j] == 1)) for c in cs]); top = cs[ag >= ag.max() - 1e-9]; cut = float(np.mean(top)); o["cut"] = cut; P(f"colour cut: NSA u - r > {cut:.2f} returns KiDS's label for {ag.max():.2f} of {len(j)} galaxies in common (best range {top[0]:.2f} to {top[-1]:.2f}); 2.0 would return {ag[np.argmin(abs(cs - 2.0))]:.2f}")
# the gate's own lenses: central speeds, and KiDS's mass per light
idx = GL["idx"]; e, i = TW.query(U(kr[idx], kd[idx]), distance_upper_bound=np.radians(1.5 / 3600)); a = np.isfinite(e); i = np.where(a, i, 0); a &= np.abs(W["Z"][i] - GL["z"]) < .05; j = np.flatnonzero(a); o.update(L_m=GL["lm"][j], L_t=GL["typ"][j], L_s=lsig[i[j]], L_z=W["Z"][i[j]], A_m=GL["lm"], A_t=GL["typ"], A_z=GL["z"]); P(f"gate's lenses with an SDSS spectrum {a.sum():,}, early {(GL['typ'][j] == 1).sum():,}, with a speed {np.isfinite(lsig[i[j]]).sum():,}")
s = (msk == 0) & (kz > .1) & (kz < .3) & np.isfinite(kml) & np.isfinite(pub) & (pub > 9.5) & (pub < 11.5); o.update(R_ml=kml[s].astype("f4"), R_m=pub[s].astype("f4"), R_z=kz[s].astype("f4"), R_t=ktyp[s]); P(f"KiDS galaxies for the mass per light, z 0.1 to 0.3: {s.sum():,}")
np.savez(os.path.join(TMP, "prep.npz"), **o); open(os.path.join(HERE, "etm1_prep.out"), "w").write("\n".join(OUT) + "\n")
