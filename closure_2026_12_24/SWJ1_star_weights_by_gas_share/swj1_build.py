"""SWJ1 table: MaNGA galaxies weighed by motion (JAM), with measured hydrogen (HI-MaNGA, FASHI, ALFALFA) and GSH1's own star mass scale from the Siena atlas.
python3 -B swj1_build.py -> _external_data/swj1/table.npz. Prints numbers of galaxies only, nothing that sets weighed against listed mass.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, csv, json, math; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); E = os.path.join(REPO, "_external_data"); D22 = os.path.join(REPO, "closure_2026_12_22"); sys.path[:0] = [os.path.join(D22, d) for d in ("APF1_apertif_fresh_outer_speeds", "DSC1_disc_ladder_fair_halos", "DSC2_line_width_ladder")]
import numpy as np, apf1_light as LI; from astropy.io import fits; from scipy.spatial import cKDTree
xyz = lambda ra, de: np.stack([np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))], 1); C = 299792.458
def dl(z): return C / 70 * z * (1 + z * (1 - .75 * .3) - 0 * z)          # H0 70, matter 0.3, good to 0.1 per cent below z 0.1
def main():
    h = fits.open(os.path.join(E, "lam1_dynpop_2026_11_03", "SDSSDR17_MaNGA_JAM_v2.fits")); j = h[1].data; f = lambda t, k: np.array(t[k], float); mid = np.array(j["mangaid"]).astype(str); u = np.zeros(len(j), bool); u[np.unique(mid, return_index=True)[1]] = True
    z = f(j, "z"); D = dl(z); DA = D / (1 + z) ** 2; q = DA / f(j, "DA"); o = dict(z=z, D=D, qual=f(j, "Qual"), n=f(j, "nsa_sersic_n"), ba=f(j, "nsa_sersic_ba"), eps=f(j, "Eps_MGE"), lam=f(j, "Lambda_Re"), sig=f(j, "Sigma_Re"), rmax=f(j, "rmax_arcsec"), re=f(j, "Re_arcsec_MGE"), Lm=f(j, "Lum_tot_MGE") + 2 * np.log10(q), nsa=np.log10(np.maximum(f(j, "nsa_elpetro_mass"), 1)) - 2 * math.log10(.7), ra=f(j, "obj_ra"), de=f(j, "obj_dec"))
    for k in (2, 4, 5): t = h[k].data; o[f"M{k}"] = f(t, "log_Mt_rhalf") + np.log10(q); o[f"r{k}"] = f(t, "rhalf_arcsec") / 206265 * DA * 1e3; o[f"inc{k}"] = f(t, "inc_deg"); o[f"chi{k}"] = f(t, "chi2_dof")
    o["fdm"] = f(h[4].data, "fdm_Re")
    c = os.path.join(E, "swj1", "atlas.npz")
    if not os.path.exists(c): A = [LI.light(x) for x in csv.DictReader(open(LI.SGA))]; np.savez(c, **{k: np.array([a[k] for a in A], float) for k in ("ra", "dec", "d26", "z", "fr", "gr", "ba")})
    A = np.load(c); g = np.isfinite(A["ra"]) & np.isfinite(A["dec"]); ix = np.flatnonzero(g); s, i = cKDTree(xyz(A["ra"][g], A["dec"][g])).query(xyz(o["ra"], o["de"])); i = ix[i]; ok = s * 206265 < 5; J = json.load(open(os.path.join(D22, "APF1_apertif_fresh_outer_speeds", "apf1_light.json")))["fr"]; fr, gr = A["fr"][i], A["gr"][i]; ok &= (fr > 0) & (gr > -.3) & (gr < 1.6)
    o["msS"] = np.where(ok, np.log10(.5 * np.where(fr > 0, fr, 1) * D ** 2) + J["c0"] + J["c1"] * (np.clip(gr, -.3, 1.6) - .6), np.nan); o["gr"] = gr; o["sba"] = np.where(ok, A["ba"][i], np.nan)
    H = fits.open(os.path.join(E, "kmp2", "mangaHIall.fits"))[1].data; F = np.array(H["FHI"], float); e = np.array(H["EFHI"], float); cf = np.array(H["conf_prob"], float); hk = (F > 0) & (e > 0) & (F / np.maximum(e, 1e-9) > 5) & (cf < .1); m = {a: b for a, b in zip(np.array(H["MANGAID"]).astype(str)[hk], np.flatnonzero(hk))}
    mh = np.full(len(z), np.nan); eh = mh.copy(); src = np.zeros(len(z), int)
    for a in range(len(z)):
        b = m.get(mid[a].strip())
        if b is not None: mh[a] = math.log10(2.356e5 * D[a] ** 2 * F[b]); eh[a] = e[b] / F[b] / 2.3026; src[a] = 1
    P = np.load(os.path.join(E, "gsh1", "fashi.npz")); d = json.load(open(os.path.join(E, "dsc2", "discs.json")))
    for code, ra, de, cz, S, sn in ((2, P["ra"], P["dec"], P["cz"], P["Sb"] / 1e3, P["snr"]), (3, *(np.array(d[k], float) for k in ("ra", "dec", "cz", "flux", "snr")))):
        s, i = cKDTree(xyz(ra, de)).query(xyz(o["ra"], o["de"])); k = (s * 206265 < (45 if code == 2 else 30)) & (abs(cz[i] - z * C) < 300) & (sn[i] > 6.5) & (S[i] > 0) & (src == 0); mh[k] = np.log10(2.356e5 * D[k] ** 2 * S[i][k]); eh[k] = np.hypot(1 / sn[i][k] / 2.3026, .04); src[k] = code
    o.update(mhi=mh, emhi=eh, src=src, uniq=u); np.savez(os.path.join(E, "swj1", "table.npz"), **o)
    b = u & np.isfinite(o["msS"]); print("MaNGA", u.sum(), "in atlas with star mass", b.sum(), "and hydrogen", (b & (src > 0)).sum(), np.bincount(src[b & (src > 0)]))
    for lab, k in (("quality>=1", o["qual"] >= 1), ("and n<2.5", o["n"] < 2.5), ("and b/a .2 to .77", (o["ba"] > .2) & (o["ba"] < .77)), ("and z>.01", z > .01)): b = b & k & (src > 0); print(lab, b.sum())
    mb = np.log10(10 ** o["msS"] + 1.33 * 10 ** mh); print("ordinary mass 5,50,95 per cent", np.nanpercentile(mb[b], [5, 50, 95]).round(2), "quality counts", np.bincount(o["qual"][b].astype(int)))
if __name__ == "__main__": main()
