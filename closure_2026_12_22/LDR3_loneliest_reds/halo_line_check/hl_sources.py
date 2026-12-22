"""LDR3 halo-line check: halo mass of red (quenched, early-type) central or isolated galaxies against star mass from published work. Every number below was read from the paper named beside it. Each source gives log virial mass (solar masses) at given log star mass (solar masses, Chabrier or Kroupa), whether it is the log of a mean mass or a mean log, its spread where the paper has one, and the kind of galaxy it stands for. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import numpy as np; from hl_lib import tovir, LBM
H7 = np.log10(.7); MM_ = np.linspace(10.5, 15.8, 1061)
def hmf():
    """halos per dex of M200m (h^-1 solar masses) at z = 0.1, Tinker et al. 2008"""
    from colossus.cosmology import cosmology; from colossus.lss import mass_function; cosmology.setCosmology("planck15", persistence=""); return mass_function.massFunction(10 ** MM_, .1, mdef="200m", model="tinker08", q_out="dndlnM")
def invert(mstar, sig, fred, kind="mean"):
    """from log star mass (h^-2) at given log halo mass (h^-1), its spread, and the red share: log of the mean halo mass, mean log and spread at fixed star mass, at LBM + 2 log h"""
    n = hmf() * fred(MM_); ms, s = mstar(MM_), np.broadcast_to(sig(MM_), MM_.shape); o = []
    for x in LBM + 2 * H7: w = n * np.exp(-.5 * ((x - ms) / s) ** 2) / s; w = w / w.sum(); m = (w * MM_).sum(); o.append((np.log10((w * 10 ** MM_).sum()), m, np.sqrt((w * (MM_ - m) ** 2).sum())))
    return np.array(o).T
def sources():
    S = {}
    # Mandelbaum, Wang, Zu et al. 2016 (arXiv 1509.06762), Table B1 with Table 1: red locally brightest galaxies (r-band brightest in 1 Mpc and 1000 km/s), SDSS lensing, log <M200m> in h^-1, corrected by the authors to all red centrals; h = 0.673
    v = np.array([12.17, 12.14, 12.50, 12.89, 13.25, 13.63, 14.05]) - np.log10(.673); e = np.array([.21, .13, .045, .04, .03, .03, .05])
    for n, x in (("Mandelbaum+ 2016 lensing, red (kcorrect masses)", [10.28, 10.58, 10.86, 11.10, 11.29, 11.48, 11.68]), ("Mandelbaum+ 2016 lensing, red (MPA/JHU masses)", [10.39, 10.70, 10.97, 11.20, 11.38, 11.56, 11.75])): S[n] = dict(x=np.array(x), y=tovir(v, "200m"), e=e, kind="mean", of="centrals")
    # Mandelbaum, Seljak et al. 2006 (astro-ph/0511164), Table 3: early types, central halo mass within 180 times the mean density, h^-1; 95 per cent ranges halved; Kroupa star masses, h = 0.7
    m = np.array([4.2, 4.9, 14.1, 34, 158, 716]); up, dn = np.array([6.63, 4.7, 5.6, 10, 37, 123]), np.array([3.67, 3.2, 5.3, 9, 33, 190]); S["Mandelbaum+ 2006 lensing, early types"] = dict(x=np.log10(np.array([1.5, 3.0, 5.8, 11.2, 21.3, 39.6]) * 1e10), y=tovir(np.log10(m * 1e11) - H7, "180m"), e=(up + dn) / 4 / m / np.log(10), kind="mean", of="centrals")
    # Zu & Mandelbaum 2015 (arXiv 1505.02781) Table 2 with 2016 (arXiv 1509.06758) Table 2, halo quenching, fixed case: clustering and lensing in SDSS; M200m h^-1, star masses h^-2 (MPA/JHU, Chabrier). The bracket is read as a power of ten, as in Behroozi et al. 2010: as a power of e it would put 10^12 of stars in halos of 10^14 and miss their own Figure 16
    ms = np.linspace(8., 13.5, 4000); u = 10 ** (ms - 10.31); lM = 12.10 + .33 * np.log10(u) + u ** .42 / (1 + u ** -1.21) - .5; f = lambda M: np.interp(M, lM, ms); r = invert(f, lambda M: (.50 - .04 * np.maximum(M - 12.10, 0)) / np.log(10), lambda M: 1 - np.exp(-(10 ** (M - 12.25)) ** .42)); S["Zu & Mandelbaum 2016 halo model, red centrals"] = dict(x=LBM, y=tovir(r[0] - H7, "200m"), ylog=tovir(r[1] - H7, "200m"), sd=r[2], kind="mean", of="centrals")
    # More, van den Bosch et al. 2011 (arXiv 1003.3203) Table 3, red centrals: satellite speeds; M200m h^-1; Bell et al. 2003 star masses with Kroupa correction, h^-2
    f = lambda M: 10.63 + 3.44 * (M - 11.94) - (3.44 - .29) * np.log10(1 + 10 ** (M - 11.94)); r = invert(f, lambda M: .19, lambda M: np.clip(.45 + .61 * (M - 12), 0, 1)); S["More+ 2011 satellite speeds, red centrals"] = dict(x=LBM, y=tovir(r[0] - H7, "200m"), ylog=tovir(r[1] - H7, "200m"), sd=r[2], kind="mean", of="centrals")
    # Rodriguez-Puebla et al. 2015 (arXiv 1408.5407), red centrals: number, clustering; virial mass, solar masses, h = 0.7, Chabrier
    g = lambda x: 6.026 * np.log10(1 + np.exp(x)) ** .303 / (1 + np.exp(10 ** np.clip(-x, None, 2.5))) - np.log10(10 ** (-2.858 * x) + 1); f = lambda M: 11.367 - 2.143 + g(M - H7 - 11.367) - g(np.array(0.)) + 2 * H7; r = invert(f, lambda M: .136, lambda M: 1 / (1.032 + .688 / 10 ** (M - H7 - 12))); S["Rodriguez-Puebla+ 2015 HOD, red centrals"] = dict(x=LBM, y=r[0] - H7, ylog=r[1] - H7, sd=r[2], kind="mean", of="centrals")
    # Bilicki et al. 2021 (arXiv 2101.06010) Table 3, red: KiDS-1000 lensing of the bright photometric sample, z 0.1 to 0.5; M h^-1, stars h^-2, Chabrier
    f = lambda M: 10.39 + 5.0 * (M - 11.74) - (5.0 - .47) * np.log10(1 + 10 ** (M - 11.74)); r = invert(f, lambda M: .064, lambda M: 1. + 0 * M); S["Bilicki+ 2021 KiDS lensing, red"] = dict(x=LBM, y=tovir(r[0] - H7, "200m"), ylog=tovir(r[1] - H7, "200m"), sd=r[2], kind="mean", of="centrals")
    # Wojtak & Mamon 2013 (arXiv 1207.1647) Table 2, red isolated hosts: satellite speeds in SDSS; isolated = brighter by 1.505 mag than all within 1 Mpc and 1500 km/s; M100c, solar masses, Chabrier
    S["Wojtak & Mamon 2013 satellite speeds, red isolated"] = dict(x=np.array([10.30, 10.63, 10.88, 11.12, 11.37, 11.62]), y=tovir([12.26, 12.40, 12.58, 12.87, 13.19, 13.68], "100c"), e=np.array([.12, .065, .04, .05, .085, .23]), kind="log", of="isolated")
    # Dutton et al. 2010 (arXiv 1004.4626) eq. 3 and Table 2, early types: lensing and satellite speeds put together; M200c h^-1, stars h^-2; +-0.27 dex is their 2 sigma in level
    x = LBM + 2 * H7; t = 10 ** (x - 10.8); S["Dutton+ 2010 compilation, early types"] = dict(x=LBM, y=tovir(x + 1.97 - .15 * np.log10(t) + (.85 + .15) / 2 * np.log10(.5 + .5 * t ** 2) - H7, "200c"), kind="mean", of="centrals")
    # Velander et al. 2014 (arXiv 1304.4265) eq. 11, red: CFHTLenS lensing at z 0.2 to 0.4; M200c, h = 0.7 units, one power law; h70 units are solar masses at h = 0.7; the fit starts at 2e10
    S["Velander+ 2014 CFHTLenS lensing, red"] = dict(x=LBM, y=tovir(np.log10(1.43e13) + 1.36 * (LBM - np.log10(2e11)), "200c"), kind="mean", of="centrals")
    # Wang, W., Li, X. et al. 2021 (arXiv 2104.05355) eq. 7 and Table 2, red isolated centrals (brightest within 1 Mpc and 1000 km/s): HSC lensing; M200c; star mass with the faint outskirts added
    M = np.linspace(10.5, 15.5, 1000) - 12.14; X = 10.51 + np.log10(2 / (10 ** (-1.69 * M) + 10 ** (-.39 * M))); S["Wang+ 2021 HSC lensing, red isolated centrals"] = dict(x=LBM, y=tovir(np.interp(LBM, X, M + 12.14), "200c"), kind="mean", of="centrals")
    # Zhang, Wang, Luo et al. 2022 (arXiv 2112.04777), lensing and satellite speeds of SDSS group centrals (MPA/JHU masses): quiescent mean mass taken by us from their masses of all and of star-forming centrals and their counts (M200m, solar masses)
    n, ns = np.array([48753, 105577, 106125, 14946.]), np.array([33826, 47759, 22099, 749.]); f = ns / n; T, F = 10 ** np.array([11.82, 12.19, 12.62, 13.32]), 10 ** np.array([11.56, 11.89, 12.01, 12.47]); S["Zhang+ 2022 lensing and speeds, quiescent (derived)"] = dict(x=np.array([10.15, 10.64, 11.09, 11.47]), y=tovir(np.log10((T - f * F) / (1 - f)), "200m"), e=np.array([.08, .04, .025, .03]), kind="mean", of="centrals")
    return S
def at_bins(s):
    """target at LBM: straight lines between the points, end slopes kept"""
    x, y = s["x"], s["y"]; t = np.interp(LBM, x, y); lo, hi = LBM < x[0], LBM > x[-1]; t[lo] = y[0] + (LBM[lo] - x[0]) * (y[1] - y[0]) / (x[1] - x[0]); t[hi] = y[-1] + (LBM[hi] - x[-1]) * (y[-1] - y[-2]) / (x[-1] - x[-2]); return t
if __name__ == "__main__":
    for n, s in sources().items(): t = at_bins(s); q = np.interp([10.45, 10.75, 11., 11.2, 11.4, 11.6], LBM, t); k = (LBM > 10.6) & (LBM < 11.6); print(f"{n:52s} {s['kind']:4s} " + " ".join(f"{v:.2f}" for v in q) + f"  slope {np.polyfit(LBM[k], t[k], 1)[0]:.2f}" + ("  spread " + " ".join(f"{v:.2f}" for v in np.interp([10.45, 11., 11.4], LBM, s["sd"])) if "sd" in s else ""))
