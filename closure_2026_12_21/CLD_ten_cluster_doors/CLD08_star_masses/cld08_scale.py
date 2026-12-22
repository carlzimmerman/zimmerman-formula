#!/usr/bin/env python3
"""CLD08 parts (b) and (c), fixed before any cluster row: how heavy are the stars that hold most of a cluster's light, and how much light lies between the galaxies.
    python3 -I cld08_scale.py -> cld08_scale.out, cld08_scale.json     (about 10 s; reads two galaxy tables, no cluster)
Scale = stellar mass per r-band light (AB, Sun 4.65, h 0.7, living stars and remnants). "Chabrier" = the record's own recipe (Akino et al. 2022: one burst at z 3, solar metals, Chabrier stars)
evaluated with the tables on disk (E-MILES spectra, BaSTI Chabrier mass table). Dynamical values assume a halo model (NFW): in this framework the law's own boost takes part of that place.
kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from astropy.io import fits
from astropy.cosmology import FlatLambdaCDM
from scipy.special import gammaincc, gamma
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE))); X = os.path.join(REPO, "_external_data"); OUT = []; RES = {}; C = FlatLambdaCDM(70, .3); SUN = 4.65
def P(s=""): print(s, flush=True); OUT.append(s)
# ---- the Chabrier single-burst scale and the band shift K_r(z) of an old galaxy, from the tables on disk
from ppxf import ppxf_util as pu
a = np.load(os.path.join(X, "lam2_templates_2026_11_03", "spectra_emiles_9.0.npz")); LAM, TT, AG, ME = (a[k] for k in ("lam", "templates", "ages", "metals")); D10 = 4 * math.pi * 3.085677581491367e19 ** 2; JM = int(np.argmin(abs(ME)))
CH = np.array([[float(q) for q in (l.split()[2], l.split()[3], l.split()[9], l.split()[10])] for l in open(os.path.join(X, "lam9_emiles_bi_basti", "out_mass_CH_BASTI")) if l.startswith("Ch")]); mh = np.unique(CH[:, 0]); CH = CH[CH[:, 0] == mh[np.argmin(abs(mh - .06))]]; CH = CH[np.argsort(CH[:, 1])]
mag = lambda t, b, z=0.: float(np.ravel(pu.mag_spectrum(LAM, t * 3.828e33 / D10, bands=b, redshift=z, quiet=True))[0]); sun = lambda b: float(np.ravel(pu.mag_sun(b, quiet=True))[0])
def ssp(z, zf=3.):
    """(Chabrier M/L_r with remnants, without, K_r, rest g-r) of a solar burst at zf seen at z; the package's shifted magnitude lacks the 1/(1+z) of F_lambda, counted here"""
    t = (C.age(z) - C.age(zf)).value; i = int(np.searchsorted(AG, t)); f = math.log(t / AG[i - 1]) / math.log(AG[i] / AG[i - 1]); it = lambda fn: (1 - f) * fn(TT[:, i - 1, JM]) + f * fn(TT[:, i, JM]); r, g = it(lambda s: mag(s, "SDSS/r")), it(lambda s: mag(s, "SDSS/g")); gs, rs = sun("SDSS/g"), sun("SDSS/r"); fac = 10 ** (-.4 * ((g - .5784 * (g - r) - r) - (gs - .5784 * (gs - rs) - rs)))
    return np.interp(t, CH[:, 1], CH[:, 2]) * fac, np.interp(t, CH[:, 1], CH[:, 3]) * fac, it(lambda s: mag(s, "SDSS/r", z)) - r - 2.5 * math.log10(1 + z) if z else 0., g - r
ZG = [0., .03, .05, .1, .15, .2, .25, .35, .5]; SS = [ssp(z) for z in ZG]; RES["ssp"] = dict(z=ZG, U=[s[0] for s in SS], Ualive=[s[1] for s in SS], K=[s[2] for s in SS], gr=[s[3] for s in SS])
P("Chabrier single burst at z 3, solar: z, M*/L_r with remnants, living stars only, K_r, rest g-r"); [P(f"  {z:.2f}  {s[0]:.2f}  {s[1]:.2f}  {s[2]:+.3f}  {s[3]:.3f}") for z, s in zip(ZG, SS)]
# K_r by a direct integral over the package's own r curve (second route)
fl = open(os.path.join(os.path.dirname(pu.__file__), "examples", "FILTER.RES.txt")).read().split("\n"); i = next(k for k, l in enumerate(fl) if "SDSS/r.dat" in l); n = int(fl[i].split()[0]); W = np.array([[float(q) for q in l.split()[1:3]] for l in fl[i + 1:i + 1 + n]]); k10 = int(np.argmin(abs(AG - 10.))); S = TT[:, k10, JM]
def Kd(z): l = np.linspace(W[0, 0], W[-1, 0], 3000); t = np.interp(l, W[:, 0], W[:, 1]); q = lambda s: np.trapz(np.interp(l / (1 + s), LAM, S) / (1 + s) * t * l, l); return -2.5 * math.log10(q(z) / q(0))
P(f"K_r(0.1), K_r(0.2) by a direct integral: {Kd(.1):+.3f}, {Kd(.2):+.3f} against {SS[3][2]:+.3f}, {SS[5][2]:+.3f}"); RES["K_direct"] = [Kd(.1), Kd(.2)]
# ---- where a cluster's starlight sits: Schechter light function plus the central galaxy
MSTAR, ALPHA, FBCG = -21.7, -1.05, .20; LST = 10 ** (-.4 * (MSTAR - SUN)); x = np.logspace(-3, 1.2, 600); w = x ** (ALPHA + 1) * np.exp(-x) * x / x; w = x * x ** ALPHA * np.exp(-x) * x; w /= w.sum()              # light per ln L
h = fits.open(os.path.join(X, "lam1_dynpop_2026_11_03", "SDSSDR17_MaNGA_JAM_v2.fits"), memmap=True); T1 = h[1].data; c = lambda k, n: np.array(h[k].data[n], float)
lL, ls, Q = c(1, "Lum_tot_MGE"), c(1, "Sigma_Re"), c(1, "Qual"); lL = np.where(lL > 100, np.log10(np.maximum(lL, 1)), lL); ls = np.where(ls > 5, np.log10(np.maximum(ls, 1)), ls); am = np.array(T1["nsa_elpetro_absmag"], float); gr = am[:, 3] - am[:, 4]; ok = (Q >= 1) & np.isfinite(lL) & np.isfinite(ls) & (gr > .70) & (gr < 1.0) & (lL > 9) & (ls > 1.6); mN, mS, mD = c(4, "log_ML_stellar"), c(5, "log_ML_stellar"), c(2, "log_ML_dyn")
ED = np.arange(9.4, 11.5, .2); mid, sg, u1, u2, ud, nn = [], [], [], [], [], []
for a_, b_ in zip(ED[:-1], ED[1:]):
    s = ok & (lL >= a_) & (lL < b_) & np.isfinite(mN) & np.isfinite(mS)
    if s.sum() >= 40: mid.append((a_ + b_) / 2); sg.append(np.median(ls[s])); u1.append(np.median(mN[s])); u2.append(np.median(mS[s])); ud.append(np.median(mD[s])); nn.append(int(s.sum()))
P(f"\nMaNGA red galaxies with good dynamical models: {int(ok.sum())}; lg L_r, lg sigma, lg M*/L_r (NFW halo, two orbit models), lg total M/L"); [P(f"  {m:.1f} n {k:4d}  {s_:.2f}  {p:+.3f} {q:+.3f}  {r:+.3f}") for m, k, s_, p, q, r in zip(mid, nn, sg, u1, u2, ud)]
lx = np.log10(x * LST); sig = np.interp(lx, mid, sg); SB = math.log10(280.); avg = lambda f, fb: math.log10((1 - FBCG) * float((w * 10 ** f).sum()) + FBCG * 10 ** fb)
P(f"light-weighted dispersion of the satellites: {10 ** float((w * sig).sum()):.0f} km/s; the central galaxy taken at 280 km/s with {FBCG:.0%} of the light")
U1 = SS[3][0]; SAL = .24; SC = {}
SC["dynamics, ATLAS3D relation"] = avg(SAL - .12 + .35 * (sig - math.log10(130)), SAL - .12 + .35 * (SB - math.log10(130)))
SC["dynamics, Posacki relation (lenses + ATLAS3D)"] = avg(SAL - .06 + .38 * (sig - math.log10(200)), SAL - .06 + .38 * (SB - math.log10(200)))
jam = .5 * (np.array(u1) + np.array(u2)); SC["dynamics, MaNGA on disk, straight against the Chabrier burst"] = avg(np.interp(lx, mid, jam), float(np.interp(SB, sg, jam))) - math.log10(U1)
SC["compact early types, dynamics and lines (Conroy et al. 2013 as written in Kravtsov et al. 2018, a 0.13, b 0.9)"] = avg(.13 + .9 * (sig - math.log10(130)), .13 + .9 * (SB - math.log10(130)))      # printed only: compact galaxies, not in the mean
line = lambda s: np.clip(.301 * (s - math.log10(130)) / math.log10(300 / 130), 0, .35)
SC["spectral lines, inside R_e/8 (Conroy & van Dokkum type)"] = avg(.04 + line(sig), .04 + float(line(SB))); gl = lambda s: np.log10(1 + .35 * (10 ** line(s) - 1)); SC["spectral lines, whole galaxy (heavy stars in the centre only, van Dokkum et al. 2017)"] = avg(.04 + gl(sig), .04 + float(gl(np.array(SB))))
P("\nstar mass over Chabrier, dex, averaged over a cluster's light"); [P(f"  {k:85s} {v:+.3f}") for k, v in SC.items()]
v = [q for k, q in SC.items() if not k.startswith("compact")]; dyn = [np.mean(v[:2]), v[2]]; lin = v[3:]; cen = float(np.mean([np.mean(dyn), np.mean(lin)])); half = abs(np.mean(dyn) - np.mean(lin)) / 2; P(f"  mean of dynamics {np.mean(dyn):+.3f} and lines {np.mean(lin):+.3f}: {cen:+.3f}, half their difference {half:.3f}")
RES["scale"] = SC; RES["scale_mean"] = cen; RES["scale_half"] = float(half)
b05 = SS[-1][0]; P(f"on this burst scale (z 0.5: {b05:.2f}) the framework's inner lens row SQM1 (Chabrier 2.94 x 1 to 1.26 canonical, 1 to 1.20 alt) asks for {math.log10(2.94 / b05):+.2f} to {math.log10(2.94 * 1.26 / b05):+.2f} / {math.log10(2.94 * 1.20 / b05):+.2f}")
g_ = lambda lM, R_: 4.30091e-6 * 10 ** lM / 2 / R_ ** 2 * 3.24078e-14; bo = [.5 * (1 + math.sqrt(1 + 4 * a0 / g_(11.28, 5.))) for a0 in (9.3603e-11, 1.1312e-10)]; P(f"a typical galaxy (1.9e11 Sun, 5 kpc): the law's boost at R_e is x {bo[0]:.2f} / {bo[1]:.2f}; the halo in the NFW fits carries {100 * (1 - 10 ** (np.median(jam) - np.median(ud))):.0f} % inside R_e: the two take about the same share, so the star masses are close in either reading")
P("framework's own rows, over Chabrier as each lane defines it: Euclid Q1 lenses SQM1 0 to +0.10 (canonical), 0 to +0.08 (alt); KiDS early types EMR1 +0.28 to +0.36 / +0.20 to +0.28 on GAMA's masses; X-ray ellipticals EIM1 pass their line (0.15) from about +0.03 and reach zero near +0.25 over Kroupa")
# ---- light between galaxies: share of (central + satellites) that a model magnitude misses, inside R500, 1e14 to 5e14
IC = {"record (Akino: central galaxy x 1.3 to 1.4 inside 100 kpc)": .07, "Kravtsov 2018: central with envelope 33 % of all, against Akino's 19 %": .81 / .67 - 1, "Kluge 2021: central + envelope 28 %": .81 / .72 - 1, "Gonzalez 2013: central + envelope 33 % at these masses": .81 / .67 - 1, "Zhang 2019 (DES stack): central + envelope 44 % inside 1 Mpc": .81 / .56 - 1, "Furnell 2021 (HSC, z 0.1-0.5): envelope about 24 % of all light, part of it already in the model magnitude": .5 * .24 / .76, "Montes & Trujillo 2018 (massive, z 0.3-0.6): 7 %": .07}
P("\nlight between galaxies over (central + satellites):"); [P(f"  {k:115s} {v:.2f}") for k, v in IC.items()]; q = np.array(list(IC.values())[1:]); P(f"  published median {np.median(q):.2f}, range {q.min():.2f} to {q.max():.2f}; shift against the record's 0.07: {math.log10((1 + np.median(q)) / 1.07):+.3f} dex"); RES["icl"] = IC
json.dump(RES, open(os.path.join(HERE, "cld08_scale.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "cld08_scale.out"), "w").write("\n".join(OUT) + "\n")
