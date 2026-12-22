"""WFI8: published halo masses of red and blue central galaxies on one star-mass scale (Chabrier, H0 70). No measurement: every number below was read in the paper named beside it.
Ratios are log10 (blue / red), in each paper's own halo definition. kappa = 1/2, 5.41 and L* are FITTED; information only."""
import os
import numpy as np
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; X = np.array([10.75, 11.05, 11.4]); out = []; H2 = -2 * np.log10(.7)      # h^-2 units to H0 70: +0.31
say = lambda t: (print(t), out.append(t))
f = lambda v, e=None: " ".join("   --        " if not np.isfinite(a) else f"{a:+.2f}" + ("" if e is None else f" +- {b:.2f}") for a, b in zip(v, e if e is not None else v))
def line(x, y, e, xs=X, over=.1):
    """straight line between a paper's own points; nothing beyond the last point by more than 0.1 dex"""
    x, y, e = map(np.array, (x, y, e)); j = np.clip(np.searchsorted(x, xs) - 1, 0, len(x) - 2); t = (xs - x[j]) / (x[j + 1] - x[j]); ok = (xs > x[0] - over) & (xs < x[-1] + over)
    return np.where(ok, y[j] + t * (y[j + 1] - y[j]), np.nan), np.where(ok, np.sqrt(((1 - t) * e[j]) ** 2 + (t * e[j + 1]) ** 2), np.nan)
def pair(r, b): return b[0] - r[0], np.hypot(r[1], b[1])
say(f"blue over red halo mass, log10, at log star mass {X} (Chabrier, H0 70)")
say("SPEEDS OF COMPANIONS")
# our own outputs: WFI2 second_program_a8/first_output.txt, area 2720, speeds on the sky and errors in ln
R = np.array([[168.9, 212.6, 306.2], [169.0, 217.5, 332.8], [186.1, 229.2, 326.2]]); RE = np.array([[.035, .026, .037], [.028, .022, .027], [.035, .022, .024]]); B = np.array([[123.1, 165.4, 183.5], [145.1, 156.4, 214.7], [157.9, 183.7, 200.0]]); BE = np.array([[.048, .098, .113], [.046, .049, .115], [.052, .060, .093]])
q = 2 * np.log(B / R); v = 4 * (BE ** 2 + RE ** 2); m = (q / v).sum(0) / (1 / v).sum(0); e = (1 / v).sum(0) ** -.5
say("  ours, (speed blue / speed red)^2          " + " ".join(f"{np.exp(a):.2f} +- {np.exp(a) * b:.2f}" for a, b in zip(m, e))); O, OE = 1.54 * m / np.log(10), 1.54 * e / np.log(10)
say("  ours, as halo mass with M ~ speed^3.08    " + f(O, OE) + "   (slope from Zhang et al. 2022; the lane's single number is -0.46 [-0.49, -0.42])")
# Sohn et al. 2020, Tables 5 and 7 (star-mass range of the blue ones not given)
d = (.25 * X - .49) - (.33 * X - 1.25); say("  Sohn 2020, (speed blue / speed red)^2     " + " ".join(f"{10 ** (2 * a):.2f}" for a in d) + "   (paper: about 0.1 dex in speed)")
for n, r, b in (("Rines slope   ", (1.05, 1.66), (.79, 4.05)), ("Abdullah slope", (.96, 2.90), (.73, 5.08))): say(f"  Sohn 2020, halo mass, {n}      " + f((b[0] - r[0]) * X + b[1] - r[1]) + "   (paper: about 0.4 dex)")
# Wojtak & Mamon 2013, Table 2, M200c, Chabrier, H0 70, bin middles
r = line([10.25, 10.625, 10.875, 11.125, 11.375, 11.65], [12.19, 12.34, 12.51, 12.78, 13.04, 13.60], [.115, .06, .04, .045, .095, .195]); b = line([9.75, 10.25, 10.75], [11.76, 11.99, 12.30], [.26, .085, .08]); W = pair(r, b); say("  Wojtak & Mamon 2013, bins                 " + f(*W)); say("    beyond their blue bins, their blue law  " + f(12.0 + .66 * (X - 10.3) - r[0]) + "   (information)")
# Zhang et al. 2022, Table 1: star-forming against ALL centrals (contains the star-forming ones), M200m
xs, xt = [10.61, 11.03, 11.43], [10.64, 11.09, 11.47]; ZS = pair(line(xt, [12.19, 12.62, 13.32], [.02, .02, .03]), line(xs, [11.89, 12.01, 12.47], [.04, .045, .30])); ZL = pair(line(xt, [12.20, 12.59, 13.37], [.04, .03, .02]), line(xs, [11.92, 12.03, 12.45], [.065, .085, .285]))
say("  Zhang 2022, star-forming / ALL, speeds    " + f(*ZS) + "   (red alone lies above all, so blue / red is lower still)")
def rest(tot, sf, fr): return np.log10(10. ** sf / ((10. ** tot - fr * 10. ** sf) / (1 - fr)))
fr = np.array([.45, .21, .05]); say("    with the rest counted as red            " + f([rest(a, b, c) for a, b, c in zip([12.19, 12.62, 13.32], [11.89, 12.01, 12.47], fr)]) + "   at 10.6, 11.05, 11.45 (worked out here from their counts)")
# More et al. 2011, Table 3: mean log halo mass at fixed star mass, worked out here with the halo numbers of the simulation
cat = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "_external_data", "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin")
DT = np.dtype([('id', 'i8'), ('descid', 'i8'), ('upid', 'i8'), ('flags', 'i4'), ('updist', 'f4'), ('pos', 'f4', 6), ('vmp', 'f4'), ('lvmp', 'f4'), ('mp', 'f4'), ('m', 'f4'), ('v', 'f4'), ('r', 'f4'), ('rank1', 'f4'), ('rank2', 'f4'), ('ra', 'f4'), ('rarank', 'f4'), ('A_UV', 'f4'), ('sm', 'f4'), ('icl', 'f4'), ('sfr', 'f4'), ('obs_sm', 'f4'), ('obs_sfr', 'f4'), ('obs_uv', 'f4'), ('empty', 'f4')]); D = np.memmap(cat, DT, "r"); P = []
for i in range(0, len(D), 2000000): x = D[i:i + 2000000]; x = np.array(x[(x["upid"] == -1) & (x["m"] > 3e10) & ((x["flags"] & 16) == 0)]); P.append(np.c_[x["m"], x["obs_sm"], x["obs_sfr"], x["sm"]])
P = np.concatenate(P); lh = np.log10(P[:, 0]); ho, ed = np.histogram(lh, np.arange(10.5, 15.2, .05)); hc = (ed[1:] + ed[:-1]) / 2      # log M / (Msun/h)
def more(t, col, xs):
    """mean of log M and log of mean M at fixed star mass; xs in h^-2 Msun, Kroupa"""
    m0, m1, g1, g2, s, f0, af = t; y = m0 + g1 * (hc - m1) - (g1 - g2) * np.log10(1 + 10 ** (hc - m1)); fr_ = np.clip(f0 + af * (hc - 12), 0, 1); w = ho * (fr_ if col == "red" else 1 - fr_)[None] * np.exp(-.5 * ((np.asarray(xs)[:, None] - y) / s) ** 2); return (w * hc).sum(1) / w.sum(1), np.log10((w * 10 ** hc).sum(1) / w.sum(1))
xm = X - H2 + .04; md = {"red": (10.63, 11.94, 3.44, .29, .19), "blue": (9.42, 11.29, 3.21, .98, .15)}; lo = {"red": (10.12, 11.42, 2.44, .15, .16), "blue": (8.36, 10.57, 2.32, .48, .08)}; hi = {"red": (10.97, 12.29, 4.49, .44, .22), "blue": (10.68, 11.98, 4.37, 1.31, .27)}
mid = [more(md["blue"] + (.45, .61), "blue", xm)[k] - more(md["red"] + (.45, .61), "red", xm)[k] for k in (0, 1)]
say("  More 2011, from their middle values       " + f(mid[0]) + "   mean of log; log of mean " + f(mid[1])); say("    (the paper: no difference below 10^10.5 h^-2 = 10.77 on our scale; red heavier above. Its fit parameters are strongly linked, so no error can be worked out here)")
say("LIGHT BENDING")
# Mandelbaum et al. 2016, Table 3 (Appendix B), log mean M200m, Chabrier, stellar masses with h = 0.673
sh = 2 * np.log10(.673 / .7); r = line(np.array([10.58, 10.86, 11.10, 11.29, 11.48]) + sh, [12.14, 12.50, 12.89, 13.25, 13.63], [.13, .045, .04, .03, .03]); b = line(np.array([10.56, 10.85, 11.10, 11.28, 11.47]) + sh, [11.73, 12.15, 12.61, 12.69, 12.79], [.15, .09, .105, .22, .72]); M = pair(r, b); say("  Mandelbaum 2016                           " + f(*M))
sh = -.04; r = line(np.log10(np.array([3., 5.8, 11.2, 21.3, 39.6]) * 1e10) + sh, np.log10([4.9, 14.1, 34, 158, 716]), [.18, .09, .062, .05, .05]); b = line(np.log10(np.array([3., 5.8, 11.2, 21.3, 39.6]) * 1e10) + sh, np.log10([6.1, 14, 13, 34, 180]), [.145, .125, .20, .20, .60]); say("  Mandelbaum 2006, early and late types      " + f(*pair(r, b)) + "   (same sky as 2016, superseded by it)")
say("  Zhang 2022, star-forming / ALL, light     " + f(*ZL))
xb = np.log10(4.27e10); v_ = np.log10(26.8 / 26.3) + 1.36 * np.log10(5.64 / 4.27); say(f"  Velander 2014, at {xb:.2f}: {v_:+.2f} +- {np.hypot(10.6 / 26.8, 3.05 / 26.3) / np.log(10):.2f}; their two laws at 10.75, 11.05 " + f(np.log10(.84 / 1.43) + (.98 - 1.36) * (X[:2] - np.log10(2e11))))
s_ = np.log(18.7 / 6.6) / np.log(6.17 / 2.14); lr = np.log10(18.7) + s_ * np.log10(4.17 / 6.17); say(f"  Hudson 2015, z 0.28, at {np.log10(4.17e10):.2f}: {np.log10(16.0) - lr:+.2f} +- {np.hypot(4.1 / 16.0, 1.6 / 18.7) / np.log(10):.2f}; z 0.48: {np.log10(14.2) - (np.log10(14.2) + np.log(14.2 / 9.3) / np.log(5.89 / 2.0) * np.log10(4.17 / 5.89)):+.2f} +- {np.hypot(2.8 / 14.2, 1.3 / 14.2) / np.log(10):.2f}; their offset over all masses {np.log10(1.22):+.2f} +- {.13 / 1.22 / np.log(10):.2f}")
say("DIFFERENCE FROM OURS, in joined errors, at the three masses")
for n, (a, b) in (("Wojtak & Mamon 2013", W), ("Mandelbaum 2016", M)): say(f"  {n:22s} against ours by class " + f((a - O) / np.hypot(b, OE)) + " | against -0.46 " + f((a + .46) / np.hypot(b, .035)))
say("MEAN HALO MASS OF ALL CENTRALS, log10 M / Msun")
h = .678; lm = np.log10(np.maximum(P[:, 1], 1)); sf = P[:, 2] / np.maximum(P[:, 1], 1) > 1e-11; um = lambda k: [np.log10(P[k & (abs(lm - x) < .1), 0].mean() / h) for x in X]; al = np.ones(len(lm), bool)
u = np.array(um(al)); say("  UniverseMachine, centrals, observed star mass, virial mass, log of mean: all " + f(u) + "; quenched " + f(um(~sf)) + "; star-forming " + f(um(sf)) + "; star-forming / quenched " + f(np.array(um(sf)) - um(~sf)))
say("    mean of log, all: " + f([np.log10(P[abs(lm - x) < .1, 0]).mean() - np.log10(h) for x in X]))
z1, z2 = line(xt, [12.20, 12.59, 13.37], [.04, .03, .02]), line(xt, [12.19, 12.62, 13.32], [.02, .02, .03]); say("  Zhang 2022, M200m, light                  " + f(*z1)); say("  Zhang 2022, M200m, speeds set by light    " + f(*z2))
d = line(np.array([10.3, 10.5, 10.7, 10.9, 11.1, 11.3]) + H2, np.array([12.04, 12.24, 12.44, 12.84, 13.22, 13.79]) - np.log10(.7), [.105, .09, .085, .095, .08, .055]); say("  DESI DR1 clustering and light (2609.04351), M200m " + f(*d))
say("  Sohn 2020, speeds with cluster relation   " + f(1.09 * X + 1.13) + " (Rines), " + f(1.00 * X + 2.41) + " (Abdullah)")
say("  less UniverseMachine: Zhang light " + f(z1[0] - u) + "; Zhang speeds " + f(z2[0] - u) + "; DESI " + f(d[0] - u) + "   (M200m lies about 0.05 dex above the virial mass, not taken off)")
say("THE LAW ON STARS ALONE: baryons over stars that the companions' speeds and the light ask for")
# Ma et al. 2025, Table 1, share of stars in all ordinary matter, a0 = 1.2e-10; here also moved to our a0 (in the weak-pull limit the need goes as 1 / a0)
for n, x, g, s in (("all centrals", (10.64, 11.09, 11.47), (.35, .30, .06), (.29, .25, .08)), ("star-forming", (10.61, 11.03, 11.43), (.59, .75, .44), (.52, .77, .19))):
    g, s = 1 / np.array(g), 1 / np.array(s); say(f"  Ma 2025, {n}, at " + " ".join(f"{a:.2f}" for a in x) + ": light " + " ".join(f"{a:.1f}" for a in g) + "; speeds " + " ".join(f"{a:.1f}" for a in s) + "; speeds at our a0, canonical " + " ".join(f"{a * 1.2e-10 / A0['canonical']:.1f}" for a in s) + ", alt " + " ".join(f"{a * 1.2e-10 / A0['alt']:.1f}" for a in s))
say("STAR-MASS SCALE, heavier normal mix of stars at higher central speed, log10 per galaxy")
dl = np.log10(200 / 140); say(f"  red at 200 km/s against blue at 140 km/s: Cappellari 2013 {.35 * dl:+.2f}; Li 2017, each kind on its own line {(-1.086 + .457 * np.log10(200)) - (-1.364 + .596 * np.log10(140)):+.2f} (STARLIGHT), {(-1.399 + .591 * np.log10(200)) - (-1.506 + .638 * np.log10(140)):+.2f} (pPXF)")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "wfi8_convert.out"), "w").write("\n".join(out) + "\n")
