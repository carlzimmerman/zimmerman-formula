"""HGR1 grading. Criteria b02a072d8b. Inputs are typed from the papers' own pages (SOURCES.md). kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys
from hgr1_lib import *
OUT = open(os.path.join(HERE, "hgr1.out"), "w")
def P(*a): s = " ".join(str(x) for x in a); print(s); OUT.write(s + "\n")
ZS, KTS, PRIM = (.1, .3, 1.), (.15, .25, .35), (.25, .3)
# ---- known answers
P("KA1 band emissivity, no metals, 0.3 keV: %.3e against CFG580's 7.31e-25 (%.1f %%)" % (lam(.3, 0), 100 * (lam(.3, 0) / 7.31e-25 - 1)))
a = [L_least(.8 * 10 ** 10.8, 100, k, Z) for Z in ZS for k in (.10, .13)]; b = [3.5e39, 1.1e40, 9.8e39, 2.9e40, 3.2e40, 9.5e40]
P("    CFG580's six uniform spheres, worst ratio %.3f" % max(max(x / y, y / x) for x, y in zip(a, b)))
r = np.linspace(0, 250, 200001); ka2 = 1.2 * nH_uniform(4e11, 250) ** 2 * lam(*PRIM) * trap(4 * math.pi * (r * KPC) ** 2, r * KPC) / L_least(4e11, 250, *PRIM) - 1; P("KA2 least light, sum against formula: %.1e" % ka2)
# KA3: He & Li (2601.16499): L 10-200 kpc 5e39, kT 0.23, solar, beta 0.52, rc 8.7 -> their own 2e10 inside 10-200 kpc
def shell(L, b, rc, kT, Z, a1, a2):
    r, s = shape(b, rc, a2); k = r >= a1; w = 4 * math.pi * (r * KPC) ** 2; n0 = math.sqrt(L / (1.2 * lam(kT, Z) * trap((w * s ** 2)[k], r[k] * KPC))); return 1.4 * MP * n0 * trap((w * s)[k], r[k] * KPC) / MSUN
m = shell(5e39, .52, 8.7, .23, 1., 10, 200); P("KA3 He & Li: %.2e against their 2e10 (%+.0f %%)" % (m, 100 * (m / 2e10 - 1)))
def annulus(L, b, rc, kT, Z, a1, a2, Rmax=3000.):   # same, light read as a projected ring, gas in the shell a1 to a2
    r, s = shape(b, rc, Rmax); c = lambda a: np.where(r > a, np.sqrt(np.clip(1 - (a / np.maximum(r, 1e-9)) ** 2, 0, None)), 0); f = c(a1) - c(a2); w = 4 * math.pi * (r * KPC) ** 2
    n0 = math.sqrt(L / (1.2 * lam(kT, Z) * trap(w * s ** 2 * f, r * KPC))); r, s = shape(b, rc, a2); k = r >= a1; return 1.4 * MP * n0 * trap((4 * math.pi * (r * KPC) ** 2 * s)[k], r[k] * KPC) / MSUN
P("    why: light read as a projected ring %.2e; that and iron on the newer solar scale (0.68 of the old) %.2e; their own range is 0.6 to 3.2e10" % (annulus(5e39, .52, 8.7, .23, 1., 10, 200), annulus(5e39, .52, 8.7, .23, .68, 10, 200)))
Lmix = (8070 * 2.3e40 + 17466 * 6.2e40) / (8070 + 17466); m = M_beta(Lmix, 215, .37, 6, .18, .3, 396); P("KA3b 2511.17313, log 11.0 to 11.25, red and blue together, 0.18 keV, 0.3 solar, inside 396 kpc: %.2e against their 0.057 x 4.2e12 = 2.39e11 (%+.0f %%)" % (m, 100 * (m / 2.39e11 - 1)))
# ---- need
NEED = {"canonical": {11.0: (2.98, 1.94, 4.26), 11.2: (3.68, 2.30, 5.33)}, "alt": {11.0: (2.47, 1.56, 3.48), 11.2: (3.07, 1.87, 4.51)}}
BLUE = {"canonical": (-.145, -.77, .915), "alt": (-.275, -.81, .645)}
def need(f, i, lm): t = min(max((lm - 11.0) / .2, 0), 1); return NEED[f][11.0][i] * (1 - t) + NEED[f][11.2][i] * t
def frac(Rap, R): return 1 - max(1 - (Rap / R) ** 2, 0) ** 1.5 if Rap < R else 1.
# ---- class L: eROSITA stacks (2411.19945 table 3), light inside R500c; aperture in kpc from 2511.17313
ST = {"red 11.1": (11.1, 6.2e40, .8e40, .37, 1, 215), "red 11.35": (11.35, 3.0e41, .2e41, .35, 4, 295), "blue 11.1": (11.1, 2.3e40, 1.5e40, .40, 5, 215), "blue 11.3": (11.3, 4.0e40, 2.4e40, .40, 5, 295)}
P("\nCLASS L. Hot gas inside 250 kpc over star mass. 'profile' = the measured shape; 'most' = 2-sigma upper light spread evenly (least light per mass)")
for nm, (lm, L, e, bt, rc, Rap) in ST.items():
    P(f"  {nm}: L {L:.1e} +- {e:.1e}")
    for Z in ZS: P("     metals %.1f: " % Z + ";  ".join("%.2f keV profile %.2f, most %.2f" % (k, M_beta(L, Rap, bt, rc, k, Z, 250) / 10 ** lm, M_most((L + 2 * e) / frac(Rap, 250), 250, k, Z) / 10 ** lm) for k in KTS))
    P("     inside 160 kpc, primary, profile %.2f" % (M_beta(L, Rap, bt, rc, *PRIM, 160) / 10 ** lm))
for f in A0:
    P(f"\n[{f}]")
    lm, L, e, bt, rc, Rap = ST["red 11.1"]
    for d in (0, -.15, .15):
        M = 10 ** (lm + d); line, best = need(f, 1, lm + d) - .5, need(f, 0, lm + d)
        c = {(k, Z): M_most((L + 2 * e) / frac(Rap, 250), 250, k, Z) / M for k in KTS for Z in ZS}; short = sum(v < line for v in c.values())
        P("  red 11.1, star mass %+.2f dex: need %.2f, red line %.2f; primary profile %.2f = %.0f %% of the need; most, primary %.2f; corners that rule the line out %d of 9%s" % (d, best, line, M_beta(L, Rap, bt, rc, *PRIM, 250) / M, 100 * M_beta(L, Rap, bt, rc, *PRIM, 250) / M / best, c[PRIM], short, "" if short == 9 else "; open at " + ", ".join("%.2f keV / %.1f solar (%.2f)" % (*k, v) for k, v in c.items() if v >= line)))
    v = v_law(10 ** lm * (1 + best), f); P("  law speed with the need %.0f km/s, gas at %.2f / %.2f / %.2f keV for s 1.5 / 2 / 3" % ((v,) + tuple(kT_of(v, s) for s in (1.5, 2, 3))))
    Mg = need(f, 0, lm) * 10 ** lm; P("  the needed gas, %.1e Msun: least light %.1e erg/s (primary), %.1f times the light seen; with the measured shape %.1f times" % (Mg, L_least(Mg, 250, *PRIM) * frac(Rap, 250), L_least(Mg, 250, *PRIM) * frac(Rap, 250) / L, (Mg / M_beta(L, Rap, bt, rc, *PRIM, 250)) ** 2))
    P("  staying power: cooling time spread evenly %.1f / %.1f / %.1f Gyr at 0.1 / 0.3 / 1 solar, 0.25 keV" % tuple(t_cool(Mg, 250, .25, Z) for Z in ZS))
    # post hoc: temperature that holds the measured shape up in the law's own field
    for lab, Ngas in (("with the measured gas", .9), ("with the needed gas", best)):
        v = v_law(10 ** 11.1 * (1 + Ngas), f); k = kT_of(v, 3 * bt); P("  post hoc, %s: the measured slope %.2f needs %.2f keV; gas then %s (0.1 / 0.3 / 1 solar), 2-sigma upper %s" % (lab, 3 * bt, k, " / ".join("%.2f" % (M_beta(L, Rap, bt, rc, k, Z, 250) / 10 ** 11.1) for Z in ZS), " / ".join("%.2f" % (M_beta(L + 2 * e, Rap, bt, rc, k, Z, 250) / 10 ** 11.1) for Z in ZS)))
    lo, mid, hi = BLUE[f][1], BLUE[f][0], BLUE[f][2]; g = M_beta(2.3e40, 215, .4, 5, *PRIM, 250) / 10 ** 11.1; P("  blue 11.1: room %.2f [%.2f, %.2f]; measured hot gas %.2f (light 1 sigma: %.2f to %.2f)" % (mid, lo, hi, g, g * math.sqrt(.8 / 2.3), g * math.sqrt(3.8 / 2.3)))
    gr = M_beta(6.2e40, 215, .37, 1, *PRIM, 250) / 10 ** 11.1; P("  red minus blue: the law needs %.1f star masses, hot gas supplies %.2f" % (need(f, 0, 11.1) - mid, gr - g))
# ---- class M: isolated ellipticals, gas = gas fraction x hydrostatic mass at R500
P("\nCLASS M. Single galaxies")
def R500(M): return (M / (4 / 3 * math.pi * 500 * 135.99)) ** (1 / 3)
for nm, lgM, eM, fg, efg, fb, efb, note in (("NGC 1521", 12.59, .11, .040, (.006, .008), .13, .03, "gas seen to 190 kpc"), ("NGC 720", 12.34, .06, .060, (.009, .02), .11, .02, "gas seen to 80 kpc, the rest extrapolated")):
    M = 10 ** lgM; R = R500(M); Mg, Mb = fg * M, fb * M; Ms = Mb - Mg
    P("  %s: R500 %.0f kpc, gas %.2e Msun (%s), stars %.2e (log %.2f): gas over stars %.2f; if the stars weigh half that, %.2f" % (nm, R, Mg, note, Ms, math.log10(Ms), Mg / Ms, 2 * Mg / Ms))
    for f in A0:
        a = A0[f] * 3.0857e19 / 1e6; gn = G * Mb / R ** 2; g = (gn + math.sqrt(gn * gn + 4 * gn * a)) / 2; P("     [%s] law on the measured baryons: %.2e inside R500 against %.2e measured, ratio %.2f (measured mass +- %.0f %%, baryons +- %.0f %%); the red line would need gas over stars %.2f" % (f, g * R * R / G, M, g * R * R / G / M, 100 * (10 ** eM - 1), 100 * efb / fb, need(f, 1, 11.2) - .5))
P("  massive spirals (1710.07355 table 3, inside r200 of 350 to 600 kpc), gas over stars: " + ", ".join("%s %.2f" % (n, h / s) for n, h, s in (("UGC 12591", 3.08, 5.92), ("NGC 669", 1.05, 3.32), ("ESO142-G019", .61, 2.49), ("NGC 5908", .14, 2.56), ("UGCA 145", 1.46, 1.47), ("NGC 550", 1.98, 2.58))))
# ---- class Y
P("\nCLASS Y. No colour split. Y D_A^2 (Mpc^2) seen against that of the need inside 250 kpc at the law's temperature (s 2)")
AM2 = (math.pi / 180 / 60) ** 2
def YD(Mg, kT): return 6.6524e-25 * 1.2 * Mg * MSUN / (1.4 * MP) * kT / 510.999 / (1e3 * KPC) ** 2
for nm, lm, Y, e, D, ap in (("Planck", 11.05, 1.27e-6, .78e-6, 500, "R500, shape assumed"), ("Planck", 11.15, 1.7e-6, 1.1e-6, 500, "R500, shape assumed"), ("Planck", 11.25, 5.2e-6, 1.8e-6, 500, "R500, shape assumed"), ("ACT", 11.25, 1.4e-6, 1.0e-6, 805, "3 arcmin = 700 kpc"), ("ACT", 11.35, 2.8e-6, .7e-6, 805, "3 arcmin = 700 kpc")):
    Mg = need("canonical", 0, lm) * 10 ** lm; k = kT_of(v_law(Mg + 10 ** lm, "canonical"), 2); P("  %s log %.2f (%s): %.1e +- %.1e against %.1e: %.1f +- %.1f times" % (nm, lm, ap, Y * AM2 * D * D, e * AM2 * D * D, YD(Mg, k), Y * AM2 * D * D / YD(Mg, k), e * AM2 * D * D / YD(Mg, k)))
for nm, lm, L, bt, rc, Rap, seen in (("ACT log 11.25", 11.25, None, .36, 3, 255, 7.7e-8), ("ACT log 11.35", 11.35, 3.0e41, .35, 4, 295, 1.53e-7)):
    L = L or 6.2e40 * (3.0e41 / 6.2e40) ** .6; g2, g7 = (M_beta(L, Rap, bt, rc, *PRIM, R) for R in (250, 700)); k = kT_of(v_law(g2 + 10 ** lm, "canonical"), 2)
    P("  %s: carrying the X-ray shape outward gives gas over stars %.2f inside 250 kpc and %.1f inside 700 kpc, pressure %.1e against %.1e seen" % (nm, g2 / 10 ** lm, g7 / 10 ** lm, YD(g7, k), seen))
# ---- contrast
P("\nCONTRAST, eROSITA, hot-gas light, red minus blue")
for nm, a, ea, b, eb, dm in (("log 11.1 / 11.1", 6.2, .8, 2.3, 1.5, 0), ("log 11.35 / 11.3", 30., 2., 4., 2.4, .05)):
    s = 10 ** (-2.7 * dm); P("  %s: %.1f sigma; red scaled to the blue star mass (light as star mass to the 2.7): %.1f sigma, light ratio %.1f, gas ratio about %.1f" % (nm, (a - b) / math.hypot(ea, eb), (a * s - b) / math.hypot(ea * s, eb), a * s / b, math.sqrt(a * s / b)))
P("  before point sources in the galaxies are subtracted (table 3, with mask), log 11.35 / 11.3: %.1f sigma" % ((32 * 10 ** (-2.7 * .05) - 7.8) / math.hypot(2 * 10 ** (-2.7 * .05), 1.8)))
