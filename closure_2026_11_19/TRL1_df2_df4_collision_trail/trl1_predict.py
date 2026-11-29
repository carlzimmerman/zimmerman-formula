"""TRL1: frozen Newton vs form B dispersions for the van Dokkum 2022 trail members.

Inputs are photometric only (Tang et al. 2024, arXiv 2410.19331, Tables 1 and 2: major-axis R_e in arcsec,
PROSPECTOR log M*, at the paper's default D = 20.4 Mpc). No kinematics of any trail member is read here.
Estimator and law as RB2 / EFR1R (efr1r_rb2_base.py df_E): Plummer body, sigma_los^2 = r12 g(r12) / 3 with
r12 = (4/3) R_e; form B isolated law nu(y) = 1/2 + sqrt(1/4 + 1/y); the cut variant truncates the phantom at the
tidal radius set by NGC 1052 (law mass of 1e11 Msun at the projected distance, k = 3), the strongest tide allowed.
Run: python3 -I trl1_predict.py > trl1_predict.out
"""
import json, math
import numpy as np

G, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
D_MPC = 20.4
HOST = (40.2700, -8.2558); MH = 1e11

# name: (RA, Dec, Re_maj arcsec, logM, -err, +err, R7 class)
# R7 class: "trail" = formed in the collision, Newton; "remnant" = progenitor remnant candidate, keeps charge;
# "interloper" = flagged chance projection in van Dokkum 2022 / Tang 2024 (photometric reasons), keeps charge.
GAL = {
    "DF2":          (40.44531, -8.40297, 21.49, 8.34, 0.07, 0.07, "trail"),
    "DF4":          (39.81271, -8.11597, 17.10, 8.25, 0.06, 0.06, "trail"),
    "DF9":          (40.02927, -8.22902, 11.38, 8.05, 0.07, 0.06, "trail"),
    "DF5":          (39.80284, -8.14083, 11.85, 7.15, 0.11, 0.10, "trail"),
    "RCP16_Ta21-12000": (39.91385, -8.22845, 5.25, 6.97, 0.13, 0.10, "trail"),
    "RCP17":        (39.96969, -8.21206, 6.22, None, None, None, "trail"),
    "RCP21":        (40.12004, -8.24357, 8.91, 6.78, 0.21, 0.14, "trail"),
    "RCP28":        (40.42152, -8.34742, 6.15, 6.49, 0.20, 0.14, "trail"),
    "DF7":          (39.62401, -7.92576, 14.66, 7.02, 0.19, 0.14, "remnant"),
    "RCP32":        (40.62034, -8.37512, 15.57, None, None, None, "remnant"),
    "LEDA4014647":  (39.70206, -8.04938, 7.53, 7.98, 0.06, 0.06, "interloper"),
    "RCP26":        (40.28970, -8.29691, 8.46, 7.40, 0.09, 0.07, "interloper"),
}
# RCP17 and RCP32 have no PROSPECTOR mass in Tang 2024 Table 2. Fallbacks, frozen here:
#  RCP32: Roman+2021 estimate 1.5e7 Msun at 20 Mpc (DF2-like populations) -> logM 7.18 (+0.02 for 20.4 Mpc) = 7.20 +- 0.3
#  RCP17: Roman+2021 g = 21.52; M/L_g 1.55 (trail median of faint members); M_g,sun = 5.11; DM(20.4) = 31.548
FALLBACK = {"RCP32": (7.20, 0.30, 0.30)}
Lg = 10 ** (-0.4 * (21.52 - 31.548 - 5.11)); FALLBACK["RCP17"] = (round(math.log10(1.55 * Lg), 2), 0.30, 0.30)

def gl(y):
    return 0.5 * y + math.sqrt(0.25 * y * y + y)
def gNp(r, y):
    return y * r / (1 + r * r) ** 1.5
def sep(ra1, d1, ra2, d2):
    ra1, d1, ra2, d2 = map(math.radians, (ra1, d1, ra2, d2))
    c = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(ra1 - ra2)
    return math.acos(min(1.0, c))
def rJ(y, K):
    lo, hi = -12.0, 12.0
    for _ in range(100):
        m = 0.5 * (lo + hi); r = 10 ** m
        if gl(gNp(r, y)) / r > K: lo = m
        else: hi = m
    return 10 ** (0.5 * (lo + hi))
def sigma(logM, re_as, ra, de, a0, mode):
    re = re_as / 206264.806 * D_MPC * 1e3 * KPC
    r12 = 4 / 3 * re; aP = r12 / 1.30477; rev = 1.30477
    y = G * 10 ** logM * MSUN / (aP ** 2 * a0)
    gn = gNp(rev, y)
    if mode == "N":
        g = gn
    elif mode == "iso":
        g = gl(gn)
    else:
        d = sep(ra, de, *HOST) * D_MPC * 1e3 * KPC
        gh = gl(G * MH * MSUN / d ** 2 / a0)
        r_J = rJ(y, 3 * gh / d * aP)
        if r_J >= rev:
            g = gl(gn)
        else:
            g = gn + (gl(gNp(r_J, y)) - gNp(r_J, y)) * r_J ** 2 / rev ** 2
    return math.sqrt(r12 * g * a0 / 3) / 1e3

out = {}
print("D = %.1f Mpc; sigma_los in km/s; [lo, hi] from the -1 / +1 sigma stellar mass" % D_MPC)
print("%-17s %-10s %5s %6s | %16s | %16s %16s | %16s %16s | R7 predicts" % (
    "galaxy", "class", "Re_kpc", "logM", "Newton", "B iso canon", "B cut canon", "B iso alt", "B cut alt"))
for nm, (ra, de, re, lm, em, ep, cl) in GAL.items():
    src = "Tang24"
    if lm is None:
        lm, em, ep = FALLBACK[nm]; src = "fallback"
    row = dict(cls=cl, logM=lm, logM_err=[em, ep], mass_src=src, Re_arcsec=re,
               Re_kpc=re / 206264.806 * D_MPC * 1e3)
    for lab, a0, mode in [("N", A0["canonical"], "N"), ("B_iso_canonical", A0["canonical"], "iso"),
                          ("B_cut_canonical", A0["canonical"], "cut"), ("B_iso_alt", A0["alt"], "iso"),
                          ("B_cut_alt", A0["alt"], "cut")]:
        row[lab] = [round(sigma(lm + s, re, ra, de, a0, mode), 2) for s in (-em, 0.0, ep)]
    row["R7_prediction"] = "Newton" if cl == "trail" else "form B"
    out[nm] = row
    f = lambda v: "%5.1f [%4.1f,%4.1f]" % (v[1], v[0], v[2])
    print("%-17s %-10s %5.2f %6.2f | %s | %s %s | %s %s | %s" % (
        nm, cl, row["Re_kpc"], lm, f(row["N"]), f(row["B_iso_canonical"]), f(row["B_cut_canonical"]),
        f(row["B_iso_alt"]), f(row["B_cut_alt"]), row["R7_prediction"]))
# known answer: reproduce EFR1R's DF2 / DF4 Newton with its DFG inputs (2e8, 2.0 kpc; 1.5e8, 1.6 kpc)
def ka(Ms, Re_kpc):
    D0 = D_MPC; return sigma(math.log10(Ms), Re_kpc / (D0 * 1e3) * 206264.806, 0, 0, A0["canonical"], "N")
print("KA: Newton DF2(2e8, 2.0 kpc) = %.2f, DF4(1.5e8, 1.6 kpc) = %.2f km/s" % (ka(2e8, 2.0), ka(1.5e8, 1.6)))
print("KA: B iso canonical DF2 = %.2f" % sigma(math.log10(2e8), 2.0 / (D_MPC * 1e3) * 206264.806, 0, 0, A0["canonical"], "iso"))
json.dump(out, open("trl1_predict.json", "w"), indent=1)
