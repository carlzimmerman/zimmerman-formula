#!/usr/bin/env python3
"""SMZ1 (FROZEN_CRITERIA.md): the mass-weighted metal share of the Milky Way's stars (Z*) and cold gas (Z_g), in the Sun's units,
put into MGO1's census (called read only) with L = y/(1-R) S - Z* S - Z_g G in place of MTL1's L = y/(1-R) S - S - G.
Sources and how each was read: RESULT.md. Metals = oxygen / alpha elements, relative to the Sun as each survey measures it.
python3 -I -B smz1.py
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import math, os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); MGO = os.path.join(HERE, "..", "MGO1_milky_way_gas_outside")
src = open(os.path.join(MGO, "mgo1.py")).read().split('P("MGO1: the census')[0]       # MGO1's inputs and census, text unchanged
M = {"__file__": os.path.join(MGO, "mgo1.py"), "__name__": "mgo1_lib"}; exec(compile(src, M["__file__"], "exec"), M)
census, YIELD, HOT, D, word = M["census"], M["YIELD"], M["HOT"], M["D"], M["word"]
S, G, R_ = M["S_STARS"], M["G_COLD"], M["R_"]
LOG, OK = [], []
def P(s=""): print(s, flush=True); LOG.append(s)
def check(s, good): OK.append(bool(good)); P("  %s  %s" % ("PASS" if good else "FAIL", s))
NAT = 5.41; W, Mg, ZH = M["COOL_MAIN"], {"gas": M["MAG"]["gas"][0], "stars": M["MAG"]["stars"][0]}, M["ZH_MAIN"]
NEED = {"alt": 11.9 / NAT * D, "canonical": 16.0 / NAT * D}
R1 = (0.973, 0.773, 1.225)                      # YLD1's best measure of the yield (Weinberg et al. 2024)
Z = {"s": 1.0, "g": 1.0}
M["loss"] = lambda y: max(0.0, y / (1 - R_) * S - Z["s"] * S - Z["g"] * G)   # census looks up loss at call time

def C_at(y, zs, zg, H=HOT["MB15"][0]):
    Z["s"], Z["g"] = zs, zg; YIELD["tmp"] = y; c, _ = census(H, W, Mg, "tmp", ZH); return c
def pivot(zs, zg, H=HOT["MB15"][0], need=NEED["alt"]):
    lo, hi = 0.0, 6.0
    for _ in range(200):
        mid = (lo + hi) / 2; lo, hi = (mid, hi) if C_at(mid, zs, zg, H) < need else (lo, mid)
    return (lo + hi) / 2
def word2(ys):
    if ys < R1[1]: return "THE YIELD NO LONGER DECIDES: IT REACHES"
    if ys > R1[2]: return "SHORT OVER ALL OF R1"
    return "STILL HANGS ON THE YIELD"
lin = lambda mu, sig: 10 ** (mu + math.log(10) / 2 * sig ** 2)   # linear mean of a lognormal in [X/H]

# ---------------- stars ----------------
# masses, Msun. BHG16 = Bland-Hawthorn & Gerhard 2016, arXiv:1602.07702; McMillan 2017, arXiv:1608.00971; Deason et al. 2019, arXiv:1908.02763
SPLIT = {
    "BHG16": {"bulge": 1.55e10, "thin": 3.5e10, "thick": 0.6e10, "halo": 5.5e8, "Rd_thin": 2.6, "Rd_thick": 2.0},   # sec. 4.2.4 (1.4-1.7e10), 5.1-5.2, 5.2.2, 6.1.2 (4-7e8)
    "McMillan17+Deason19": {"bulge": 9.23e9, "thin": 2 * math.pi * 896 * 2.50e3 ** 2, "thick": 2 * math.pi * 183 * 3.02e3 ** 2, "halo": 1.4e9,
                             "Rd_thin": 2.50, "Rd_thick": 3.02},                                                   # Table 3, M = 2 pi Sigma0 Rd^2; Deason abstract
}
# Hayden et al. 2015, arXiv:1503.02110: radial bins (kpc); Table 1 mean [Fe/H], Table 2 mean [alpha/H] (sigma) by |z| layer
RB = [(3, 5), (5, 7), (7, 9), (9, 11), (11, 13), (13, 15)]
H15_FE = {"mid": [0.08, 0.11, 0.01, -0.11, -0.21, -0.31], "high": [-0.42, -0.36, -0.31, -0.29, -0.29, -0.39]}
H15_FE_SIG = 0.21                                                                                  # Table 1 spreads 0.18-0.24
H15_A = {"mid": [(0.16, 0.20), (0.16, 0.19), (0.06, 0.18), (-0.07, 0.17), (-0.16, 0.16), (-0.25, 0.17)],
         "high": [(-0.20, 0.26), (-0.16, 0.27), (-0.14, 0.24), (-0.16, 0.23), (-0.20, 0.22), (-0.30, 0.21)]}   # 0-0.5 kpc ("mid"), 1-2 kpc ("high")
# Zoccali et al. 2017 (GIBS), arXiv:1610.09174, Table 3: (metal-poor mean, sigma, share), (metal-rich mean, sigma) in [Fe/H], five fields
Z17 = [((-0.35, 0.28, 0.53), (0.22, 0.20)), ((-0.24, 0.28, 0.49), (0.28, 0.20)), ((-0.31, 0.28, 0.33), (0.26, 0.20)),
       ((-0.35, 0.28, 0.45), (0.24, 0.20)), ((-0.32, 0.28, 0.51), (0.22, 0.20))]   # sigmas: table gives 0.25-0.31 and 0.18-0.23; middle values used
A_MP, A_MR = 0.25, 0.05                          # Rojas-Arriagada et al. 2019, arXiv:1905.01364, sec. 4: high-Mg sequence ~0.25, low-Mg ~0.05
HALO_FE, HALO_SIG = -1.2, 0.0                    # Conroy et al. 2019 (H3), arXiv:1909.02007, abstract and sec. 6; no alpha printed: [alpha/H] = [Fe/H] (fewer metals)
# Rojas-Arriagada et al. 2020, arXiv:2007.13967, Table 2, strips 2.5-10 deg: three components [M/H] (mean, share); no spreads used (shown only)
RA20 = [(-0.68, 0.29), (-0.20, 0.40), (0.335, 0.31)]

def disc_mean(vals, Rd, shift=0.0, linear=True, sigs=None):
    """mass-weighted over an exponential disc; inside 3 kpc the 3-5 bin, outside 15 the 13-15 bin (no value printed there)"""
    edges = [0.0] + [b[1] for b in RB[:-1]] + [1e9]
    cum = lambda r: 1 - (1 + r / Rd) * math.exp(-r / Rd)
    tot = 0.0
    for i in range(len(RB)):
        w = cum(edges[i + 1]) - cum(edges[i]); mu = vals[i] + shift
        tot += w * (lin(mu, sigs[i]) if linear else 10 ** mu)
    return tot
def bulge_mean(shift=0.0, linear=True, alpha=True):
    t = 0.0
    for (mp, mr) in Z17:
        a1, a2 = (A_MP, A_MR) if alpha else (0.0, 0.0)
        z1 = lin(mp[0] + a1 + shift, mp[1]) if linear else 10 ** (mp[0] + a1 + shift)
        z2 = lin(mr[0] + a2 + shift, mr[1]) if linear else 10 ** (mr[0] + a2 + shift)
        t += mp[2] * z1 + (1 - mp[2]) * z2
    return t / len(Z17)
def zstar(split="BHG16", shift=0.0, linear=True, alpha=True, parts=False):
    sp = SPLIT[split]
    if alpha:
        thin = disc_mean([v[0] for v in H15_A["mid"]], sp["Rd_thin"], shift, linear, [v[1] for v in H15_A["mid"]])
        thick = disc_mean([v[0] for v in H15_A["high"]], sp["Rd_thick"], shift, linear, [v[1] for v in H15_A["high"]])
    else:
        thin = disc_mean(H15_FE["mid"], sp["Rd_thin"], shift, linear, [H15_FE_SIG] * 6)
        thick = disc_mean(H15_FE["high"], sp["Rd_thick"], shift, linear, [H15_FE_SIG] * 6)
    z = {"bulge": bulge_mean(shift, linear, alpha), "thin": thin, "thick": thick, "halo": 10 ** (HALO_FE + shift)}
    m = {k: sp[k] for k in z}; tot = sum(m.values())
    zs = sum(m[k] / tot * z[k] for k in z)
    return (zs, z, {k: m[k] / tot * S for k in m}) if parts else zs

# ---------------- gas ----------------
# McMillan 2017 sec. 2.3, eq. 4, Table 1: Sigma = Sigma0 exp(-Rm/R - R/Rd); HI (53.1, Rd 7, Rm 4), H2 (2180, Rd 1.5, Rm 12); masses with helium
GAS = {"McMillan17": [(53.1, 7.0, 4.0), (2180.0, 1.5, 12.0)]}
def sig_KD(R):   # Kalberla & Dedes 2008, arXiv:0804.4831, sec. 3: HI flat 10 Msun/pc^2 to 12.5 kpc (from 4 kpc, McMillan's Rm), then 30 exp(-(R-8.5)/3.75) to 30 kpc;
    hi = 10.0 if 4 <= R <= 12.5 else (30 * math.exp(-(R - 8.5) / 3.75) if 12.5 < R <= 30 else 0.0)
    h2 = 83 * math.exp(-R / 2.0) * 1.36 if 4 <= R <= 17 else 0.0      # Miville-Deschenes et al. 2017, arXiv:1610.05918, sec. 4.1.3, with helium 1.36
    return hi + h2
O_SUN = {"Magg22": 8.77, "Asplund09": 8.69}      # Magg et al. 2022, arXiv:2203.02255, Table 5; Asplund et al. 2009, arXiv:0909.0948, Table 1
GRAD = {   # [O/H](R) relative to the Sun
    "Cepheids (da Silva 2023)": lambda R, sun: -0.029 * R + 0.21,                      # arXiv:2308.01928, Table 4 (fit R < 12.5 kpc; own solar reference)
    "HII t2=0 +0.1 dust (Mendez-Delgado 2022)": lambda R, sun: 8.86 + 0.10 - 0.044 * R - O_SUN[sun],   # arXiv:2112.12600, Table 2, sec. 5
    "HII t2>0 (Mendez-Delgado 2022)": lambda R, sun: 9.22 - 0.059 * R - O_SUN[sun],                    # same, Table 2
}
def zgas(grad="Cepheids (da Silva 2023)", prof="McMillan17", sun="Magg22", rmax=40.0, n=8000):
    num = den = 0.0
    for i in range(n):
        R = (i + 0.5) * rmax / n
        s = sum(s0 * math.exp(-rm / R - R / rd) for s0, rd, rm in GAS[prof]) if prof in GAS else sig_KD(R)
        num += s * R * 10 ** GRAD[grad](R, sun); den += s * R
    return num / den
def gas_mass(prof="McMillan17", rmax=40.0, n=8000):
    t = 0.0
    for i in range(n):
        R = (i + 0.5) * rmax / n
        s = sum(s0 * math.exp(-rm / R - R / rd) for s0, rd, rm in GAS[prof]) if prof in GAS else sig_KD(R)
        t += 2 * math.pi * R * s * (rmax / n) * 1e6
    return t

# ---------------- run ----------------
P("SMZ1: the metal share of the Milky Way's stars and cold gas, in MGO1's census")
ZS, zp, mp = zstar(parts=True); ZG = zgas()
P("\nstars (main split BHG16, scaled to 54e9 Msun; [alpha/H], linear means)")
for k in zp: P("  %-6s mass %5.1fe9  Z %.3f  (log %+.3f)" % (k, mp[k] / 1e9, zp[k], math.log10(zp[k])))
P("  Z* = %.3f (log %+.3f)" % (ZS, math.log10(ZS)))
P("gas (Cepheid gradient, McMillan 2017 profile, model gas %.1fe9 Msun inside 40 kpc): Z_g = %.3f (log %+.3f)" % (gas_mass() / 1e9, ZG, math.log10(ZG)))

P("\nknown answers and checks")
check("K1: Z* = Z_g = 1 gives MGO1's census %.1fe9 (126.7e9)" % (C_at(0.97, 1, 1) / 1e9), abs(C_at(0.97, 1, 1) - 126.7e9) < 0.1e9)
check("K1: and YLD1's pivot %.3f (1.175)" % pivot(1, 1), abs(pivot(1, 1) - 1.175) < 0.002)
check("K2: parts add up to %.1fe9 (54e9)" % (sum(mp.values()) / 1e9), abs(sum(mp.values()) - 54e9) < 1e6)
import re
ids = sorted(set(re.findall(r"arXiv:(\d{4}\.\d{4,5})", open(os.path.abspath(__file__)).read())))
res = open(os.path.join(HERE, "RESULT.md")).read() if os.path.exists(os.path.join(HERE, "RESULT.md")) else ""
miss = [i for i in ids if i not in res]
check("K3: every arXiv source in the program (%d) is named in RESULT.md with how it was read%s" % (len(ids), (" (missing: " + ", ".join(miss) + ")") if miss else ""), not miss)
def vote1(zs, zg, y=0.97, H=HOT["MB15"][0], foot="alt"):
    c = C_at(y, zs, zg, H); return c, word(c, foot)
c0, w0 = vote1(1, 1); c_s1, w_s1 = vote1(0.0, ZG); c_s2, w_s2 = vote1(1.5, ZG)
check("S1: Z* = 0 reaches (%.1fe9, %s)" % (c_s1 / 1e9, w_s1), w_s1.startswith("THE CENSUS REACHES"))
check("S2: Z* = 1.5 falls further short than Z* = 1 (%.1fe9 against %.1fe9)" % (c_s2 / 1e9, vote1(1.0, ZG)[0] / 1e9), c_s2 < vote1(1.0, ZG)[0])

P("\nthe votes (alt)")
C, W1 = vote1(ZS, ZG); YS = pivot(ZS, ZG); W2 = word2(YS)
P("  vote 1: census at y = 0.97 with Z* %.3f, Z_g %.3f: %.1fe9, X by census %.1f: %s" % (ZS, ZG, C / 1e9, NAT * C / D, W1))
P("  vote 2: pivot y* = %.3f against R1 0.773 to 1.225: %s" % (YS, W2))
short = lambda w: w.split(",")[0]
ROWS = [
    ("1 Z* low (every part -0.1 dex)", zstar(shift=-0.1), ZG, None),
    ("1 Z* high (every part +0.1 dex)", zstar(shift=+0.1), ZG, None),
    ("2 Z_g low (HII t2=0 +0.1 dust, Magg)", ZS, zgas("HII t2=0 +0.1 dust (Mendez-Delgado 2022)"), None),
    ("2 Z_g high (HII t2>0, Asplund's Sun)", ZS, zgas("HII t2>0 (Mendez-Delgado 2022)", sun="Asplund09"), None),
    ("3 iron in place of alpha", zstar(alpha=False), ZG, None),
    ("4 means of logarithms, no linear correction", zstar(linear=False), ZG, None),
    ("5 McMillan 2017 split, Deason 2019 halo", zstar("McMillan17+Deason19"), ZG, None),
    ("6 yield 0.773 (vote 1 only)", ZS, ZG, ("y", 0.773)),
    ("6 yield 1.225 (vote 1 only)", ZS, ZG, ("y", 1.225)),
    ("7 lowest corona N16A (vote 1 only)", ZS, ZG, ("H", HOT["N16A"][0])),
]
fr1, fr2 = [], []
P("\nrows that can add FRAGILE")
for lab, zs, zg, opt in ROWS:
    if opt and opt[0] == "y": c, w = vote1(zs, zg, y=opt[1]); ys = None
    elif opt and opt[0] == "H": c, w = vote1(zs, zg, H=opt[1]); ys = None
    else: c, w = vote1(zs, zg); ys = pivot(zs, zg)
    w2 = word2(ys) if ys is not None else "-"
    P("  %-44s Z* %.3f Z_g %.3f  census %6.1fe9  %-42s pivot %s  %s" % (lab, zs, zg, c / 1e9, w, "%.3f" % ys if ys else "  -  ", w2))
    if short(w) != short(W1): fr1.append(lab)
    if ys is not None and w2 != W2: fr2.append(lab)

P("\nshown, no vote")
YC = pivot(ZS, ZG, need=NEED["canonical"]); cc, wc = vote1(ZS, ZG, foot="canonical")
P("  canonical: census %.1fe9 against 195.2e9: %s; pivot %.3f: %s" % (cc / 1e9, wc, YC, word2(YC)))
for k in sorted(HOT, key=lambda k: HOT[k][0]):
    c, w = vote1(ZS, ZG, H=HOT[k][0]); P("  corona %-6s %5.1fe9: census %6.1fe9  %s; pivot %.3f" % (k, HOT[k][0] / 1e9, c / 1e9, w, pivot(ZS, ZG, H=HOT[k][0])))
zb_ra20 = sum(w * 10 ** m for m, w in RA20) / sum(w for _, w in RA20)
P("  bulge from Rojas-Arriagada 2020's three components ([M/H], no spreads): %.3f, against %.3f from Zoccali 2017 with alpha" % (zb_ra20, zp["bulge"]))
P("  halo with [alpha/Fe] = +0.3 (no source read): Z* %.3f" % ((ZS * S + mp["halo"] * (10 ** (HALO_FE + 0.3) - 10 ** HALO_FE)) / S))
for lab, lz in (("Gallazzi 2005 median at log M* 10.72 (light-weighted)", 0.04), ("its 16th percentile", -0.24), ("its 84th", 0.22)):
    zs = 10 ** lz; P("  Z* from %-50s %.3f: census %.1fe9, pivot %.3f" % (lab, zs, vote1(zs, ZG)[0] / 1e9, pivot(zs, ZG)))
for sun in ("Magg22", "Asplund09"):
    for g in GRAD: P("  Z_g  %-42s %-9s  McMillan %.3f  Kalberla-Dedes + Miville-Deschenes %.3f" % (g, sun, zgas(g, sun=sun), zgas(g, "KD", sun=sun)))
P("  Kalberla-Dedes + Miville-Deschenes gas mass %.1fe9 Msun (McMillan %.1fe9)" % (gas_mass("KD") / 1e9, gas_mass() / 1e9))
hold = (1 - R_) * (ZS * S + ZG * G) / S
P("  YLD1's R2 (0.54) needs the yield at least the metals held, (1-R)(Z* S + Z_g G)/S = %.3f: %s" % (hold, "possible" if 0.54 >= hold else "not possible with these shares"))
P("  R2's upper end 0.63 against that floor: %s" % ("possible" if 0.63 >= hold else "not possible"))

ok = all(OK)
f = lambda w, fr: w + ((", FRAGILE (" + "; ".join(fr) + ")") if fr else "")
P("\nWORD, vote 1: %s" % (f(W1, fr1) if ok else "NOT EVALUABLE"))
P("WORD, vote 2: %s" % (f(W2, fr2) if ok else "NOT EVALUABLE"))
P("checks: %d of %d pass" % (sum(OK), len(OK)))
P("SMZ1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
open(os.path.join(HERE, "smz1.out"), "w").write("\n".join(LOG) + "\n")
