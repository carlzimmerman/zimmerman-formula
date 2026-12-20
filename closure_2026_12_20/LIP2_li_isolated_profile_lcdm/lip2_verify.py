#!/usr/bin/env python3
"""LIP2 independent check of the LCDM lens term (information; changes no word). Committed before its run.

  nice -n 15 python3 -I -B lip2_verify.py      -> lip2_verify.out / lip2_verify.json   (needs lip2.json)

Shares no physics code with the harness: its own Moster 2013 relation (parameters typed from the paper's Table 1),
Duffy 2008 concentration, critical density, cut-NFW projection (Gauss-Legendre along the line of sight), a BBKS
transfer function with the Sugiyama shape (the harness uses Eisenstein-Hu), the Carroll-Press-Turner growth factor,
Sheth-Tormen mass function, and a two-halo term from the J2 Hankel form with no exclusion. Only the lens population
(log M*, z of the 265,669 lenses) is taken from lip1.py, because the population is LIP1's by definition.

Agreement lines, written before this script was run:
  V1  inverted relation, catalogue masses (line L1): lens term within 2 % at every graded radius (0.08-2.7 Mpc)
  V2  with 0.15 dex scatter (line L2): lens term within 5 % at every graded radius (different transfer function)
  V3  two-halo term of L3 at R >= 1.4 Mpc: within 25 % (the harness excludes r < R200c; this form does not)
A line that is missed is reported as missed."""
import contextlib, io, json, math, os, sys, time
import numpy as np
from scipy.special import jv

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
LIP = os.path.join(REPO, "closure_2026_12_16", "LIP1_li_isolated_profile_test", "lip1.py"); T0 = time.time(); OUT = []
def P(s=""): OUT.append(str(s)); print(s, flush=True)

# ---- population from lip1.py (LIP1's, by definition)
src = open(LIP).read(); cut = src.index("# ---------------- stacked model at Li's radii")
G = {"__file__": LIP, "__name__": "lip1_lib"}; _a = sys.argv; sys.argv = [LIP]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], LIP, "exec"), G)
sys.argv = _a
Rl = np.asarray(G["Rl"], float); lm = np.asarray(G["lm"], float)[G["I"]]; zc = np.asarray(G["z"], float)[G["I"]]
zb = np.round(np.clip(np.round(zc / 0.05) * 0.05, 0.05, 0.50), 2); GRADED = (Rl >= 0.08) & (Rl <= 2.7)
P(f"LIP2 verify. population from lip1.py: {len(lm):,} lenses  [{time.time() - T0:.0f} s]")

# ---- own ingredients
H70, OM = 0.70, 0.315                                             # the lane's halo cosmology
def rhoc(z): return 2.77536627e11 * H70 ** 2 * (OM * (1 + z) ** 3 + 1 - OM)      # Msun / Mpc^3
MO = dict(M10=11.590, M11=1.195, N10=0.0351, N11=-0.0247, b10=1.376, b11=-0.826, g10=0.608, g11=0.329)
def lms_of_lmh(lmh, z):
    a = z / (1 + z); M1 = MO["M10"] + MO["M11"] * a; N = MO["N10"] + MO["N11"] * a; b = MO["b10"] + MO["b11"] * a; g = MO["g10"] + MO["g11"] * a
    x = 10 ** (np.asarray(lmh, float) - M1); return np.log10(2 * N) + lmh - np.log10(x ** (-b) + x ** g)
def conc(Mh, z): return 5.71 * (Mh / (2e12 / H70)) ** (-0.084) * (1 + z) ** (-0.47)
XG, WG = np.polynomial.legendre.leggauss(400); SG = 0.5 * (XG + 1); WS = 0.5 * WG
def dsig_cut_nfw(Mh, z, R):
    """Delta Sigma (Msun/pc^2) of an NFW cut at R200c, at projected radii R (Mpc). Mh array -> (len(Mh), len(R))."""
    Mh = np.atleast_1d(np.asarray(Mh, float)); c = conc(Mh, z); R2 = (3 * Mh / (4 * math.pi * 200 * rhoc(z))) ** (1 / 3); rs = R2 / c
    mu = np.log1p(c) - c / (1 + c); rho0 = Mh / (4 * math.pi * rs ** 3 * mu); out = np.zeros((len(Mh), len(R)))
    for j, Rp in enumerate(R):
        ins = Rp < R2; L = np.sqrt(np.where(ins, R2 ** 2 - Rp ** 2, 0.0))
        l = L[:, None] * SG[None, :] ** 2; dl = 2 * L[:, None] * SG[None, :] * WS[None, :]
        r = np.sqrt(Rp ** 2 + l ** 2); y = r / rs[:, None]; rho = rho0[:, None] / (y * (1 + y) ** 2)
        Sig = 2 * np.sum(rho * dl, axis=1)
        yR = np.minimum(Rp, R2) / rs; Msph = Mh * (np.log1p(yR) - yR / (1 + yR)) / mu
        Mcyl = Msph + np.sum(4 * math.pi * rho * (r - l) * l * dl, axis=1)
        out[:, j] = np.where(ins, (Mcyl / (math.pi * Rp ** 2) - Sig), Mh / (math.pi * Rp ** 2)) / 1e12
    return out
# power spectrum: BBKS with the Sugiyama shape, normalised to sigma_8; Carroll-Press-Turner growth
HH, OMc, OBH2, NS_, S8 = 0.674, 0.3154, 0.0224, 0.965, 0.845
KK = np.geomspace(1e-5, 300.0, 6000)                                             # 1/Mpc
gam = OMc * HH * math.exp(-(OBH2 / HH ** 2) * (1 + math.sqrt(2 * HH) / OMc)); q = KK / (gam * HH)
Tk = np.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4) ** (-0.25)
P0 = KK ** NS_ * Tk ** 2
def sig_R(R, Pk):
    x = KK * R; W = 3 * (np.sin(x) - x * np.cos(x)) / x ** 3; return math.sqrt(np.trapz(KK ** 3 * Pk * W ** 2 / (2 * math.pi ** 2), np.log(KK)))
P0 *= (S8 / sig_R(8 / HH, P0)) ** 2
def growth(z):
    def g(zz):
        E2 = OMc * (1 + zz) ** 3 + 1 - OMc; om = OMc * (1 + zz) ** 3 / E2; ol = (1 - OMc) / E2
        return 2.5 * om / (om ** (4 / 7) - ol + (1 + om / 2) * (1 + ol / 70)) / (1 + zz)
    return g(z) / g(0.0)
LMH = np.round(np.arange(9.5, 16.0001, 0.02), 2); RHOM = OM * rhoc(0.0)
SIG0 = np.array([sig_R((3 * 10 ** l / (4 * math.pi * RHOM)) ** (1 / 3), P0) for l in LMH])
def lnn_st(z):
    sig = SIG0 * growth(z); nu = 1.686 / sig; a, p, A = 0.707, 0.3, 0.3222
    nuf = A * np.sqrt(2 * a * nu ** 2 / math.pi) * (1 + (a * nu ** 2) ** (-p)) * np.exp(-a * nu ** 2 / 2)
    return np.log(RHOM / 10 ** LMH * nuf * np.gradient(-np.log(sig), LMH * math.log(10)))
def invert(lms, z):
    g = np.arange(8.0, 16.5001, 0.0005); return float(np.interp(lms, lms_of_lmh(g, z), g))

# ---- stacks over the population (0.01 dex in M*, redshift rounded to 0.05, as the lane)
pair = np.c_[np.round(lm, 2), zb]; u, inv = np.unique(pair, axis=0, return_inverse=True); W = np.bincount(inv.ravel()) / len(lm)
v1 = np.zeros(len(Rl)); v2 = np.zeros(len(Rl)); mh1 = 0.0; mh2 = 0.0
for z in np.unique(zb):
    k = np.where(u[:, 1] == z)[0]; tab = dsig_cut_nfw(10 ** LMH, float(z), Rl); lnn = lnn_st(float(z)); lsm = lms_of_lmh(LMH, float(z))
    Mi = 10 ** np.array([invert(float(u[i, 0]), float(z)) for i in k]); e1 = dsig_cut_nfw(Mi, float(z), Rl)
    for n, i in enumerate(k):
        st = 10 ** u[i, 0] / (math.pi * Rl ** 2) / 1e12
        v1 += W[i] * (e1[n] + st); mh1 += W[i] * Mi[n]
        lw = lnn - 0.5 * ((u[i, 0] - lsm) / 0.15) ** 2; w = np.exp(lw - lw.max()); w /= w.sum()
        v2 += W[i] * (w @ tab + st); mh2 += W[i] * float(w @ 10 ** LMH)
P(f"own stacks done: log10 mean M_h inverted {math.log10(mh1):.3f}, with scatter {math.log10(mh2):.3f}  [{time.time() - T0:.0f} s]")

# ---- compare with the lane's stored lens terms
J = json.load(open(os.path.join(HERE, "lip2.json"))); res = {}
def cmp(tag, mine, theirs, line, sel):
    rel = mine / np.asarray(theirs, float) - 1; m = float(np.max(np.abs(rel[sel]))); ok = m <= line
    P(f"{tag}: max |own / lane - 1| at the compared radii = {m:.4f} (line {line}) -> {'WITHIN' if ok else 'MISSED'}")
    P("    R (Mpc): " + " ".join(f"{r:.2f}" for r in Rl[sel])); P("    own / lane - 1: " + " ".join(f"{x:+.3f}" for x in rel[sel]))
    res[tag.split()[0]] = dict(max_abs_rel=m, line=line, within=bool(ok), rel=rel.tolist()); return ok
cmp("V1 inverted relation, catalogue masses (L1 lens term)", v1, J["lines"]["L1"]["lens"], 0.02, GRADED)
cmp("V2 with 0.15 dex scatter (L2 lens term)", v2, J["lines"]["L2"]["lens"], 0.05, GRADED)
P(f"    lane's log10 mean M_h: L1 {J['lines']['L1']['log_mean_Mh']:.3f}, L2 {J['lines']['L2']['log_mean_Mh']:.3f}")
# two-halo: Delta Sigma_2h(R) = b rho_m int k dk / (2 pi) P(k, z) J2(k R), comoving, converted to physical
zE = 0.19; Pz = P0 * growth(zE) ** 2 * np.exp(-(KK / 50.0) ** 2)
def b_t10(M):
    nu = 1.686 / (sig_R((3 * M / (4 * math.pi * RHOM)) ** (1 / 3), P0) * growth(zE)); y = math.log10(200.0)
    A = 1 + 0.24 * y * math.exp(-(4 / y) ** 4); a = 0.44 * y - 0.88; B = 0.183; b = 1.5; C = 0.019 + 0.107 * y + 0.19 * math.exp(-(4 / y) ** 4); c = 2.4
    return 1 - A * nu ** a / (nu ** a + 1.686 ** a) + B * nu ** b + C * nu ** c
u2, inv2 = np.unique(np.round(lm, 1), return_inverse=True); W2 = np.bincount(inv2) / len(lm); lnn = lnn_st(zE); lsm = lms_of_lmh(LMH, zE)
BG = np.array([b_t10(10 ** l) for l in LMH]); beff = 0.0
for i, l in enumerate(u2):
    lw = lnn - 0.5 * ((l - lsm) / 0.15) ** 2; w = np.exp(lw - lw.max()); w /= w.sum(); beff += W2[i] * float(w @ BG)
t2 = np.array([beff * RHOM * np.trapz(KK ** 2 * Pz * jv(2, KK * R * (1 + zE)) / (2 * math.pi), np.log(KK)) * (1 + zE) ** 2 / 1e12 for R in Rl])
P(f"own stack-mean bias {beff:.3f}")
cmp("V3 two-halo term of L3", t2, J["lines"]["L3"]["twoh"], 0.25, Rl >= 1.4)
res["seconds"] = round(time.time() - T0, 1); res["own_L1_lens"] = v1.tolist(); res["own_L2_lens"] = v2.tolist(); res["own_twoh"] = t2.tolist()
json.dump(res, open(os.path.join(HERE, "lip2_verify.json"), "w"), indent=1)
open(os.path.join(HERE, "lip2_verify.out"), "w").write("\n".join(OUT) + "\n")
