#!/usr/bin/env python3
"""U320: a sealed baryons-only prediction of the rotation curve of UGCA 320 (= DDO 161; Yuan et al., arXiv 2611.15528).
Baryons: the paper's composite Sigma_gas(R) (HI x 1.36, deprojected; read from the figure's vector paths by
extract_gas_profile.py -> inputs/sigma_gas_fig.csv), rescaled to the record's helium factor 1.33; stars: the paper's
3.6 micron Sersic fit (n = 0.62, R_e = 2.02 kpc) normalised to log M* = 8.31 at Upsilon_3.6 = 0.5, with a frozen
Upsilon_3.6 bracket from an independent prior. D = 6.03 (-0.21 / +0.29) Mpc (TRGB, Karachentsev+2017).
Law: FRD1's galaxy-scale law (PD1's glaw, simple kernel nu(y) = 1/2 + sqrt(1/4 + 1/y)) at the canonical / alt a0, with
EFC1's angle-averaged external field in the owner's 11-12 actual-field reading; disc force by FRD1's ring code (copied).
Reported variant: RCF1's kernel nu(y) = 1 / (1 - exp(-sqrt(y))) with RCF1's external-field form.
Newton twin: baryons only.
  python3 u320.py            (MUTATE=1 -> kernel set to 1; writes u320_mut.out only)
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, csv
import numpy as np
from scipy.special import ellipk, i0, i1, k0, k1, gammaincinv, gamma
HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("MUTATE", "") == "1"
TRAPZ = getattr(np, "trapezoid", None) or np.trapz

# ---------------- constants (SI) ----------------
G, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19
PC = KPC / 1e3
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}       # PD1 / SRJ2 (record; as FRD1)
FOOTS = ("canonical", "alt")
HE = 1.33                                                                        # record's helium factor (paper uses 1.36: reported)
HE_PAPER = 1.36
UPS = {"low": 0.2, "central": 0.5, "high": 0.8}                                  # Upsilon_3.6 bracket (frozen; see PREDICTION.md)
EACT = {"none": 0.0, "central": 0.01, "high": 0.05}                              # actual external field [a0] (FRD1's frozen bracket)
HZ = 0.3                                                                         # FRD1's exponential scale height [kpc]; 0.1 / 0.5 reported
D0, DLO, DHI = 6.03, 6.03 - 0.21, 6.03 + 0.29                                    # Mpc
LOGMS, UPS_PAPER, NSER, RE = 8.31, 0.5, 0.62, 2.02                               # paper's stellar inputs
LOGMHI = 8.96
INC, EINC = 74.0, 4.0                                                            # paper's Table 1

# ---------------- gas profile (paper figure, vector read) ----------------
_g = list(csv.DictReader(open(os.path.join(HERE, "inputs", "sigma_gas_fig.csv"))))
GR = np.array([float(r["R_kpc"]) for r in _g]); GS = np.array([float(r["Sigma_gas_Msun_pc2"]) for r in _g])   # HI x 1.36
o = np.argsort(GR); GR, GS = GR[o], GS[o]

# ---------------- disc force: thick axisymmetric disc by ring potentials (FRD1, copied) ----------------
def zlayers(h):
    q = (np.arange(40) + 0.5) / 40; return -h * np.log(1 - q)
def ring_phi(R, a, z):
    s2 = (R + a) ** 2 + z ** 2; m = 4 * a * R / s2
    return -2.0 / math.pi * ellipk(np.minimum(m, 1 - 1e-15)) / np.sqrt(s2)
def disc_g(Rk, rg, sig_si, h):
    dr = rg[1] - rg[0]; mass = 2 * math.pi * rg * dr * sig_si * KPC ** 2
    zs = zlayers(h); R = np.atleast_1d(np.asarray(Rk, float))[:, None]; dR = 1e-3 * np.maximum(R, 0.05)
    g = np.zeros(R.shape[0])
    for z in zs:
        p1 = (mass[None, :] * ring_phi(R + dR, rg[None, :], z)).sum(1); p0 = (mass[None, :] * ring_phi(R - dR, rg[None, :], z)).sum(1)
        g += -(p1 - p0) / (2 * dR[:, 0] * KPC)
    return -G * g / len(zs) / KPC
RG = np.arange(0.0125, 45.0, 0.025)
def freeman(R_kpc, Rd_kpc, M_sun):
    y = np.maximum(R_kpc / (2 * Rd_kpc), 1e-4)
    return 2 * M_sun * (G * MSUN / (Rd_kpc * KPC)) * y ** 2 * (i0(y) * k0(y) - i1(y) * k1(y)) / (R_kpc * KPC)

def gas_sigma_on(rg, f=1.0, he=HE, extrap=False):
    """Sigma_gas [kg/m^2] on ring grid; the paper's profile / 1.36 x he; radii x f (distance); zero past the last point
    (extrap=True: exponential tail fitted to the last 8 points, reported only)."""
    R = GR * f; S = GS / HE_PAPER * he
    s = np.interp(rg, R, S, left=S[0], right=0.0)
    if extrap:
        k = np.polyfit(R[-8:], np.log(S[-8:]), 1); t = rg > R[-1]; s[t] = np.exp(np.polyval(k, rg[t]))
    else:
        s[rg > R[-1]] = 0.0
    return s * MSUN / PC ** 2
BN = gammaincinv(2 * NSER, 0.5)
def mstar(ups, f=1.0): return 10 ** LOGMS * ups / UPS_PAPER * f ** 2
def star_sigma_on(rg, ups, f=1.0):
    Re = RE * f; prof = np.exp(-BN * ((rg / Re) ** (1 / NSER) - 1))
    norm = 2 * math.pi * NSER * math.exp(BN) / BN ** (2 * NSER) * gamma(2 * NSER) * (Re * KPC) ** 2   # integral of prof over area
    return mstar(ups, f) * MSUN / norm * prof

# ---------------- law ----------------
KERNEL = "simple"
def nu(y):
    if MUT: return np.ones_like(np.asarray(y, float))
    y = np.maximum(np.asarray(y, float), 1e-14)
    if KERNEL == "rcf1": return 1.0 / (1.0 - np.exp(-np.sqrt(y)))
    return 0.5 + np.sqrt(0.25 + 1.0 / y)
MU = np.linspace(-1.0, 1.0, 2001)
def g_law(gN, a0, eN):
    gb = np.asarray(gN, float) / a0
    if KERNEL == "rcf1": return nu(gb + eN) * gb * a0                       # RCF1's form: nu((g_N + e_N a0) / a0) g_N
    if eN == 0.0: return nu(gb) * gb * a0
    out = []
    for x in np.atleast_1d(gb):
        gm = np.sqrt(x * x + eN * eN + 2 * x * eN * MU)
        out.append(float(TRAPZ(nu(gm) * (x + eN * MU), MU) / 2.0))
    return np.array(out) * a0
def invert(x):
    if x == 0: return 0.0
    lo, hi = 1e-14, max(x, 1e-12)
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if float(nu(mid)) * mid < x: lo = mid
        else: hi = mid
    return math.sqrt(lo * hi)

_GC = {}
def gN_parts(R, f=1.0, h=HZ, extrap=False):
    """Newtonian in-plane accelerations at radii R [kpc, at the true distance]: gas per unit helium factor, stars per unit Upsilon."""
    k = (tuple(np.round(R, 6)), round(f, 9), h, extrap)
    if k not in _GC:
        _GC[k] = (disc_g(R, RG, gas_sigma_on(RG, f, 1.0, extrap), h), disc_g(R, RG, star_sigma_on(RG, 1.0, f), h))
    return _GC[k]
def predict(R_obs, ft, ups="central", eact="central", reading="actual", D=D0, he=HE, h=HZ, extrap=False, kernel="simple"):
    """R_obs [kpc at the paper's 6.03 Mpc] -> v_law, v_newton [km/s]; a distance D rescales radii (f = D / 6.03),
    the baryon profile radii and M* (Sigma fixed)."""
    global KERNEL
    KERNEL = kernel
    f = D / D0; R = np.asarray(R_obs, float) * f
    gg, gs = gN_parts(R, f, h, extrap)
    gN = he * gg + (UPS[ups] if isinstance(ups, str) else ups) * gs
    e = EACT[eact] if isinstance(eact, str) else eact
    eN = invert(e) if reading == "actual" else e
    gl = g_law(gN, A0[ft], eN)
    KERNEL = "simple"
    return np.sqrt(gl * R * KPC) / 1e3, np.sqrt(np.maximum(gN, 0) * R * KPC) / 1e3
def bracket(R_obs, ft):
    """frozen bracket: Upsilon x e_act (actual reading) x D in {-1 sigma, 0, +1 sigma}; returns lo, hi arrays."""
    vs = [predict(R_obs, ft, u, e, "actual", D)[0] for u in UPS for e in EACT for D in (DLO, D0, DHI)]
    return np.min(vs, 0), np.max(vs, 0)

OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

if __name__ == "__main__":
    KA = {}
    Rt = np.array([1.0, 2.0, 4.0, 8.0, 12.0])
    gnum = disc_g(Rt, RG, 1e8 * MSUN / (2 * math.pi * (2.0 * KPC) ** 2) * np.exp(-RG / 2.0), 0.002)
    KA["KA1 ring code vs Freeman (thin, Rd 2 kpc)"] = (float(np.max(np.abs(gnum / freeman(Rt, 2.0, 1e8) - 1))), 0.01)
    x_si = 3e-11; a0c = A0["canonical"]; hand = 0.5 * x_si + math.sqrt(0.25 * x_si ** 2 + a0c * x_si)
    KA["KA2 glaw by hand in SI at g_N = 3e-11"] = (abs(float(g_law(np.array([x_si]), a0c, 0.0)[0]) / hand - 1) if not MUT else 0.0, 1e-12)
    ei = invert(0.01); KA["KA3 actual-field inversion round trip"] = (abs(float(nu(ei)) * ei / 0.01 - 1), 1e-9)
    Mb = 1e9 * MSUN; Rf = 300 * KPC; gN = G * Mb / Rf ** 2; v = math.sqrt(float(g_law(np.array([gN]), a0c, 0.0)[0]) * Rf)
    KA["KA4 deep limit v^4 = G M a0 (1e9 Msun at 300 kpc, within 3%)"] = (abs(v ** 4 / (G * Mb * a0c) - 1) if not MUT else 0.0, 0.03)
    # KA5: gas profile integral (paper's Sigma, HI x 1.36) vs 1.36 x 10^8.96 (gate 0.25; reported)
    rr = np.concatenate([[0.0], GR]); ss = np.concatenate([[GS[0]], GS]); Mgas_prof = float(TRAPZ(2 * math.pi * rr * ss, rr)) * 1e6
    KA["KA5 Sigma_gas integral / (1.36 x M_HI) (|ratio-1|, gate 0.25)"] = (abs(Mgas_prof / (HE_PAPER * 10 ** LOGMHI) - 1), 0.25)
    # KA6: Sersic normalisation: numerical integral of star_sigma_on = M* (1e-3)
    rgf = np.arange(0.0005, 60, 0.001); ms = float(TRAPZ(2 * math.pi * rgf * KPC * star_sigma_on(rgf, 0.5) * KPC, rgf)) / MSUN
    KA["KA6 Sersic integral / 10^8.31"] = (abs(ms / 10 ** LOGMS - 1), 1e-3)
    # KA7: monopole at 400 kpc vs G M / R^2 by hand (central baryons)
    Mtot = Mgas_prof / HE_PAPER * HE + mstar(0.5)
    gfar = float(disc_g(np.array([400.0]), RG, gas_sigma_on(RG) + star_sigma_on(RG, 0.5), HZ)[0])
    KA["KA7 monopole at 400 kpc vs G M / R^2 by hand"] = (abs(gfar / (6.674e-11 * Mtot * 1.989e30 / (400 * 3.0857e19) ** 2) - 1), 0.01)
    # KA8: RCF1 kernel by hand at y = 0.04
    KERNEL = "rcf1"; yv = 0.04; grc = float(g_law(np.array([yv * a0c]), a0c, 0.0)[0]); KERNEL = "simple"
    KA["KA8 RCF1 kernel by hand at y = 0.04"] = (0.0 if MUT else abs(grc / (yv * a0c / (1 - math.exp(-math.sqrt(yv)))) - 1), 1e-12)
    P("U320: sealed baryons-only prediction for UGCA 320 (DDO 161). TEST lane, pre-grade. Adopts nothing. kappa = 1/2 FITTED; not theory closed." + ("  MUTATION: kernel = 1" if MUT else ""))
    P("\nKnown answers:")
    for k, (val, tol) in KA.items():
        P(f"  [{'PASS' if val <= tol else 'FAIL'}] {k}: {val:.3e} (tol {tol})")
    P(f"  gas mass from the profile (paper's 1.36): {Mgas_prof:.4e} Msun; x 1.33 / 1.36 = {Mgas_prof / 1.36 * 1.33:.4e}; M* (Upsilon 0.5) = {mstar(0.5):.4e}; M_b = {Mtot:.4e}")
    KAFAIL = [k for k, (v, t) in KA.items() if v > t]

    Rg = np.round(np.arange(0.5, 12.01, 0.5), 3)
    rows = []; RES = dict(lane="U320", date="2026-11-19", note="Adopts nothing. kappa = 1/2 FITTED; not theory closed.",
                          KA={k: dict(value=v, tol=t) for k, (v, t) in KA.items()}, M_gas_profile_1p36=Mgas_prof, M_b_central=Mtot, foot={})
    P("\nPredicted curve (km/s) at the paper's radii scale (D = 6.03 Mpc); bracket = Upsilon {0.2,0.5,0.8} x e_act {0,0.01,0.05} x D +-1 sigma")
    P("   R    gN/a0  | canonical  [lo, hi]      | alt        [lo, hi]      | Newton | RCF1-kernel can/alt | e=0 can")
    gNa = {}
    curves = {}
    for ft in FOOTS:
        vl, vn = predict(Rg, ft); lo, hi = bracket(Rg, ft)
        vr, _ = predict(Rg, ft, kernel="rcf1"); v0, _ = predict(Rg, ft, eact="none")
        curves[ft] = (vl, vn, lo, hi, vr, v0)
    gg, gs = gN_parts(Rg); gNc = HE * gg + 0.5 * gs
    for i, R in enumerate(Rg):
        c = curves["canonical"]; a = curves["alt"]
        P(f"  {R:5.2f}  {gNc[i] / A0['canonical']:.4f} | {c[0][i]:6.2f} [{c[2][i]:6.2f}, {c[3][i]:6.2f}] | {a[0][i]:6.2f} [{a[2][i]:6.2f}, {a[3][i]:6.2f}] | {c[1][i]:6.2f} | {c[4][i]:6.2f} / {a[4][i]:6.2f} | {c[5][i]:6.2f}")
        rows.append(dict(R_kpc=R, gN_over_a0_canonical=round(float(gNc[i] / A0["canonical"]), 5),
                         v_law_canonical=round(float(c[0][i]), 2), v_law_canonical_lo=round(float(c[2][i]), 2), v_law_canonical_hi=round(float(c[3][i]), 2),
                         v_law_alt=round(float(a[0][i]), 2), v_law_alt_lo=round(float(a[2][i]), 2), v_law_alt_hi=round(float(a[3][i]), 2),
                         v_newton=round(float(c[1][i]), 2), v_rcf1kernel_canonical=round(float(c[4][i]), 2), v_rcf1kernel_alt=round(float(a[4][i]), 2)))
    # outer window summary (5 kpc to 11.7 kpc)
    m = (Rg >= 5.0)
    P("\nOuter window R >= 5 kpc (to 12 kpc on this grid): mean v_law canonical {:.2f}, alt {:.2f}, Newton {:.2f}; law / Newton {:.2f} / {:.2f}".format(
        curves["canonical"][0][m].mean(), curves["alt"][0][m].mean(), curves["canonical"][1][m].mean(),
        curves["canonical"][0][m].mean() / curves["canonical"][1][m].mean(), curves["alt"][0][m].mean() / curves["canonical"][1][m].mean()))
    for ft in FOOTS:
        RES["foot"][ft] = dict(deep_pointmass_vflat=(G * Mtot * MSUN * A0[ft]) ** 0.25 / 1e3)
    P("  deep point-mass v_flat (G M_b a0)^(1/4): canonical {:.2f}, alt {:.2f} km/s".format(RES["foot"]["canonical"]["deep_pointmass_vflat"], RES["foot"]["alt"]["deep_pointmass_vflat"]))
    # reported variants at 6, 8, 10, 11 kpc (canonical)
    Rv = np.array([6.0, 8.0, 10.0, 11.0])
    P("\nReported variants (canonical, at R = 6 / 8 / 10 / 11 kpc):")
    for lab, kw in (("central", {}), ("helium 1.36", dict(he=1.36)), ("h 0.1", dict(h=0.1)), ("h 0.5", dict(h=0.5)), ("gas tail extrapolated", dict(extrap=True)),
                    ("Newtonian-source e 0.01", dict(eact=0.01, reading="newtonian")), ("e_act 0", dict(eact="none")), ("e_act 0.05", dict(eact="high")),
                    ("Upsilon 0.2", dict(ups="low")), ("Upsilon 0.8", dict(ups="high")), ("D -1 sigma", dict(D=DLO)), ("D +1 sigma", dict(D=DHI)), ("RCF1 kernel", dict(kernel="rcf1")), ("gas scaled to 1.33 x 10^8.96", dict(he=HE * HE_PAPER * 10 ** LOGMHI / Mgas_prof))):
        vv, _ = predict(Rv, "canonical", **kw); P(f"  {lab:24s} " + "  ".join(f"{x:6.2f}" for x in vv))
    if MUT:
        open(os.path.join(HERE, "u320_mut.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0)
    if KAFAIL:
        P("A KNOWN ANSWER FAILED -> NO PREDICTION"); open(os.path.join(HERE, "u320.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1)
    with open(os.path.join(HERE, "prediction_table.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    json.dump(RES, open(os.path.join(HERE, "u320_results.json"), "w"), indent=1, default=float)
    P("\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.")
    open(os.path.join(HERE, "u320.out"), "w").write("\n".join(OUT) + "\n")
