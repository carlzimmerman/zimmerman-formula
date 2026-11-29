#!/usr/bin/env python3
"""MIR1 part B: the distance at which form B fits the resolved curve of AGC 242019 (Shi+2021, arXiv 2101.01282, table
tab_ring_result), sealed before any TRGB / SBF distance. Criteria: FROZEN_CRITERIA.md part B.
Law and actual-field inversion COPIED from FRD1 / U320. Writes agc242019.out, agc242019.json.
    python3 agc242019.py         (MUTATE=1 -> nu = 1, agc242019_mut.out)
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("MUTATE", "") == "1"
TRAPZ = getattr(np, "trapezoid", None) or np.trapz
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

G, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10, "MOND1.2": 1.2e-10}
FOOTS = ("canonical", "alt")
D0 = 30.8
# Shi+2021 Table (HI rings): R kpc, V_rot, eV_rot, V_circ, eV_circ, sigma, V_gas (He 1.36), V_star (Ups 0.6), inc
HI = np.array([
 (0.67, 10.4, 1.2, 10.6, 1.2, 4.5, 0.2, 1.9, 73.0),
 (2.02, 14.5, 1.3, 15.5, 1.2, 7.7, 4.1, 4.5, 72.5),
 (3.36, 22.3, 1.4, 23.5, 1.3, 7.7, 8.2, 8.3, 73.1),
 (4.71, 29.4, 1.8, 30.7, 1.7, 7.0, 11.3, 10.4, 73.2),
 (6.06, 33.8, 1.6, 35.0, 1.5, 6.5, 15.0, 10.6, 72.4),
 (7.40, 36.5, 1.6, 37.5, 1.6, 5.8, 19.1, 10.1, 71.2),
 (8.75, 40.4, 2.0, 40.9, 2.0, 4.6, 22.4, 9.6, 70.2)])
HA = np.array([(1.51, 16.8, 1.6, 2.5, 3.5), (2.78, 22.2, 1.3, 6.7, 6.9), (3.45, 24.2, 0.8, 8.4, 8.4), (4.54, 29.6, 2.2, 10.9, 10.3)])
UPS = (0.2, 0.5, 0.8); EACT = (0.0, 0.01, 0.05); DINC = (-3.0, 0.0, 3.0)
CEN = (0.5, 0.01, 0.0)
DG = np.round(np.arange(3.0, 50.0001, 0.01), 2)

def nu(y):
    if MUT: return np.ones_like(np.asarray(y, float))
    y = np.maximum(np.asarray(y, float), 1e-14); return 0.5 + np.sqrt(0.25 + 1.0 / y)
MU = np.linspace(-1.0, 1.0, 2001)
def g_law(gN, a0, eN):
    gb = np.asarray(gN, float) / a0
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

def curve_parts(rows, ups, he=1.33, vcol=3, ecol=4, vg=6, vs=7, inc_col=8):
    R = rows[:, 0]; gN = (rows[:, vg] ** 2 * he / 1.36 + rows[:, vs] ** 2 * ups / 0.6) * 1e6 / (R * KPC)
    return R, gN
def fit(model, ups, e, dinc, rows=HI, vcol=3, ecol=4, he=1.33):
    R, gN = curve_parts(rows, ups, he)
    if model == "Newton": gp = gN
    else: gp = g_law(gN, A0[model], invert(e))
    inc = rows[:, 8] if rows.shape[1] > 8 else np.full(len(R), 72.0)
    Vo = rows[:, vcol] * np.sin(np.radians(inc)) / np.sin(np.radians(inc + dinc))
    sig = np.sqrt(rows[:, ecol] ** 2 + (Vo / np.tan(np.radians(inc)) * math.radians(3.0)) ** 2)
    Vp = np.sqrt(np.outer(DG / D0, gp * R * KPC)) / 1e3          # (nD, nR)
    chi = (((Vo[None, :] - Vp) / sig[None, :]) ** 2).sum(1)
    j = int(np.argmin(chi)); ok = np.where(chi <= chi[j] + 1.0)[0]
    return dict(D=float(DG[j]), lo=float(DG[ok.min()]), hi=float(DG[ok.max()]), chi2=float(chi[j]), dof=len(R) - 1,
                edge=bool(j == 0 or j == len(DG) - 1), Vo=Vo, gp=gp, R=R)
def resid_at(model, D, ups=0.5, e=0.01):
    R, gN = curve_parts(HI, ups); gp = gN if model == "Newton" else g_law(gN, A0[model], invert(e))
    Vp = np.sqrt(gp * R * KPC * D / D0) / 1e3
    return float(np.median(np.log10(HI[:, 3] / Vp)))

# ---------------- velocity frames ----------------
RA, DEC, VH = 218.47242, 1.48681, 1840.4
def gal(ra, dec):
    Rm = np.array([[-0.0548755604, -0.8734370902, -0.4838350155], [0.4941094279, -0.4448296300, 0.7469822445],
                   [-0.8676661490, -0.1980763734, 0.4559837762]])
    a, d = math.radians(ra), math.radians(dec); v = Rm @ np.array([math.cos(d) * math.cos(a), math.cos(d) * math.sin(a), math.sin(d)])
    return math.degrees(math.atan2(v[1], v[0])) % 360, math.degrees(math.asin(v[2]))
def apex(l, b, la, ba, va):
    l, b, la, ba = map(math.radians, (l, b, la, ba))
    return va * (math.cos(b) * math.cos(ba) * math.cos(l - la) + math.sin(b) * math.sin(ba))
def sep(ra1, d1, ra2, d2):
    ra1, d1, ra2, d2 = map(math.radians, (ra1, d1, ra2, d2))
    return math.degrees(math.acos(math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(ra1 - ra2)))
L, B = gal(RA, DEC)
V_LG = VH + apex(L, B, 93.0, -4.0, 316.0)          # Karachentsev & Makarov 1996
V_CMB = VH + apex(L, B, 264.021, 48.253, 369.82)   # Planck 2018 dipole
VFRAME = {"Mould (Shi)": 2237.0, "LG": V_LG, "CMB": V_CMB}
DD = np.linspace(0.5, 80.0, 15901)
def pD(Vf, H0, sv):
    p = DD ** 2 * np.exp(-0.5 * ((Vf - H0 * DD) / sv) ** 2); return p / TRAPZ(p, DD)
def pD_gauss(mu, s):
    p = np.exp(-0.5 * ((DD - mu) / s) ** 2); return p / TRAPZ(p, DD)
def prob(p, lo, hi):
    m = (DD >= lo) & (DD <= hi); return float(TRAPZ(p[m], DD[m])) if m.sum() > 1 else 0.0

if __name__ == "__main__":
    KA = {}
    x_si = 3e-11; a0c = A0["canonical"]; hand = 0.5 * x_si + math.sqrt(0.25 * x_si ** 2 + a0c * x_si)
    KA["KA2 glaw by hand in SI"] = (0.0 if MUT else abs(float(g_law(np.array([x_si]), a0c, 0.0)[0]) / hand - 1), 1e-12)
    ei = invert(0.01); KA["KA3 inversion round trip"] = (abs(float(nu(ei)) * ei / 0.01 - 1), 1e-9)
    # KA9: V_gas(8.75) vs point-mass gas (1.36 x 8.51e8) at 30.8 Mpc, |ratio - 1| <= 0.15 (disc vs sphere; transcription check)
    vpm = math.sqrt(G * 1.36 * 8.51e8 * MSUN / (8.75 * KPC)) / 1e3
    KA["KA9 Shi V_gas(8.75) vs point-mass gas (transcription, 15 %)"] = (abs(22.4 / vpm - 1), 0.15)
    # KA10: g_N invariance with D (the same angular ring): computed explicitly at f = 0.5
    R, gN = curve_parts(HI, 0.5); f = 0.5; gN2 = (HI[:, 6] ** 2 * f * 1.33 / 1.36 + HI[:, 7] ** 2 * f * 0.5 / 0.6) * 1e6 / (f * R * KPC)
    KA["KA10 g_N per ring independent of D"] = (float(np.max(np.abs(gN2 / gN - 1))), 1e-12)
    mond = fit("MOND1.2", *CEN)
    KA["KA11 MOND a0 1.2e-10 central D within 12.5 +- 2.0 Mpc (Lelli 2024, provisional)"] = (0.0 if MUT else max(0.0, abs(mond["D"] - 12.5) - 2.0), 0.0)
    P("MIR1 part B: AGC 242019 sealed form B distance. Adopts nothing. kappa = 1/2 FITTED; not theory closed." + ("  MUTATION nu = 1" if MUT else ""))
    P("Known answers:")
    for k, (val, tol) in KA.items(): P(f"  [{'PASS' if val <= tol else 'FAIL'}] {k}: {val:.3e} (tol {tol})")
    P(f"  MOND 1.2e-10 central fit: D = {mond['D']:.2f} [{mond['lo']:.2f}, {mond['hi']:.2f}] chi2 {mond['chi2']:.2f} / {mond['dof']}")
    if MUT:
        a = fit("canonical", *CEN); b = fit("Newton", *CEN)
        P(f"MUTATE: form B D {a['D']} vs Newton D {b['D']}; max |g_B - g_N| / g_N = {float(np.max(np.abs(a['gp'] / b['gp'] - 1))):.2e}")
        open(os.path.join(HERE, "agc242019_mut.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0)
    if any(v > t for v, t in KA.values()):
        P("KNOWN ANSWER FAILED -> NO SEAL"); open(os.path.join(HERE, "agc242019.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1)
    P(f"  galactic l, b = {L:.3f}, {B:.3f}; separation from M87 {sep(RA, DEC, 187.70593077, 12.39112325):.1f} deg")
    P(f"  frames: heliocentric {VH}, LG {V_LG:.1f}, CMB {V_CMB:.1f}, Mould-corrected (Shi) 2237")

    RES = dict(lane="MIR1-B", criteria_sha256=open(os.path.join(HERE, "CRITERIA_SHA256.txt")).read().split()[0], fits={}, seal={}, prob={})
    for model in ("canonical", "alt", "MOND1.2", "Newton"):
        P(f"\n== {model}: best-fit distance per corner (Ups_3.6, e_act, d_inc) ==")
        cs = {}
        for c in itertools.product(UPS, EACT, DINC):
            r = fit(model, *c); cs[c] = r
            P(f"  {str(c):18s} D {r['D']:6.2f} [{r['lo']:6.2f}, {r['hi']:6.2f}] chi2 {r['chi2']:7.2f}/{r['dof']}{'  (grid edge)' if r['edge'] else ''}")
        c0 = cs[CEN]; lo = min(r["lo"] for r in cs.values()); hi = max(r["hi"] for r in cs.values())
        P(f"  CENTRAL D = {c0['D']:.2f} Mpc [{c0['lo']:.2f}, {c0['hi']:.2f}] (Delta chi2 = 1), chi2/dof {c0['chi2'] / c0['dof']:.2f}; SEALED WINDOW [{lo:.2f}, {hi:.2f}] Mpc")
        RES["fits"][model] = {str(k): dict(D=v["D"], lo=v["lo"], hi=v["hi"], chi2=v["chi2"]) for k, v in cs.items()}
        RES["seal"][model] = dict(D_central=c0["D"], D_central_lo=c0["lo"], D_central_hi=c0["hi"], chi2_dof=c0["chi2"] / c0["dof"], window=[lo, hi],
                                  shape="poor shape" if c0["chi2"] / c0["dof"] > 3 else "acceptable shape")
        # residual pattern at the central best fit
        Vp = np.sqrt(c0["gp"] * c0["R"] * KPC * c0["D"] / D0) / 1e3
        P("  residuals at central best fit (km/s, obs - pred): " + " ".join(f"{a - b:+.1f}" for a, b in zip(c0["Vo"], Vp)))
        P(f"  median log10(V_obs / V_pred) at D = 30.8 (central corner): {resid_at(model, 30.8):+.3f}")
    P("\n== reported variants (central corner) ==")
    for model in FOOTS:
        a = fit(model, 0.6, 0.01, 0.0); P(f"  {model}: Shi's Ups 0.6 -> D {a['D']:.2f}")
        a = fit(model, 0.5, 0.01, 0.0, vcol=1, ecol=2); P(f"  {model}: V_rot (no asymmetric drift) -> D {a['D']:.2f}")
        a = fit(model, 0.5, 0.01, 0.0, he=1.36); P(f"  {model}: helium 1.36 -> D {a['D']:.2f}")
        ha = np.column_stack([HA[:, 0], HA[:, 1], HA[:, 2], HA[:, 1], HA[:, 2], np.zeros(4), HA[:, 3], HA[:, 4], np.full(4, 72.0)])
        a = fit(model, 0.5, 0.01, 0.0, rows=ha); P(f"  {model}: Halpha points only -> D {a['D']:.2f} [{a['lo']:.2f}, {a['hi']:.2f}]")
        a = fit(model, 0.5, 0.01, 0.0, rows=HI[2:]); P(f"  {model}: outer 5 HI rings only -> D {a['D']:.2f} [{a['lo']:.2f}, {a['hi']:.2f}]")

    P("\n== probability that an independent distance lands in the sealed window ==")
    models = {}
    for fr, Vf in VFRAME.items():
        for H0 in (70.0, 73.0):
            for sv in (150.0, 250.0, 400.0):
                models[f"{fr}, H0 {H0:.0f}, sigma_v {sv:.0f}"] = pD(Vf, H0, sv)
    models["Lelli 2024 Gaussian 30.8 +- 7.7"] = pD_gauss(30.8, 7.7)
    cen_key = "Mould (Shi), H0 70, sigma_v 250"
    for model in ("canonical", "alt", "MOND1.2"):
        lo, hi = RES["seal"][model]["window"]
        pr = {k: prob(p, lo, hi) for k, p in models.items()}
        ple = {k: prob(p, 0.5, hi) for k, p in models.items()}
        RES["prob"][model] = dict(window=[lo, hi], central=pr[cen_key], all=pr, P_le_hi=ple)
        flowonly = [v for k, v in pr.items() if not k.startswith("Lelli")]
        P(f"  {model}: window [{lo:.2f}, {hi:.2f}] Mpc; central model ({cen_key}) P = {pr[cen_key]:.2e}; range over flow models "
          f"[{min(flowonly):.2e}, {max(flowonly):.2e}]; Lelli Gaussian {pr['Lelli 2024 Gaussian 30.8 +- 7.7']:.2e}")
        for k in models: P(f"      {k:36s} P(in window) {pr[k]:.2e}   P(D <= {hi:.1f}) {ple[k]:.2e}")
    for k, p in models.items():
        m = TRAPZ(DD * p, DD); RES.setdefault("flow_mean_D", {})[k] = float(m)
    P("  mean D of each distance model: " + "; ".join(f"{k}: {v:.1f}" for k, v in RES["flow_mean_D"].items()))
    json.dump(RES, open(os.path.join(HERE, "agc242019.json"), "w"), indent=1, default=float)
    P("\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.")
    open(os.path.join(HERE, "agc242019.out"), "w").write("\n".join(OUT) + "\n")
