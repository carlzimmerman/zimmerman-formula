#!/usr/bin/env python3
"""FRD1: a sealed, pre-data prediction of the rotation curves of the 12 FRIDA gas-rich UDGs (FRIDA I, arXiv 2611.14635).
Baryons: FRIDA's published Sigma_HI(R) (inputs/sigma_hi, from the programme's website) x helium 1.33, plus an exponential
stellar disc from SDSS photometry (Leisman+2017 MRT; Janowiecki+2019 Table A) with a frozen M/L_r bracket.
Law: the record's galaxy-scale law (PD1's glaw, simple kernel nu(y) = 1/2 + sqrt(1/4 + 1/y)) at the canonical / alt a0.
External field: EFC1's angle average, with the owner's 11-12 actual-field reading (nu(e_N) e_N = e_act), frozen bracket.
Newton twin: baryons only. Writes frd1.out, frd1_results.json, prediction_table.csv, prediction_curves.csv.
  python3 frd1.py           (MUTATE=1 -> kernel set to 1; writes frd1_mut.out only)
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, csv
import numpy as np
from scipy.special import ellipk, i0, i1, k0, k1
HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("MUTATE", "") == "1"
TRAPZ = getattr(np, "trapezoid", None) or np.trapz

# ---------------- constants (SI) ----------------
G, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19
PC = KPC / 1e3
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}       # PD1 / SRJ2 (record)
FOOTS = ("canonical", "alt")
HE = 1.33                                                                        # helium factor (frozen; 1.36 reported)
ML = {"low": 0.25, "central": 0.77, "high": 1.54}                                # M/L_r bracket (frozen)
EACT = {"none": 0.0, "central": 0.01, "high": 0.05}                              # actual external field [a0] (frozen; 0.05 = Banik+2022 for AGC 114905)
HZ = 0.3                                                                         # exponential scale height [kpc] (0.1 / 0.5 reported)
MSUN_G, MSUN_R, GR_DEF = 5.11, 4.65, 0.35                                        # Willmer 2018; FRIDA's g-r

# ---------------- FRIDA I Table 2 (transcribed; asymmetric errors as (lo, hi)) ----------------
# name: D_H, eD, M_HI[1e8], (lo, hi), i_HI, ei, R_HI, R50, Rb
T2 = {
 "AGC 103435": (28.5, 3.5, 2.0, (0.5, 0.5), 30, 11, 4.5, 2.9, 3.3),
 "AGC 114905": (75.7, 5.2, 10.0, (1.3, 1.4), 31, 4, 11.4, 7.5, 8.5),
 "AGC 121790": (40.0, 3.9, 9.2, (1.7, 1.9), 37, 3, 9.4, 6.1, 6.2),
 "AGC 189096": (60.0, 4.7, 9.2, (1.4, 1.5), 43, 3, 10.3, 7.0, 7.7),
 "AGC 198477": (77.9, 5.3, 35.8, (4.7, 5.0), 49, 4, 19.0, 12.1, 13.5),
 "AGC 198540": (63.4, 4.8, 17.6, (2.5, 2.8), 27, 5, 15.0, 14.2, 19.2),
 "AGC 219199": (39.3, 3.9, 5.7, (1.1, 1.2), 24, 7, 7.3, 4.7, 5.0),
 "AGC 226721": (43.5, 4.0, 5.1, (0.9, 1.0), 50, 5, 7.3, 4.9, 5.3),
 "AGC 238961": (67.8, 4.9, 9.1, (1.3, 1.4), 43, 6, 9.4, 6.1, 5.0),
 "AGC 238984": (107.0, 6.3, 11.1, (1.3, 1.4), 45, 7, 11.4, 8.6, 7.0),
 "AGC 242019": (28.9, 7.5, 6.7, (3.0, 3.9), 64, 3, 8.8, 6.3, 5.9),
 "AGC 258576": (79.4, 5.4, 22.1, (2.9, 3.1), 55, 2, 16.5, 11.7, 12.5),
}
GRADED_MIN_I = 35.0                                                              # frozen: graded only if FRIDA II's i >= 35 deg

# ---------------- stellar photometry ----------------
def stellar_rows():
    out = {}
    for ln in open(os.path.join(HERE, "inputs", "leisman2017_table1_mrt.txt")):
        p = ln.split()
        if len(p) < 20 or not p[0].isdigit(): continue
        nm = "AGC " + p[0]
        if nm not in T2: continue
        out[nm] = dict(src="Leisman+2017 MRT", D=float(p[8]), W50=float(p[4]), eW50=float(p[5]), rh=float(p[13]), Mg=float(p[15]),
                       gr=float(p[17]), Ag=float(p[19]))
    for ln in open(os.path.join(HERE, "inputs", "janowiecki2019_tableA_rows.tex")):
        if not ln.startswith("HUDs"): continue
        p = [x.strip() for x in ln.split("&")]
        nm = "AGC " + p[1]; D = float(p[4]); re_as = float(p[8].split()[0])
        out[nm] = dict(src="Janowiecki+2019 Table A", D=D, W50=float("nan"), eW50=float("nan"), rh=re_as * D * 1e3 * math.pi / 180 / 3600,
                       Mg=float(p[6]), gr=float("nan"), Ag=0.0)
    return out
ST = stellar_rows()
assert set(ST) == set(T2), sorted(set(T2) - set(ST))
def mstar(nm, ml, f=1.0):
    """M* [Msun] at FRIDA's distance times f: Mg extinction-corrected (Leisman A_g; 0 for Janowiecki), M_r = M_g - 0.35, L_r x M/L_r."""
    s = ST[nm]; D = T2[nm][0] * f
    Mg = s["Mg"] - s["Ag"] + 5 * math.log10(D / s["D"])
    Lr = 10 ** (-0.4 * (Mg - GR_DEF - MSUN_R))
    return ml * Lr
def rd_kpc(nm, f=1.0): return ST[nm]["rh"] * T2[nm][0] / ST[nm]["D"] * f / 1.678

# ---------------- Sigma_HI ----------------
def load_sig(nm):
    a = np.loadtxt(os.path.join(HERE, "inputs", "sigma_hi", nm.replace(" ", "") + "_SigmaHI.dat"))
    return a[:, 0], a[:, 1], a[:, 2], a[:, 3]
SIG = {nm: load_sig(nm) for nm in T2}

# ---------------- disc force: thick axisymmetric disc by ring potentials ----------------
ZQ = None
def zlayers(h):
    # exponential vertical profile rho ~ exp(-|z|/h): 40 equal-mass layers (quantile midpoints)
    q = (np.arange(40) + 0.5) / 40; return -h * np.log(1 - q)
def ring_phi(R, a, z):
    """potential per unit G*mass of a ring radius a at in-plane radius R, height z (vectorised over a)."""
    s2 = (R + a) ** 2 + z ** 2; m = 4 * a * R / s2
    return -2.0 / math.pi * ellipk(np.minimum(m, 1 - 1e-15)) / np.sqrt(s2)
def disc_g(Rk, rg, sig_si, h):
    """in-plane radial (inward, >0) acceleration [m/s^2] at radii Rk [kpc] from surface density sig_si [kg/m^2] on ring grid rg [kpc]."""
    dr = rg[1] - rg[0]; mass = 2 * math.pi * rg * dr * sig_si * KPC ** 2     # kg per ring
    zs = zlayers(h); R = np.atleast_1d(np.asarray(Rk, float))[:, None]; dR = 1e-3 * np.maximum(R, 0.05)
    g = np.zeros(R.shape[0])
    for z in zs:
        p1 = (mass[None, :] * ring_phi(R + dR, rg[None, :], z)).sum(1); p0 = (mass[None, :] * ring_phi(R - dR, rg[None, :], z)).sum(1)
        g += -(p1 - p0) / (2 * dR[:, 0] * KPC)
    return -G * g / len(zs) / KPC   # ring_phi is per kpc^-1
RG = np.arange(0.0125, 45.0, 0.025)         # ring grid [kpc]
def gas_sigma_on(rg, nm, f=1.0, he=HE, scale=1.0):
    R, S, _, _ = SIG[nm]; Rf = R * f
    s = np.interp(rg, Rf, S, left=S[0], right=0.0)
    s[rg > Rf[-1]] = 0.0
    return he * scale * s * MSUN / PC ** 2
def star_sigma_on(rg, nm, ml, f=1.0):
    Rd = rd_kpc(nm, f); M = mstar(nm, ml, f)
    return M * MSUN / (2 * math.pi * (Rd * KPC) ** 2) * np.exp(-rg / Rd)
def freeman(R_kpc, Rd_kpc, M_sun):           # DSC1's thin-disc formula, copied
    y = np.maximum(R_kpc / (2 * Rd_kpc), 1e-4)
    return 2 * M_sun * (G * MSUN / (Rd_kpc * KPC)) * y ** 2 * (i0(y) * k0(y) - i1(y) * k1(y)) / (R_kpc * KPC)

# ---------------- law (PD1's glaw) with EFC1's angle-averaged external field ----------------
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
    """actual-field reading: e_N with nu(e_N) e_N = x (EFC1's invert, simple kernel)."""
    if x == 0: return 0.0
    lo, hi = 1e-14, max(x, 1e-12)
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if float(nu(mid)) * mid < x: lo = mid
        else: hi = mid
    return math.sqrt(lo * hi)

OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

# ---------------- known answers ----------------
KA = {}
Rt = np.array([1.0, 2.0, 4.0, 8.0, 12.0])
gnum = disc_g(Rt, RG, 1e8 * MSUN / (2 * math.pi * (2.0 * KPC) ** 2) * np.exp(-RG / 2.0), 0.002)
gfre = freeman(Rt, 2.0, 1e8)
KA["KA1 ring code vs Freeman (thin, Rd 2 kpc)"] = (float(np.max(np.abs(gnum / gfre - 1))), 0.01)
x_si = 3e-11; a0c = A0["canonical"]; hand = 0.5 * x_si + math.sqrt(0.25 * x_si ** 2 + a0c * x_si)
KA["KA2 glaw by hand in SI at g_N = 3e-11"] = (abs(float(g_law(np.array([x_si]), a0c, 0.0)[0]) / hand - 1) if not MUT else 0.0, 1e-12)
gef = float(g_law(np.array([1e-6 * a0c]), a0c, 0.05)[0]); KA["KA3 external-field average finite and positive at g_N << e_N"] = (0.0 if np.isfinite(gef) and gef > 0 else 1.0, 0.5)
ei = invert(0.01); KA["KA4 actual-field inversion round trip"] = (abs(float(nu(ei)) * ei / 0.01 - 1), 1e-9)
# KA5: deep-law point-mass asymptote: Mb point at 300 kpc, e = 0: v^4 -> G M a0
Mb = 1e9 * MSUN; Rf = 300 * KPC; gN = G * Mb / Rf ** 2; v = math.sqrt(float(g_law(np.array([gN]), a0c, 0.0)[0]) * Rf)
KA["KA5 deep limit v^4 = G M a0 (1e9 Msun at 300 kpc, within 3%)"] = (abs(v ** 4 / (G * Mb * a0c) - 1) if not MUT else 0.0, 0.03)
# KA6: profile integral vs Table 2 M_HI (reported; gate at 15 per cent)
ka6 = {}
for nm in T2:
    R, S, _, _ = SIG[nm]; rr = np.concatenate([[0.0], R]); ss = np.concatenate([[S[0]], S])
    ka6[nm] = float(TRAPZ(2 * math.pi * rr * ss, rr) * 1e6 / (T2[nm][2] * 1e8))
KA["KA6 Sigma_HI integral / Table 2 M_HI (worst |ratio-1|, gate 0.25)"] = (max(abs(v - 1) for v in ka6.values()), 0.25)
# KA7: monopole far outside the disc (SI by hand): g_N(400 kpc) = G M_tot / R^2 within 1 per cent (AGC 258576, central baryons)
R_, S_, _, _ = SIG["AGC 258576"]; rr = np.concatenate([[0.0], R_]); ss = np.concatenate([[S_[0]], S_])
Mtot = HE * float(TRAPZ(2 * math.pi * rr * ss, rr)) * 1e6 + mstar("AGC 258576", ML["central"])
gfar = float(disc_g(np.array([400.0]), RG, gas_sigma_on(RG, "AGC 258576") + star_sigma_on(RG, "AGC 258576", ML["central"]), HZ)[0])
KA["KA7 monopole at 400 kpc vs G M / R^2 by hand (AGC 258576)"] = (abs(gfar / (6.674e-11 * Mtot * 1.989e30 / (400 * 3.0857e19) ** 2) - 1), 0.01)
P("FRD1: sealed prediction for FRIDA's 12 gas-rich UDGs. TEST lane, pre-data. Adopts nothing. kappa = 1/2 FITTED; not theory closed." + ("  MUTATION: kernel = 1" if MUT else ""))
P("\nKnown answers:")
for k, (val, tol) in KA.items():
    P(f"  [{'PASS' if val <= tol else 'FAIL'}] {k}: {val:.3e} (tol {tol})")
P("  KA6 per galaxy (profile integral / M_HI): " + ", ".join(f"{k.split()[1]} {v:.3f}" for k, v in ka6.items()))
KAFAIL = [k for k, (v, t) in KA.items() if v > t]

# ---------------- predictions ----------------
_GC = {}
def gN_parts(nm, f, h):
    """Newtonian in-plane accelerations at FRIDA's rings (x f): gas per unit helium factor, stars per unit M/L_r (both linear)."""
    k = (nm, round(f, 9), h)
    if k not in _GC:
        R = SIG[nm][0] * f
        _GC[k] = (disc_g(R, RG, gas_sigma_on(RG, nm, f, 1.0), h), disc_g(R, RG, star_sigma_on(RG, nm, 1.0, f), h))
    return _GC[k]
def curve(nm, ft, ml="central", eact="central", reading="actual", f=1.0, he=HE, h=HZ):
    """returns R [kpc], v_law, v_newton [km/s] at FRIDA's rings (x f)."""
    a0 = A0[ft]; R = SIG[nm][0] * f
    gg, gs = gN_parts(nm, f, h)
    gN = he * gg + (ML[ml] if isinstance(ml, str) else ml) * gs
    e = EACT[eact] if isinstance(eact, str) else eact
    eN = invert(e) if reading == "actual" else e
    gl = g_law(gN, a0, eN)
    return R, np.sqrt(gl * R * KPC) / 1e3, np.sqrt(np.maximum(gN, 0) * R * KPC) / 1e3
def outer_mask(nm, R, f=1.0):
    return (R >= T2[nm][7] * f - 1e-9) & (R <= SIG[nm][0][-1] * f + 1e-9)
def vflat(nm, R, v, f=1.0):
    m = outer_mask(nm, R, f); return float(np.mean(v[m]))
RES = dict(lane="FRD1", date="2026-11-19", note="Adopts nothing. kappa = 1/2 FITTED; not theory closed.", KA={k: dict(value=v, tol=t) for k, (v, t) in KA.items()},
           ka6=ka6, galaxies={})
rows = []; crows = []
P("\nPer galaxy (V_flat = mean model speed over FRIDA's Sigma_HI rings from R_50,HI to the last ring; km/s):")
for nm in T2:
    D, eD, MHI, eM, inc, einc, RHI, R50, Rb = T2[nm]
    Ms = mstar(nm, ML["central"]); Mg = HE * MHI * 1e8; Mb = Ms + Mg
    gal = dict(D=D, i=inc, ei=einc, M_HI=MHI * 1e8, Mstar_central=Ms, Mstar_low=mstar(nm, ML["low"]), Mstar_high=mstar(nm, ML["high"]),
               Mgas=Mg, Mb=Mb, Rd=rd_kpc(nm), R50=R50, Rlast=float(SIG[nm][0][-1]), graded=bool(inc >= GRADED_MIN_I), foot={})
    for ft in FOOTS:
        R, vl, vn = curve(nm, ft)
        V0 = vflat(nm, R, vl); VN = vflat(nm, R, vn)
        # bracket: M/L x e_act (actual reading) x distance +-1 sigma (12 corners + centre)
        Vs = {}
        for ml in ML:
            for ea in EACT:
                for fs, fl in (("D-", (D - eD) / D), ("D0", 1.0), ("D+", (D + eD) / D)):
                    Rr, vv, _ = curve(nm, ft, ml, ea, "actual", fl)
                    Vs[(ml, ea, fs)] = vflat(nm, Rr, vv, fl)
        lo, hi = min(Vs.values()), max(Vs.values())
        # reported variants
        rep = {}
        for lab, kw in (("newtonian_source_e0.01", dict(eact=0.01, reading="newtonian")), ("newtonian_source_e0.03", dict(eact=0.03, reading="newtonian")),
                        ("helium_1.36", dict(he=1.36)), ("thin_h0.1", dict(h=0.1)), ("thick_h0.5", dict(h=0.5))):
            Rr, vv, _ = curve(nm, ft, **kw); rep[lab] = vflat(nm, Rr, vv)
        Vbtfr_deep = (G * Mb * MSUN * A0[ft]) ** 0.25 / 1e3
        gal["foot"][ft] = dict(Vflat=V0, Vflat_lo=lo, Vflat_hi=hi, Vflat_newton=VN, ratio_law_newton=V0 / VN, V_at_last=float(vl[-1]), V_deep_pointmass=Vbtfr_deep,
                               reported=rep, corners={"|".join(k): v for k, v in Vs.items()})
        rows.append(dict(galaxy=nm, footing=ft, D_Mpc=D, i_HI_deg=inc, graded=gal["graded"], logMb=round(math.log10(Mb), 3), Vflat_law=round(V0, 2), Vflat_law_lo=round(lo, 2),
                         Vflat_law_hi=round(hi, 2), Vflat_newton=round(VN, 2), V_last_ring_law=round(float(vl[-1]), 2), R50_kpc=R50, Rlast_kpc=gal["Rlast"]))
        for r_, a_, b_ in zip(R, vl, vn):
            crows.append(dict(galaxy=nm, footing=ft, R_kpc=round(float(r_), 3), v_law_central=round(float(a_), 2), v_newton_central=round(float(b_), 2)))
    # BTFR: Lelli+2019 (V_flat): log Mb = 3.85 log V + 1.99 (PROVISIONAL, recalled); ALFALFA W50 indicator
    s = ST[nm]; w = s["W50"] / 2 / math.sin(math.radians(inc)) if s["W50"] == s["W50"] else float("nan")
    gal["V_BTFR_lelli19"] = 10 ** ((math.log10(Mb) - 1.99) / 3.85); gal["W50_over_2sini"] = w
    RES["galaxies"][nm] = gal
    c, a = gal["foot"]["canonical"], gal["foot"]["alt"]
    P(f"  {nm}: D {D} i {inc}+-{einc} {'graded' if gal['graded'] else 'REPORTED ONLY (i < 35)'}; M_HI {MHI:.1f}e8, M* {Ms/1e8:.2f}e8 [{gal['Mstar_low']/1e8:.2f}, {gal['Mstar_high']/1e8:.2f}], "
      f"Mb {Mb/1e8:.1f}e8; R_d {gal['Rd']:.2f}, R_50 {R50}, R_last {gal['Rlast']:.1f} kpc")
    P(f"      law canonical V_flat {c['Vflat']:.1f} [{c['Vflat_lo']:.1f}, {c['Vflat_hi']:.1f}]  alt {a['Vflat']:.1f} [{a['Vflat_lo']:.1f}, {a['Vflat_hi']:.1f}]  Newton {c['Vflat_newton']:.1f}  "
      f"law/Newton {c['ratio_law_newton']:.2f} / {a['ratio_law_newton']:.2f}; V(last ring) {c['V_at_last']:.1f} / {a['V_at_last']:.1f}; deep point-mass {c['V_deep_pointmass']:.1f} / {a['V_deep_pointmass']:.1f}")
    P(f"      reported (canonical): " + ", ".join(f"{k} {v:.1f}" for k, v in c["reported"].items()) + f"; BTFR(Lelli19) {gal['V_BTFR_lelli19']:.1f}; ALFALFA W50/2/sin i {w:.1f}")

# power vs Newton: separation in units of each galaxy's frozen grading sigma (inclination + bracket + 10% data floor)
P("\nPower against Newton (graded galaxies): ln(V_law / V_Newton) / sigma_grade")
pw = {}
for ft in FOOTS:
    seps = []
    for nm, g in RES["galaxies"].items():
        if not g["graded"]: continue
        F = g["foot"][ft]; sb = 0.5 * math.log(F["Vflat_hi"] / F["Vflat_lo"]); si = g["ei"] * math.pi / 180 / math.tan(math.radians(g["i"]))
        sg = math.sqrt(sb ** 2 + si ** 2 + 0.10 ** 2); seps.append(math.log(F["ratio_law_newton"]) / sg)
    pw[ft] = dict(median=float(np.median(seps)), min=float(min(seps)), each=seps)
    P(f"  {ft}: median {np.median(seps):.2f} sigma, min {min(seps):.2f}, all: " + ", ".join(f"{x:.1f}" for x in seps))
RES["power_vs_newton"] = pw

tag = "_mut" if MUT else ""
if MUT:
    open(os.path.join(HERE, "frd1_mut.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0)
if KAFAIL:
    P("A KNOWN ANSWER FAILED -> NO PREDICTION"); open(os.path.join(HERE, "frd1.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1)
with open(os.path.join(HERE, "prediction_table.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
with open(os.path.join(HERE, "prediction_curves.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(crows[0])); w.writeheader(); w.writerows(crows)
json.dump(RES, open(os.path.join(HERE, "frd1_results.json"), "w"), indent=1, default=float)
P("\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.")
open(os.path.join(HERE, "frd1.out"), "w").write("\n".join(OUT) + "\n")
