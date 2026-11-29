#!/usr/bin/env python3
"""OCS1 grade (FROZEN_CRITERIA.md): form B (ZN4 chain and OTA1 rule; f* 0.034, 0.0615; f_gas 0.100 / 0.120 / 0.145) and LCDM (NFW + 2h)
on the independent stacks D1 (ACT x HSC-Y3, three z bins) and D2 (Planck x HSC-Y3). Writes ocs1_results.json, ocs1.out.
    python3 ocs1_grade.py [--mutate]"""
import os, sys, json, math, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ocs1_formb as F
from colossus.cosmology import cosmology
from colossus.halo import concentration, profile_nfw, profile_outer, mass_defs
cosmo = cosmology.setCosmology("planck18")
MUT = "--mutate" in sys.argv; H = 0.70; LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def rho_c_cat(z):  # catalogue cosmology h 0.70, Om 0.30, M_sun / Mpc^3
    return 2.775e11 * H ** 2 * (0.3 * (1 + z) ** 3 + 0.7)
def r500_cat(M, z): return (3 * M / (4 * math.pi * 500 * rho_c_cat(z))) ** (1 / 3)
def formb(M500_sz, z, fgas, fs, rule, R):
    q = F.qd(z, 0.672); mg = fgas * M500_sz * q ** 2.5; r5 = r500_cat(M500_sz, z) * q
    Rp, ds, _ = F.formb_profile(mg, r5, z, fs, rule); return F.dsig_at(Rp, R, ds)
def lcdm(M500, z, R):
    """NFW (Diemer & Joyce 2019 c) + linear two-halo (Tinker 2010 bias), colossus planck18; R physical Mpc -> Delta Sigma M_sun / pc^2 physical."""
    h = cosmo.h; Mh = M500 * h
    c = concentration.concentration(Mh, "500c", z, model="diemer19")
    pr = profile_nfw.NFWProfile(M=Mh, c=c, z=z, mdef="500c")
    M200m, R200m, _ = mass_defs.changeMassDefinition(Mh, c, z, "500c", "200m")
    from colossus.lss import bias as _bias
    b = _bias.haloBias(M200m, z, "200m", model="tinker10")
    Rk = np.asarray(R) * 1e3 * h   # physical kpc/h
    ds1 = pr.deltaSigma(Rk) * h * 1e-6
    return ds1, ds1 + b * ds_lin(np.asarray(R), z)
_LIN = {}
def ds_lin(R, z):
    """linear matter Delta Sigma (physical M_sun/pc^2) at physical R [Mpc]: rho_m xi_lin projected along the line of sight to +-150 Mpc/h comoving."""
    h = cosmo.h
    if z not in _LIN:
        Rc = np.logspace(-2, 2, 160)   # comoving Mpc/h
        pi = np.r_[0, np.logspace(-3, np.log10(150.0), 600)]
        r = np.sqrt(Rc[:, None] ** 2 + pi[None, :] ** 2); xi = cosmo.correlationFunction(r.ravel(), z).reshape(r.shape)
        rhom = cosmo.rho_m(0) * 1e9   # comoving h^2 M_sun / Mpc^3
        Sig = 2 * rhom * np.trapz(xi, pi, axis=1)   # h M_sun / Mpc^2 comoving
        cum = np.r_[0.5 * Sig[0] * Rc[0] ** 2, 0.5 * Sig[0] * Rc[0] ** 2 + np.cumsum(0.5 * (Sig[1:] * Rc[1:] + Sig[:-1] * Rc[:-1]) * np.diff(Rc))]
        ds = 2 * cum / Rc ** 2 - Sig   # comoving h M_sun / Mpc^2
        _LIN[z] = (Rc, ds * h * (1 + z) ** 2 / 1e12)   # physical M_sun / pc^2
    Rc, ds = _LIN[z]; return np.interp(np.log(R * (1 + z) * h), np.log(Rc), ds)

def stat(R, d, s, p, lo, hi, near=2.5):
    m = (R >= lo) & (R <= hi)
    if not m.any(): m = np.zeros_like(R, bool); m[np.argmin(abs(np.log(R / near)))] = True
    w = 1 / s[m] ** 2; L = math.log10((w * d[m]).sum() / (w * p[m]).sum()); Z = float((w * (d[m] - p[m])).sum() / math.sqrt(w.sum()))
    sL = float(math.sqrt(1 / w.sum()) / ((w * d[m]).sum() / w.sum()) / math.log(10)); Rw = float(math.exp((w * np.log(R[m])).sum() / w.sum()))
    return dict(L=L, Z=Z, sL=sL, n=int(m.sum()), R=Rw, d=float((w * d[m]).sum() / w.sum()), p=float((w * p[m]).sum() / w.sum()), pts=R[m].round(3).tolist())
def band_stats(R, d, s, p):
    o = stat(R, d, s, p, 1.9, 3.3); mid = stat(R, d, s, p, 0.8, 1.6, near=1.2); an = stat(R, d, s, p, 0.5, 1.4, near=0.9)
    sl_d = math.log(o["d"] / mid["d"]) / math.log(o["R"] / mid["R"]); sl_p = math.log(o["p"] / mid["p"]) / math.log(o["R"] / mid["R"])
    return dict(out=o, mid=mid, anchor=an, slope_data=sl_d, slope_pred=sl_p, anchored=o["L"] - an["L"])
def load(name, z):
    a = np.loadtxt(os.path.join(HERE, f"data_{name}.csv"), delimiter=",", ndmin=2)
    if MUT: return a[:, 0], a[:, 1], a[:, 2]
    return a[:, 0] / ((1 + z) * H), a[:, 1] * H * (1 + z) ** 2, a[:, 2] * H * (1 + z) ** 2
# ---------------- samples
D1 = [("D1_z1", 0.324, 2.41e14 / H, 1.3), ("D1_z2", 0.567, 2.39e14 / H, 1.6), ("D1_z3", 0.878, 2.09e14 / H, 1.6)]
PL = [(0.291, 5.87), (0.502, 5.23), (0.089, 2.07), (0.302, 4.92), (0.278, 7.33), (0.270, 5.18), (0.092, 2.24), (0.139, 4.31), (0.184, 3.96),
      (0.327, 5.27), (0.203, 4.60), (0.270, 5.78), (0.332, 4.87), (0.151, 3.43), (0.357, 5.48), (0.134, 5.54), (0.229, 4.10), (0.059, 1.93)]
PL = [(z, m * 1e14 / H) for z, m in PL]; ZEFF2 = 0.24; ONEMB = 0.731
FG = (0.100, 0.120, 0.145); FS = (0.034, 0.0615); GH = np.polynomial.hermite_e.hermegauss(5)
RES = dict(mutate=MUT, sets={})
def grade_set(name, R, d, s, predf, lcdmf):
    r = dict(R=R.tolist(), d=d.tolist(), s=s.tolist(), cells={}, lcdm={})
    for rule in (False, True):
        for fs in FS:
            for fg in FG:
                p = predf(fg, fs, rule, R); r["cells"][f"{'OTA1' if rule else 'ZN4'}|{fs}|{fg}"] = dict(p=p.tolist(), **band_stats(R, d, s, p))
    for lab, (p1, pf) in lcdmf(R).items(): r["lcdm"][lab] = dict(p1h=p1.tolist(), p=pf.tolist(), **band_stats(R, d, s, pf), one_halo=band_stats(R, d, s, p1))
    return r
for name, z, M, B in D1:
    R, d, s = load(name, z)
    def predf(fg, fs, rule, R, z=z, M=M):   # lognormal 0.15 dex scatter bracket reported separately; central = mean mass
        return formb(M, z, fg, fs, rule, R)
    def lcdmf(R, z=z, M=M, B=B):
        return {"a_calibrated": lcdm(B * M, z, R), "b_hydrostatic": lcdm(M, z, R)}
    RES["sets"][name] = grade_set(name, R, d, s, predf, lcdmf); RES["sets"][name]["z"] = z
    # scatter bracket (ZN4, f* 0.034, f_gas 0.120)
    ps = sum(w * formb(M * 10 ** (0.15 * x), z, 0.120, 0.034, False, R) for x, w in zip(*GH)) / GH[1].sum()
    RES["sets"][name]["scatter015"] = band_stats(R, d, s, ps)["out"]
R2, d2, s2 = load("D2", ZEFF2)
def predf2(fg, fs, rule, R, wmode="equal"):
    w = np.array([1.0 if wmode == "equal" else (1 + z) ** -2 for z, _ in PL])
    return sum(wi * formb(M, z, fg, fs, rule, R) for wi, (z, M) in zip(w, PL)) / w.sum()
def lcdmf2(R):
    a = [lcdm(M / ONEMB, z, R) for z, M in PL]; b = [lcdm(M, z, R) for z, M in PL]
    return {"a_calibrated": (np.mean([x[0] for x in a], 0), np.mean([x[1] for x in a], 0)), "b_hydrostatic": (np.mean([x[0] for x in b], 0), np.mean([x[1] for x in b], 0))}
RES["sets"]["D2"] = grade_set("D2", R2, d2, s2, predf2, lcdmf2); RES["sets"]["D2"]["z"] = ZEFF2
RES["sets"]["D2"]["weights_z"] = band_stats(R2, d2, s2, predf2(0.120, 0.034, False, R2, "z"))["out"]
# ---------------- words
def word(cells, var):
    ws = []
    for fs in FS:
        o = cells[f"{var}|{fs}|0.12"]["out"]
        if o["sL"] > 0.12: return "NO VERDICT (no power)"
        ws.append("STILL FAILS" if (o["Z"] > 2 and o["L"] >= 0.12) else "PASSES" if abs(o["Z"]) <= 2 else "FAILS LOW" if o["Z"] < -2 else "NO VERDICT (over 2, excess < 0.12 dex)")
    return ws[0] if ws[0] == ws[1] else "NO VERDICT (f* cells disagree)"
def wordg(cells, var, fg):
    o = [cells[f"{var}|{fs}|{fg}"]["out"] for fs in FS]
    w = ["STILL FAILS" if (x["Z"] > 2 and x["L"] >= 0.12) else "PASSES" if abs(x["Z"]) <= 2 else "FAILS LOW" if x["Z"] < -2 else "NV" for x in o]
    return w[0] if w[0] == w[1] else "NV"
P(f"OCS1 {'MUTATE (x axis read as physical)' if MUT else 'grade'}: form B ZN4 chain / OTA1 rule; kappa = 1/2 and X FITTED; cold dark energy, no particle; not theory closed")
for name, r in RES["sets"].items():
    c = r["cells"]; P(f"\n{name} (z {r['z']}): outer band points R = {c['ZN4|0.034|0.12']['out']['pts']} Mpc")
    for var in ("ZN4", "OTA1"):
        for fs in FS:
            for fg in FG:
                b = c[f"{var}|{fs}|{fg}"]; o = b["out"]
                P(f"  {var:4s} f* {fs:<6} f_gas {fg:.3f}: data {o['d']:6.2f} pred {o['p']:6.2f} M_sun/pc^2 at R {o['R']:.2f}; L_out {o['L']:+.3f} +- {o['sL']:.3f} dex, Z_out {o['Z']:+.2f}; "
                  f"anchored {b['anchored']:+.3f}; slope data {b['slope_data']:+.2f} pred {b['slope_pred']:+.2f}")
        r[f"word_{var}"] = word(c, var); fr = {fg: wordg(c, var, fg) for fg in (0.100, 0.145)}; r[f"fragile_{var}"] = any(v != r[f"word_{var}"] for v in fr.values())
        P(f"  WORD {var}: {r[f'word_{var}']}{' [FRAGILE: ' + str(fr) + ']' if r[f'fragile_{var}'] else ''}")
    for lab, b in r["lcdm"].items():
        o = b["out"]; P(f"  LCDM {lab}: pred {o['p']:6.2f} (1h only {b['one_halo']['out']['p']:6.2f}); L_out {o['L']:+.3f}, Z_out {o['Z']:+.2f}; anchored {b['anchored']:+.3f}; slope pred {b['slope_pred']:+.2f}")
    if "scatter015" in r: P(f"  scatter 0.15 dex (ZN4 f* 0.034 f_gas 0.12): L_out {r['scatter015']['L']:+.3f} Z {r['scatter015']['Z']:+.2f}")
    if "weights_z" in r: P(f"  weights (1+z)^-2 (ZN4 f* 0.034 f_gas 0.12): L_out {r['weights_z']['L']:+.3f} Z {r['weights_z']['Z']:+.2f}")
# D1 combined (inverse variance on L_out per cell)
comb = {}
for k in RES["sets"]["D1_z1"]["cells"]:
    o = [RES["sets"][n]["cells"][k]["out"] for n, *_ in D1]; w = np.array([1 / x["sL"] ** 2 for x in o])
    L = float((w * np.array([x["L"] for x in o])).sum() / w.sum()); sL = float(1 / math.sqrt(w.sum())); comb[k] = dict(L=L, sL=sL, Z=L / sL)
RES["D1_combined"] = comb
P("\nD1 combined (z bins, inverse variance on L_out; Z = L / sigma_L):")
for k, v in comb.items(): P(f"  {k}: L_out {v['L']:+.3f} +- {v['sL']:.3f} (Z {v['Z']:+.2f})")
lc = {lab: dict(L=float(sum(RES['sets'][n]['lcdm'][lab]['out']['L'] / RES['sets'][n]['lcdm'][lab]['out']['sL'] ** 2 for n, *_ in D1) / sum(1 / RES['sets'][n]['lcdm'][lab]['out']['sL'] ** 2 for n, *_ in D1))) for lab in ("a_calibrated", "b_hydrostatic")}
RES["D1_combined_lcdm"] = lc; P("  LCDM: " + "; ".join(f"{k} L_out {v['L']:+.3f}" for k, v in lc.items()))
json.dump(RES, open(os.path.join(HERE, "ocs1_results_MUTATE.json" if MUT else "ocs1_results.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "ocs1_MUTATE.out" if MUT else "ocs1.out"), "w").write("\n".join(LOG) + "\n")
