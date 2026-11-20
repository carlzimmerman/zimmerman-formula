#!/usr/bin/env python3
"""CAG2 diagnostics (AMENDMENTS A3, POST HOC, no word changes).
D1: LoCuSS / CCCP clusters matched to the eRASS1 primary catalogue v3.2: deep pointed gas vs eRASS1 MGAS500 at the same radius, and
    form B's sum-ratio L_S on the same clusters with each gas input.  D2: same-rules trends for LCDM's baryon test (S3 mass, S4 halves).
    python3 -I cag2_d1.py <dir with src_*>     -> cag2_d1.json, cag2_d1.out
kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed."""
import os, re, sys, json, math, importlib.util
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np
from astropy.io import fits
D = sys.argv[1]; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP)
spec = importlib.util.spec_from_file_location("ocs1_formb", os.path.join(UP, "OCS1_independent_outer_cluster_shear", "ocs1_formb.py")); F = importlib.util.module_from_spec(spec); spec.loader.exec_module(F)
NS, NZ, RM, RG, MSUN = F.NS, F.NZ, F.RM, F.RG, F.MSUN
G = 6.674e-11; MPC = 3.0857e22; LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def rho_c(z, Om=0.3, h=0.7):
    H = 100e3 * h / MPC * math.sqrt(Om * (1 + z) ** 3 + 1 - Om); return 3 * H ** 2 / (8 * math.pi * G) * MPC ** 3 / MSUN
def r_delta(M14, z, D_, Om=0.3): return (3 * M14 * 1e14 / (4 * math.pi * D_ * rho_c(z, Om))) ** (1 / 3)
def gas_shape_M(R500):
    r = RG; rc = 0.15 * R500; sh = (1 + (r / rc) ** 2) ** (-1.0); sm = (1 + (R500 / rc) ** 2) ** (-1.0)
    sh = np.where(r > R500, sm * (r / R500) ** -NS["GC2_SLOPE"], sh); dm = 4 * np.pi * r ** 2 * sh
    return np.r_[0, np.cumsum(0.5 * (dm[1:] + dm[:-1]) * np.diff(r))]
def formb_M(Mg500_14, R500, z, r_ap, fs=0.034, h=0.672, lab="B"):
    q = F.qd(z, h); Mg = Mg500_14 * 1e14 * q ** 2.5; NS["FSTAR_INJ"] = fs
    Mb, Mbt = NS["_gc2_ext"](Mg, R500 * q, z, Mg * MSUN * (1 + fs) * 3.0)
    rta = NS["r_ta_com"](Mbt) / (1 + z); pp = dict(Mb=Mb, rta=rta, Mfair=NS["NAT_RRAT"] * Mbt, R500=R500 * q)
    M = Mb + NZ["zn1_fn"]("canonical", "A_c2b_refit", pp, z)(RM) if lab == "B" else Mb
    return float(np.interp(q * r_ap, RG, M)) / MSUN / q / 1e14
S = json.load(open(os.path.join(HERE, "cag2_samples.json")))
# coordinates
co = {}
for ln in open(os.path.join(D, "src_1901.11276", "sr_sample_table.tex")):
    p = [x.strip() for x in ln.replace("\\\\", "").split("&")]
    if len(p) == 7 and re.match(r"^-?\d", p[1]): co[("S1", p[0])] = (float(p[1]), float(p[2]))
def sexa(ra, de):
    h, m, s = [float(x) for x in ra.split(":")]; sg = -1 if de.strip().startswith("-") else 1; d, dm, ds = [abs(float(x)) for x in de.split(":")]
    return 15 * (h + m / 60 + s / 3600), sg * (d + dm / 60 + ds / 3600)
for ln in open(os.path.join(D, "src_1210.3689", "table1.tex")):
    p = [x.strip() for x in ln.replace("\\\\", "").split("&")]
    if len(p) >= 10 and ":" in p[1]: co[("S2", p[0])] = sexa(p[1], p[2])
E = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"))[1].data
era, ede, ez = np.radians(E["RA"]), np.radians(E["DEC"]), E["BEST_Z"]
OUT = dict(D1={}, D2={})
for sname in ("S1", "S2"):
    rows = []
    for c in S[sname]:
        if (sname, c["name"]) not in co: continue
        ra, de = co[(sname, c["name"])]; a, d = math.radians(ra), math.radians(de)
        sep = np.degrees(np.arccos(np.clip(np.sin(d) * np.sin(ede) + np.cos(d) * np.cos(ede) * np.cos(era - a), -1, 1))) * 60
        j = int(np.argmin(sep))
        if sep[j] > 3 or abs(ez[j] - c["z"]) > 0.02 or not (E["MGAS500"][j] > 0): continue
        r5 = c.get("r500") or r_delta(c["M_lens"], c["z"], 500); R5e = E["R500"][j] / 1e3
        Me = gas_shape_M(R5e); mg_e_at_wl = E["MGAS500"][j] * 1e11 * 10 ** 0.005 / 1e14 * float(np.interp(r5, RG, Me) / np.interp(R5e, RG, Me))
        # form B with eRASS1 gas (record's chain input: MGAS500 at its R500) vs deep gas (at r500,WL), both at r500,WL
        pB_e = formb_M(E["MGAS500"][j] * 1e11 * 10 ** 0.005 / 1e14, R5e, c["z"], r5); pB_d = formb_M(c["Mgas"], r5, c["z"], r5)
        rows.append(dict(name=c["name"], erass=str(E["NAME"][j]), sep_arcmin=float(sep[j]), z=c["z"], z_e=float(ez[j]), M_lens=c["M_lens"], Mgas_deep=c["Mgas"],
                         Mgas_erass_at_r500WL=mg_e_at_wl, MGAS500_cat=float(E["MGAS500"][j] * 1e11 / 1e14), R500_cat=R5e, r500WL=r5,
                         M500_cat=float(E["M500"][j] * 1e13 / 1e14), pB_deep=pB_d, pB_erass=pB_e))
    if not rows: P(f"D1 {sname}: no matches"); continue
    g = np.array([r["Mgas_deep"] / r["Mgas_erass_at_r500WL"] for r in rows]); ML = np.array([r["M_lens"] for r in rows])
    pd_, pe = np.array([r["pB_deep"] for r in rows]), np.array([r["pB_erass"] for r in rows]); mc = np.array([r["M500_cat"] for r in rows])
    rng = np.random.default_rng(11); idx = rng.integers(0, len(rows), (2000, len(rows)))
    def bs(a, b): v = np.log10(a[idx].sum(1) / b[idx].sum(1)); return float(np.std(v))
    res = dict(n=len(rows), gas_deep_over_erass_median_dex=float(np.median(np.log10(g))), gas_sum_ratio_dex=float(np.log10(sum(r["Mgas_deep"] for r in rows) / sum(r["Mgas_erass_at_r500WL"] for r in rows))),
               L_formB_deep=float(np.log10(ML.sum() / pd_.sum())), s_deep=bs(ML, pd_), L_formB_erass=float(np.log10(ML.sum() / pe.sum())), s_erass=bs(ML, pe),
               L_lens_over_catM500=float(np.log10(ML.sum() / mc.sum())), rows=rows)
    OUT["D1"][sname] = res
    P(f"D1 {sname}: {len(rows)} clusters matched to eRASS1 (sep <= 3', |dz| < 0.02)")
    P(f"   deep gas / eRASS1 MGAS500 (moved to r500,WL with the record's shape): median {res['gas_deep_over_erass_median_dex']:+.3f} dex, sum ratio {res['gas_sum_ratio_dex']:+.3f} dex")
    P(f"   form B L_S with deep gas {res['L_formB_deep']:+.3f} +- {res['s_deep']:.3f}; with eRASS1 catalogue gas {res['L_formB_erass']:+.3f} +- {res['s_erass']:.3f}")
    P(f"   (lensing M500 / eRASS1 catalogue M500: {res['L_lens_over_catM500']:+.3f} dex, not an aperture-matched number)")
    for r in rows: P(f"     {r['name']:<18s} {r['erass']:<22s} z {r['z']:.3f} deep {r['Mgas_deep']:.3f} eRASS@r500WL {r['Mgas_erass_at_r500WL']:.3f} ({math.log10(r['Mgas_deep']/r['Mgas_erass_at_r500WL']):+.2f} dex)")
# D2: LCDM baryon test trends on the same footing, from the central results file
R = json.load(open(os.path.join(HERE, "cag2_results.json")))
def boot_slope(x, y, nb=2000):
    x, y = np.asarray(x, float), np.asarray(y, float); m = np.isfinite(x) & np.isfinite(y); x, y = x[m], y[m]; b = np.polyfit(x, y, 1)[0]; rng = np.random.default_rng(13); bs_ = []
    for _ in range(nb):
        i = rng.integers(0, len(x), len(x))
        if np.ptp(x[i]) > 0: bs_.append(np.polyfit(x[i], y[i], 1)[0])
    return dict(slope=float(b), s=float(np.std(bs_)), Z=float(b / np.std(bs_)))
for sname, gk in (("S1", "Mgas"), ("S2", "Mgas"), ("S3", "Mgas2500")):
    pc = R["sets"][sname]["per_cluster"]; cls = [c for c in S[sname] if not c.get("dropped")]
    # LCDM baryon prediction is form B's baryon mass / (Yb fb); per cluster it is proportional to the Newton line, so use the ratio of the stored Newton / form B ... recomputed directly here:
    yb = 0.85 if sname == "S3" else 0.90
    Lb, Lc = [], []
    for c, p in zip(cls, pc):
        if sname == "S3": mg, rg, r5, ap = c["Mgas2500"], c["r2500X"], c["r500X"], c["r2500X"]
        else: mg, rg, r5, ap = c["Mgas"], c["r500"] if "r500" in c else r_delta(c["M_lens"], c["z"], 500), None, None
        if sname != "S3": r5 = rg; ap = rg
        if abs(rg - r5) > 1e-6:
            Mg = gas_shape_M(r5); mg = mg * float(np.interp(r5, RG, Mg) / np.interp(rg, RG, Mg))
        pl = formb_M(mg, r5, c["z"], ap, lab="N") / (yb * 0.157); Lc.append(math.log10(p["M_lens"] / pl)); Lb.append(p["L"])
    x = [math.log10(c[gk]) for c in cls]
    OUT["D2"][sname] = dict(formB_mass=boot_slope(x, Lb), lcdm_mass=boot_slope(x, Lc))
    P(f"D2 {sname}: slope of L_i on log M_gas: form B {OUT['D2'][sname]['formB_mass']['slope']:+.3f} (Z {OUT['D2'][sname]['formB_mass']['Z']:+.1f}); LCDM baryon test {OUT['D2'][sname]['lcdm_mass']['slope']:+.3f} (Z {OUT['D2'][sname]['lcdm_mass']['Z']:+.1f})")
# S4 halves, LCDM baryon test
s4 = S["S4"]; mmed = np.median([c["Mgas"] for c in s4])
def s4L(cls, lab, seed):
    ML = []; MP = []
    for c in cls:
        M500MT = 500 * rho_c(c["z"], 0.28) * 4 / 3 * math.pi * c["r500MT"] ** 3 / 1e14
        mL = c["M200c"] and None
        r200 = r_delta(c["M200c"], c["z"], 200, 0.28); rs = r200 / c["c200c"]; mf = lambda x: math.log(1 + x) - x / (1 + x)
        ML.append(c["M200c"] * mf(c["r500MT"] / rs) / mf(c["c200c"]))
        p = formb_M(c["Mgas"], c["r500MT"], c["z"], c["r500MT"], lab=lab); MP.append(p if lab == "B" else p / (0.90 * 0.157))
    ML, MP = np.array(ML), np.array(MP); rng = np.random.default_rng(seed); idx = rng.integers(0, len(ML), (2000, len(ML)))
    return math.log10(ML.sum() / MP.sum()), np.log10(ML[idx].sum(1) / MP[idx].sum(1))
for lab, nm in (("B", "formB"), ("N", "lcdm")):
    hi = [c for c in s4 if c["Mgas"] >= mmed]; lo = [c for c in s4 if c["Mgas"] < mmed]
    a, ba = s4L(hi, lab, 11); b, bb = s4L(lo, lab, 12); d = a - b; sd = float(np.std(ba - bb))
    OUT["D2"]["S4_" + nm] = dict(L_high=a, L_low=b, d=d, s=sd, Z=d / sd)
    P(f"D2 S4 {nm}: high-gas half {a:+.3f}, low-gas half {b:+.3f}, difference {d:+.3f} +- {sd:.3f} (Z {d/sd:+.1f})")
json.dump(OUT, open(os.path.join(HERE, "cag2_d1.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "cag2_d1.out"), "w").write("\n".join(LOG) + "\n")
