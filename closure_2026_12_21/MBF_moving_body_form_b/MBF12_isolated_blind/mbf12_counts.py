#!/usr/bin/env python3
"""MBF12 (part B, blind): B-2 bound with record numbers only (no download).

SPARC galaxies and Milky Way tracer sets exposed to the push g_X on the galaxy's charge, per footing and per reading of
the external field.  Exposure: g_bar(r) < g_X (the r_t edge) and, as information, g_bar(r) < 4 g_X (r_t / 2).  Time:
t_f(r) = 2.3 sqrt(2 r / g_X) (B2), exposed in time when t_f <= 10 Gyr; 3 Gyr as information.

Run:  python3 mbf12_counts.py                 -> mbf12_counts.out / .json / _per_galaxy.tsv
      MBF12_MUTATE=1 python3 mbf12_counts.py  -> *_MUTATE.*  (grad Xi_ext dropped from the charge's force law:
                                                  the push on the charge is zero, so nothing may be exposed)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import csv
import glob
import json
import os
import re

import numpy as np

MUT = os.environ.get("MBF12_MUTATE", "0") == "1"
TAG = "_MUTATE" if MUT else ""
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
OUT = os.path.join(HERE, f"mbf12_counts{TAG}.out")
JS = os.path.join(HERE, f"mbf12_counts{TAG}.json")
TSV = os.path.join(HERE, f"mbf12_counts_per_galaxy{TAG}.tsv")

# ---- constants (SI) ------------------------------------------------------------------------------------------
G = 6.674e-11
MSUN = 1.98892e30
KPC = 3.0857e19
GYR = 3.15576e16
KMS = 1.0e3
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
A0_CHAE = 1.2e-10                    # Chae et al. 2021's own a0 (EFT1 INVENTORY: e_N = g_N,ext / a0 with 1.2e-10)
UPS_D, UPS_B = 0.5, 0.7              # stated Upsilon (3.6 micron), gas as given
T_CUTS = (10.0, 3.0)                 # Gyr; 10 counted, 3 information
G_MW_ACTUAL = 1.191e-12              # Carl's adopted actual-field reading (graded)
EN_MW_BARYONS = 0.0027               # baryons-only source e_N (decision file), read on the canonical footing
MSTAR_MCM = 5.43e10                  # record census control C0 (McMillan stars)
MSTAR_L1 = 26403345381.90813         # record census control C2 (L1), low end of the bracket

lines = []


def say(*a):
    s = " ".join(str(x) for x in a)
    lines.append(s)
    print(s)


def nu(yv):
    yv = np.asarray(yv, dtype=float)
    return 1.0 / (1.0 - np.exp(-np.sqrt(yv)))


def push_factor():
    """Size of the push on the charge per unit external khronon field, from the charge's force law.
    Main: P = grad Xi_ext (factor 1).  Mutation: grad Xi_ext dropped from the force law, P = 0."""
    return 0.0 if MUT else 1.0


PF = push_factor()


def t_f(r_m, gX):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(gX > 0, 2.3 * np.sqrt(2.0 * r_m / np.where(gX > 0, gX, 1.0)) / GYR, np.inf)


def gX_reading(reading, gN_si, a0f):
    """push size for one reading. gN_si: the record's number as an SI acceleration."""
    if reading in ("i", "iii", "iii_noclu", "i_lo", "i_hi", "i_ups_lo", "i_ups_hi", "i_fu"):
        eN = gN_si / a0f
        return PF * nu(eN) * eN * a0f
    if reading in ("ii", "ii_lo", "ii_hi", "ii_ups_lo", "ii_ups_hi", "ii_fu"):
        return PF * gN_si
    raise ValueError(reading)


def outer_crossing(r, g, c):
    """outermost radius where g crosses c from >= c to < c (log-log interpolation); None if g < c at every point;
    inf if g >= c at the last point."""
    ok = g >= c
    if ok[-1]:
        return np.inf
    idx = np.where(ok)[0]
    if len(idx) == 0:
        return None
    i = idx[-1]
    r1, r2, g1, g2 = r[i], r[i + 1], g[i], g[i + 1]
    if g2 <= 0:
        return r1
    lr = np.log(r1) + (np.log(r2) - np.log(r1)) * (np.log(g1) - np.log(c)) / (np.log(g1) - np.log(g2))
    return float(np.exp(lr))


say("MBF12 B-2 counts" + ("  [MUTATE: grad Xi_ext dropped from the charge's force law; push factor 0]" if MUT else ""))
say("=" * 110)

# ================================================================================================================
# SPARC
# ================================================================================================================
mrt = os.path.join(ROOT, "real_research/data/SPARC_Lelli2016c.mrt")
T1 = {}
with open(mrt) as fh:
    txt = fh.read().splitlines()
dash = [i for i, l in enumerate(txt) if l.startswith("-----")]
for l in txt[dash[-1] + 1:]:
    if not l.strip():
        continue
    tok = l.split()
    T1[tok[0]] = {"T": int(tok[1]), "D": float(tok[2]), "Inc": float(tok[5]), "Q": int(tok[17])}

rot = {}
for f in sorted(glob.glob(os.path.join(ROOT, "real_research/data/sparc_data/*_rotmod.dat"))):
    name = os.path.basename(f).replace("_rotmod.dat", "")
    arr = np.loadtxt(f, comments="#")
    arr = np.atleast_2d(arr)
    rot[name] = arr

chae = {}
with open(os.path.join(ROOT, "real_research/reviews/directional_efe_2026/laneB_data/chae21_env.csv")) as fh:
    for row in csv.DictReader(fh):
        chae[row["galaxy"]] = {"max": float(row["log_eN_maxclu"]), "e_max": float(row["e_log_eN_maxclu"]),
                               "no": float(row["log_eN_noclu"]), "e_no": float(row["e_log_eN_noclu"])}
eft = json.load(open(os.path.join(ROOT, "closure_2026_12_05/EFT1_external_field_versus_tides_on_sparc/eft1_data.json")))
eftU = {d["name"]: d["U"] for d in eft["per_galaxy"]["canonical"]}
eftU_alt = {d["name"]: d["U"] for d in eft["per_galaxy"]["alt"]}

# C4: EFT1's U equals Chae's maxclu
mism = [n for n in eftU if n not in chae or abs(eftU[n] - chae[n]["max"]) > 1e-9 or abs(eftU_alt[n] - eftU[n]) > 1e-12]
say(f"SPARC: {len(rot)} rotmod files, {len(T1)} Table-1 rows, {len(chae)} galaxies with e_N on disk (Chae 2021 Table 3),"
    f" {len(eftU)} in EFT1's per-galaxy set")
say(f"  C4 EFT1 U == Chae maxclu for all {len(eftU)} shared galaxies: {'PASS' if not mism else 'FAIL ' + str(mism)}")
missing_rot = [n for n in chae if n not in rot]
say(f"  Chae names without a rotmod file: {missing_rot}")
n_missing = len([n for n in rot if n not in chae])
say(f"  SPARC galaxies with no e_N on disk (counted as missing): {n_missing}")


def gbar_profile(arr, ups_scale=1.0):
    R = arr[:, 0]
    vg, vd, vb = arr[:, 3], arr[:, 4], arr[:, 5]
    v2 = vg * np.abs(vg) + ups_scale * UPS_D * vd * np.abs(vd) + ups_scale * UPS_B * vb * np.abs(vb)
    g = v2 * KMS ** 2 / (R * KPC)
    return R, g


READINGS = {
    # name: (variant of e_N, offset dex, Upsilon scale, description)
    "i": ("max", 0.0, 1.0, "Newtonian-source, maxclu"),
    "ii": ("max", 0.0, 1.0, "actual-field, maxclu (SI number taken as the actual field)"),
    "iii": ("max", 0.0, 1.0, "baryons-only source = Newtonian-source on Chae's baryon field (identical to i)"),
    "iii_noclu": ("no", 0.0, 1.0, "INFO baryons-only, noclu (observed baryons only), Newtonian-source"),
    "i_lo": ("max", -0.288, 1.0, "INFO (i) with e_N - 0.288 dex"),
    "i_hi": ("max", +0.288, 1.0, "INFO (i) with e_N + 0.288 dex"),
    "ii_lo": ("max", -0.288, 1.0, "INFO (ii) with e_N - 0.288 dex"),
    "ii_hi": ("max", +0.288, 1.0, "INFO (ii) with e_N + 0.288 dex"),
    "i_ups_lo": ("max", 0.0, 10 ** -0.1, "INFO (i) with stellar Upsilon - 0.1 dex"),
    "i_ups_hi": ("max", 0.0, 10 ** 0.1, "INFO (i) with stellar Upsilon + 0.1 dex"),
    "ii_ups_lo": ("max", 0.0, 10 ** -0.1, "INFO (ii) with stellar Upsilon - 0.1 dex"),
    "ii_ups_hi": ("max", 0.0, 10 ** 0.1, "INFO (ii) with stellar Upsilon + 0.1 dex"),
    "i_fu": ("max", 0.0, 1.0, "INFO (i) with e_N read in footing units (g_N = 10^U a0_f, no 1.2e-10 conversion)"),
    "ii_fu": ("max", 0.0, 1.0, "INFO (ii) with e_N read in footing units (g_X = 10^U a0_f)"),
}
MAIN_READINGS = ("i", "ii", "iii")

per_gal_rows = []
counts = {}
names_strict = {}
gal_list = sorted(n for n in chae if n in rot)
for foot, a0f in A0.items():
    for rd, (var, off, ups, desc) in READINGS.items():
        key = f"{foot}|{rd}"
        C = {}
        for cut_name, cut_fac in (("gX", 1.0), ("4gX", 4.0)):
            for T in T_CUTS:
                C[f"{cut_name}|{T:g}Gyr"] = {"n_gal": 0, "n_pts_beyond": 0, "n_pts_beyond_in_time": 0, "names": []}
        C["n_with_eN"] = len(gal_list)
        C["n_missing"] = n_missing
        sub_info = {"EFT1_82": 0, "Q<=2_Inc>=30": 0}
        for n in gal_list:
            R, g = gbar_profile(rot[n], ups)
            U = chae[n][var] + off
            gN_si = 10 ** U * (a0f if rd.endswith("_fu") else A0_CHAE)
            gX = float(gX_reading(rd, gN_si, a0f))
            Rl = R[-1] * KPC
            tfl = float(t_f(Rl, gX))
            row = {"footing": foot, "reading": rd, "galaxy": n, "Q": T1[n]["Q"], "Inc": T1[n]["Inc"],
                   "R_last_kpc": float(R[-1]), "gbar_last": float(g[-1]), "log_eN": U, "g_X": gX,
                   "t_f_Rlast_Gyr": tfl, "n_points": int(len(R))}
            for cut_name, cut_fac in (("gX", 1.0), ("4gX", 4.0)):
                c = cut_fac * gX
                rt = outer_crossing(R, g, c) if c > 0 else np.inf
                exposed_last = bool(g[-1] < c)
                if rt is None:
                    beyond = np.ones_like(R, dtype=bool)
                    rt_rep = "inside_first_point"
                elif np.isinf(rt):
                    beyond = np.zeros_like(R, dtype=bool)
                    rt_rep = "beyond_last_point"
                else:
                    beyond = R > rt
                    rt_rep = round(rt, 3)
                row[f"r_t_{cut_name}_kpc"] = rt_rep
                row[f"exposed_last_{cut_name}"] = exposed_last
                row[f"n_beyond_{cut_name}"] = int(beyond.sum())
                tf_pts = t_f(R * KPC, gX)
                for T in T_CUTS:
                    cc = C[f"{cut_name}|{T:g}Gyr"]
                    if exposed_last and tfl <= T:
                        cc["n_gal"] += 1
                        cc["names"].append(n)
                        cc["n_pts_beyond"] += int(beyond.sum())
                        cc["n_pts_beyond_in_time"] += int((beyond & (tf_pts <= T)).sum())
            if row["exposed_last_gX"] and tfl <= 10.0:
                if n in eftU:
                    sub_info["EFT1_82"] += 1
                if T1[n]["Q"] <= 2 and T1[n]["Inc"] >= 30:
                    sub_info["Q<=2_Inc>=30"] += 1
            if rd in MAIN_READINGS:
                per_gal_rows.append(row)
        C["info_subsets_gX_10Gyr"] = sub_info
        C["n_EFT1_subset"] = len([n for n in gal_list if n in eftU])
        C["n_Q2_Inc30_subset"] = len([n for n in gal_list if T1[n]["Q"] <= 2 and T1[n]["Inc"] >= 30])
        C["desc"] = desc
        counts[key] = C

say("-" * 110)
say("SPARC counts: galaxies whose R_last is exposed in time (out of those with e_N), points beyond the exposed radius")
say(f"{'footing':9s} {'reading':10s} | {'gX,10Gyr':>16s} | {'gX,3Gyr':>16s} | {'4gX,10Gyr':>16s} | {'4gX,3Gyr':>16s} |"
    f" subsets(gX,10): EFT1 / Q<=2,i>=30")
for foot in A0:
    for rd in READINGS:
        C = counts[f"{foot}|{rd}"]
        cells = []
        for k in ("gX|10Gyr", "gX|3Gyr", "4gX|10Gyr", "4gX|3Gyr"):
            cells.append(f"{C[k]['n_gal']:3d}/{C['n_with_eN']} ({C[k]['n_pts_beyond']:4d}p)")
        si = C["info_subsets_gX_10Gyr"]
        say(f"{foot:9s} {rd:10s} | " + " | ".join(f"{c:>16s}" for c in cells) +
            f" | {si['EFT1_82']}/{C['n_EFT1_subset']} , {si['Q<=2_Inc>=30']}/{C['n_Q2_Inc30_subset']}")
say("  (p = rotation-curve points beyond the exposed radius r_t, summed over the exposed galaxies; missing e_N: "
    f"{n_missing} of {len(rot)})")
for foot in A0:
    for rd in MAIN_READINGS:
        C = counts[f"{foot}|{rd}"]
        say(f"  strictest cut (g_X, 3 Gyr), {foot}, reading {rd}: {C['gX|3Gyr']['n_gal']} galaxies: "
            f"{', '.join(C['gX|3Gyr']['names'])}")
        say(f"    points beyond r_t within 3 Gyr: {C['gX|3Gyr']['n_pts_beyond_in_time']}; "
            f"at (g_X, 10 Gyr): {C['gX|10Gyr']['n_gal']} galaxies, {C['gX|10Gyr']['n_pts_beyond']} points beyond")

# push-size summary
for foot, a0f in A0.items():
    for rd in MAIN_READINGS:
        gx = np.array([r["g_X"] for r in per_gal_rows if r["footing"] == foot and r["reading"] == rd])
        if len(gx):
            say(f"  g_X ({foot}, {rd}): median {np.median(gx):.3e}, range {gx.min():.3e} .. {gx.max():.3e} m/s^2")

# C2 control: NGC2841 must be unexposed at all main readings
c2 = all(not r["exposed_last_gX"] for r in per_gal_rows if r["galaxy"] == "NGC2841")
c2_present = any(r["galaxy"] == "NGC2841" for r in per_gal_rows)
say(f"  C2 NGC2841 unexposed at every main reading: {'PASS' if (c2 and c2_present) else ('NOT IN SET' if not c2_present else 'FAIL')}")

# ================================================================================================================
# Milky Way: McMillan 2017 baryons (record census control C0) and the low census end (L1)
# ================================================================================================================
say("=" * 110)
PC2 = 1e6  # Msun/pc^2 -> Msun/kpc^2


def sig_exp(R, S0, Rd):
    return S0 * PC2 * np.exp(-R / Rd)


def sig_hole(R, S0, Rd, Rm):
    with np.errstate(divide="ignore", over="ignore"):
        return S0 * PC2 * np.exp(-Rm / np.maximum(R, 1e-6) - R / Rd)


DISCS = {
    "thin": dict(f=lambda R: sig_exp(R, 896.0, 2.50), h=0.3, stellar=True),
    "thick": dict(f=lambda R: sig_exp(R, 183.0, 3.02), h=0.9, stellar=True),
    "HI": dict(f=lambda R: sig_hole(R, 53.1, 7.0, 4.0), h=0.085, stellar=False),
    "H2": dict(f=lambda R: sig_hole(R, 2180.0, 1.5, 12.0), h=0.045, stellar=False),
}
Gk = 4.30091e-6  # kpc (km/s)^2 / Msun

Rp = np.concatenate([np.arange(0.005, 40.0, 0.01), np.arange(40.0, 200.0, 0.05)])
dRp = np.gradient(Rp)
from scipy.special import ellipk, i0, i1, k0, k1


def disc_mass(f):
    return float(np.sum(f(Rp) * 2 * np.pi * Rp * dRp))


def disc_phi(R, f, h):
    """potential of the disc as a sum of rings, evaluated at height h (softening by the scale height); (km/s)^2"""
    m = f(Rp) * 2 * np.pi * Rp * dRp
    R = np.atleast_1d(R)
    den = (R[:, None] + Rp[None, :]) ** 2 + h ** 2
    kk = 4 * Rp[None, :] * R[:, None] / den
    return -(2 * Gk / np.pi) * np.sum(m[None, :] * ellipk(kk) / np.sqrt(den), axis=1)


def disc_gR(R, f, h):
    """midplane inward radial pull, (km/s)^2/kpc: dPhi/dR by central difference"""
    dR = 1e-3 * R
    return (disc_phi(R + dR, f, h) - disc_phi(R - dR, f, h)) / (2 * dR)


# bulge (McMillan 2017): rho = rho0/(1+m/r0)^alpha exp(-(m/rcut)^2), q = 0.5; monopole
rho0b, r0b, rcb, alb, qb = 98.4e9, 0.075, 2.1, 1.8, 0.5
mgrid = np.linspace(1e-5, 20.0, 200001)
dm = mgrid[1] - mgrid[0]
rhob = rho0b / (1 + mgrid / r0b) ** alb * np.exp(-(mgrid / rcb) ** 2)
Mb_cum = np.cumsum(4 * np.pi * qb * rhob * mgrid ** 2) * dm
Mb_tot = float(Mb_cum[-1])


def bulge_gR(R):
    return Gk * np.interp(R, mgrid, Mb_cum, right=Mb_tot) / R ** 2


masses = {k: disc_mass(v["f"]) for k, v in DISCS.items()}
masses["bulge"] = Mb_tot
mstar_model = masses["bulge"] + masses["thin"] + masses["thick"]
mgas = masses["HI"] + masses["H2"]
say("Milky Way baryon model (McMillan 2017 parameters; record census C0 'mcm' stars 5.43e10; gas McMillan HI + H2):")
say("  masses (Msun): " + ", ".join(f"{k} {v:.3e}" for k, v in masses.items()) +
    f"; stars {mstar_model:.3e}, gas {mgas:.3e}, total {mstar_model + mgas:.3e}")
c3 = abs(mstar_model / MSTAR_MCM - 1) < 0.03
say(f"  C3 stellar mass within 3 per cent of 5.43e10: {'PASS' if c3 else 'FAIL'} ({mstar_model / MSTAR_MCM:.4f})")

# C3b: thin-disc pull against Freeman's razor-thin exponential disc (h -> 0.001 kpc)
yv = np.array([10.0, 20.0, 30.0]) / (2 * 2.50)
v2F = 4 * np.pi * Gk * 896.0 * PC2 * 2.50 * yv ** 2 * (i0(yv) * k0(yv) - i1(yv) * k1(yv))
gF = v2F / np.array([10.0, 20.0, 30.0])
gS = disc_gR(np.array([10.0, 20.0, 30.0]), DISCS["thin"]["f"], 0.001)
c3b = bool(np.all(np.abs(gS / gF - 1) < 0.01))
say(f"  C3b thin disc vs Freeman at 10/20/30 kpc: ratio {np.round(gS / gF, 4).tolist()}: {'PASS' if c3b else 'FAIL'}")

Rg = np.unique(np.concatenate([np.linspace(1, 40, 79), np.geomspace(40, 2000, 140)]))
gR_comp = {k: disc_gR(Rg, v["f"], v["h"]) for k, v in DISCS.items()}
gR_comp["bulge"] = bulge_gR(Rg)
to_si = KMS ** 2 / KPC


def mw_gbar(stellar_scale):
    tot = np.zeros_like(Rg)
    for k, v in gR_comp.items():
        s = stellar_scale if (k == "bulge" or DISCS.get(k, {}).get("stellar", False)) else 1.0
        tot += s * v
    return tot * to_si


MODELS = {"C0_McMillan": 1.0, "L1_low_census": MSTAR_L1 / mstar_model}
gb_mw = {m: mw_gbar(s) for m, s in MODELS.items()}
vb_R0 = np.sqrt(np.interp(8.178, Rg, gb_mw["C0_McMillan"] / to_si) * 8.178)
say(f"  baryonic circular speed at R0 = 8.178 kpc (C0): {vb_R0:.1f} km/s; L1 stellar scale "
    f"{MODELS['L1_low_census']:.4f}")
mono = Gk * (mstar_model + mgas) / Rg ** 2 * to_si
for Rc in (20, 30, 50, 100, 200):
    say(f"  g_bar({Rc} kpc): C0 {np.interp(Rc, Rg, gb_mw['C0_McMillan']):.3e}, L1 {np.interp(Rc, Rg, gb_mw['L1_low_census']):.3e},"
        f" monopole of the C0 total {np.interp(Rc, Rg, mono):.3e} m/s^2")


def mw_gX():
    out = {}
    for foot, a0f in A0.items():
        eN = G_MW_ACTUAL / a0f
        eNb = EN_MW_BARYONS * A0["canonical"] / a0f
        out[foot] = {
            "ii_actual_GRADED": PF * G_MW_ACTUAL,
            "i_newtonian_source": PF * float(nu(eN) * eN * a0f),
            "iii_baryons_only": PF * float(nu(eNb) * eNb * a0f),
            "iii_baryons_only_eN0.0027_both": PF * float(nu(EN_MW_BARYONS) * EN_MW_BARYONS * a0f),
        }
    return out


GX_MW = mw_gX()

# tracer sets
def read_numeric_table(path, ncol_min=2):
    rows = []
    for l in open(path):
        if l.startswith("#") or not l.strip():
            continue
        tok = l.split()
        try:
            rows.append([float(t) for t in tok[:ncol_min]])
        except ValueError:
            continue
    return np.array(rows)


ou = read_numeric_table(os.path.join(ROOT, "real_research/data/mw_rc_ou2024_table1.tsv"))
ei = read_numeric_table(os.path.join(ROOT, "real_research/data/mw_rc_eilers2019_table1.tsv"))
bird = {}
for l in open(os.path.join(ROOT, "real_research/data/mw_halo_bird2022_jeans.txt")):
    m = re.match(r"^(\w+)\s+([-+0-9.eE]+)", l)
    if m:
        bird[m.group(1)] = float(m.group(2))
gcs = []
with open(os.path.join(ROOT, "real_research/data/globular_clusters/baumgardt_gc_parameters.tsv")) as fh:
    for l in fh:
        if l.startswith("#") or l.startswith("ClusterName"):
            continue
        tok = l.rstrip("\n").split("\t")
        try:
            rgc = float(tok[4].split("+-")[0])
        except (ValueError, IndexError):
            continue
        gcs.append((tok[0].strip(), rgc))
sats = []
with open(os.path.join(ROOT, "real_research/data/dsph/lvd_dwarf_mw.csv")) as fh:
    for row in csv.DictReader(fh):
        if row["distance_gc"]:
            sats.append((row["name"], float(row["distance_gc"]), row["confirmed_galaxy"] == "1"))

TRACERS = {
    "DR4_curve_region_R<=30": [("Ou2024", float(x)) for x in ou[:, 0]] + [("Eilers2019", float(x)) for x in ei[:, 0]]
    + [("region_edge_30kpc", 30.0)],
    "DR4_curve_measured_on_disk": [("Ou2024", float(x)) for x in ou[:, 0]] + [("Eilers2019", float(x)) for x in ei[:, 0]],
    "DR4_curve_region_R<=35_INFO": [("region_edge_35kpc", 35.0)],
    "outer_halo_Bird2022": [("K_giants_last_bin_median", bird["JEANS_KG_r_kpc"]),
                            ("BHB_last_bin_median", bird["JEANS_BHB_r_kpc"])],
    "outer_halo_globulars": [(n, r) for n, r in gcs if r >= 30.0],
    "satellites_confirmed": [(n, r) for n, r, c in sats if c],
    "satellites_all_LVD": [(n, r) for n, r, c in sats],
}
say(f"  tracers on disk: Ou2024 {len(ou)} radii ({ou[:,0].min():.2f}-{ou[:,0].max():.2f} kpc), Eilers2019 {len(ei)} "
    f"({ei[:,0].min():.2f}-{ei[:,0].max():.2f}), Bird2022 KG {bird['JEANS_KG_r_kpc']}, BHB {bird['JEANS_BHB_r_kpc']}, "
    f"globulars {len(gcs)} (R_GC >= 30: {len(TRACERS['outer_halo_globulars'])}), LVD satellites {len(sats)} "
    f"(confirmed galaxies {len(TRACERS['satellites_confirmed'])})")

mw_res = {}
for model in MODELS:
    gb = gb_mw[model]
    for foot in A0:
        for rd, gX in GX_MW[foot].items():
            key = f"{model}|{foot}|{rd}"
            rt = outer_crossing(Rg, gb, gX) if gX > 0 else np.inf
            rt2 = outer_crossing(Rg, gb, 4 * gX) if gX > 0 else np.inf
            rt_v = None if rt is None else float(rt)
            rt2_v = None if rt2 is None else float(rt2)
            r10 = (10 * GYR / 2.3) ** 2 * gX / 2 / KPC if gX > 0 else 0.0     # t_f = 10 Gyr radius
            r3 = (3 * GYR / 2.3) ** 2 * gX / 2 / KPC if gX > 0 else 0.0
            sets = {}
            for sname, trs in TRACERS.items():
                exp10, exp3, exp10_half = [], [], []
                for tn, tr in trs:
                    gbt = float(np.interp(tr, Rg, gb))
                    tft = float(t_f(tr * KPC, gX)) if gX > 0 else np.inf
                    if gX > 0 and gbt < gX and tft <= 10:
                        exp10.append((tn, tr, round(tft, 2)))
                    if gX > 0 and gbt < gX and tft <= 3:
                        exp3.append((tn, tr, round(tft, 2)))
                    if gX > 0 and gbt < 4 * gX and tft <= 10:
                        exp10_half.append((tn, tr, round(tft, 2)))
                sets[sname] = {"n_tracers": len(trs), "exposed_10Gyr": exp10, "exposed_3Gyr": exp3,
                               "exposed_10Gyr_4gX": exp10_half, "max_r": max(t[1] for t in trs)}
            mw_res[key] = {"g_X": gX, "r_t_kpc": rt_v if rt_v is None or np.isfinite(rt_v) else "beyond_grid",
                           "r_t_half_kpc": rt2_v if rt2_v is None or np.isfinite(rt2_v) else "beyond_grid",
                           "t_f_at_r_t_Gyr": float(t_f(rt_v * KPC, gX)) if (rt_v and np.isfinite(rt_v) and gX > 0) else None,
                           "r_tf10_kpc": r10, "r_tf3_kpc": r3, "sets": sets}

say("-" * 110)
say("Milky Way: exposed radius r_t (g_bar = g_X), r_t/2 edge (4 g_X), t_f(r_t), and the radius where t_f = 10 / 3 Gyr")
for key, v in mw_res.items():
    rt = v["r_t_kpc"]
    rts = f"{rt:.1f}" if isinstance(rt, float) else str(rt)
    rt2 = v["r_t_half_kpc"]
    rt2s = f"{rt2:.1f}" if isinstance(rt2, float) else str(rt2)
    tfs = f"{v['t_f_at_r_t_Gyr']:.2f}" if v["t_f_at_r_t_Gyr"] else "-"
    say(f"  {key:62s} g_X {v['g_X']:.3e}  r_t {rts:>7s} kpc  r_t/2-edge {rt2s:>7s}  t_f(r_t) {tfs:>6s} Gyr  "
        f"t_f=10 at {v['r_tf10_kpc']:.0f}, =3 at {v['r_tf3_kpc']:.0f} kpc")
    for sname, s in v["sets"].items():
        if s["exposed_10Gyr"] or s["exposed_10Gyr_4gX"]:
            ex = ", ".join(f"{a} {b:.1f}kpc t_f {c}" for a, b, c in s["exposed_10Gyr"][:12])
            more = "" if len(s["exposed_10Gyr"]) <= 12 else f" (+{len(s['exposed_10Gyr']) - 12} more)"
            say(f"      {sname:30s} exposed(10 Gyr) {len(s['exposed_10Gyr'])}/{s['n_tracers']}, (3 Gyr) "
                f"{len(s['exposed_3Gyr'])}, (4g_X,10 Gyr) {len(s['exposed_10Gyr_4gX'])}: {ex}{more}")
say(f"  R_3 = 99.5 kpc stated beside (addendum B2).")

# ================================================================================================================
# Illustration: a 4e8 Msun dwarf
# ================================================================================================================
say("=" * 110)
MD = 4e8
GM_d = G * MD * MSUN
rh = 1.0
a_pl = rh / 1.3048  # Plummer scale for half-mass radius 1 kpc
rr = np.geomspace(0.01, 300, 20000)
g_point = GM_d / (rr * KPC) ** 2
g_plum = GM_d * (rr * KPC) / ((rr * KPC) ** 2 + (a_pl * KPC) ** 2) ** 1.5
dwarf = {}
say("Illustration: a 4e8 Msun dwarf (point mass; Plummer with half-mass radius 1 kpc)")
for foot in A0:
    for rd, gX in GX_MW[foot].items():
        if gX <= 0:
            dwarf[f"{foot}|{rd}"] = {"g_X": 0.0, "r_t_point_kpc": None}
            say(f"  {foot:9s} {rd:32s} g_X 0: no push, nothing exposed")
            continue
        rtp = np.sqrt(GM_d / gX) / KPC
        rtpl = outer_crossing(rr, g_plum, gX)
        rtpl2 = outer_crossing(rr, g_plum, 4 * gX)
        dwarf[f"{foot}|{rd}"] = {"g_X": gX, "r_t_point_kpc": rtp, "r_t_half_point_kpc": rtp / 2,
                                 "t_f_r_t_Gyr": float(t_f(rtp * KPC, gX)), "t_f_r_t_half_Gyr": float(t_f(rtp / 2 * KPC, gX)),
                                 "r_t_plummer_kpc": rtpl, "r_t_half_plummer_kpc": rtpl2}
        fm = lambda v: "whole body (pull below the cut everywhere)" if v is None else f"{v:.2f}"
        say(f"  {foot:9s} {rd:32s} g_X {gX:.3e}: r_t {rtp:.2f} kpc (Plummer {fm(rtpl)}), t_f(r_t) "
            f"{float(t_f(rtp * KPC, gX)):.2f} Gyr; r_t/2 {rtp / 2:.2f} kpc (Plummer {fm(rtpl2)}), t_f {float(t_f(rtp / 2 * KPC, gX)):.2f} Gyr")
say("  INFO: the same dwarf as a Milky Way satellite, g_X = the Milky Way's pull on the law (nu of the C0 census"
    " baryons, no external field)")
for foot, a0f in A0.items():
    for D in (50.0, 100.0, 250.0):
        gN = float(np.interp(D, Rg, gb_mw["C0_McMillan"]))
        gX = PF * float(nu(gN / a0f) * gN)
        if gX <= 0:
            say(f"  {foot:9s} D {D:5.0f} kpc: g_X 0, nothing exposed")
            continue
        rtp = np.sqrt(GM_d / gX) / KPC
        dwarf[f"{foot}|satellite_D{D:g}"] = {"g_X": gX, "r_t_point_kpc": rtp, "t_f_r_t_Gyr": float(t_f(rtp * KPC, gX))}
        say(f"  {foot:9s} D {D:5.0f} kpc: g_X {gX:.3e}, r_t {rtp:.2f} kpc, t_f(r_t) {float(t_f(rtp * KPC, gX)):.2f} Gyr")

# ================================================================================================================
# C1: kinematics behind t_f (constant acceleration covers r in sqrt(2 r / g))
# ================================================================================================================
gtest, rtest = 1.191e-12, 50 * KPC
dt = 1e13
xx, vv, tt = 0.0, 0.0, 0.0
while xx < rtest:
    vv += gtest * dt
    xx += vv * dt
    tt += dt
c1 = abs(tt / np.sqrt(2 * rtest / gtest) - 1) < 1e-3
say("=" * 110)
say(f"C1 constant-acceleration time to cover 50 kpc at 1.191e-12: integrated {tt / GYR:.4f} Gyr vs sqrt(2r/g) "
    f"{np.sqrt(2 * rtest / gtest) / GYR:.4f} Gyr: {'PASS' if c1 else 'FAIL'}")

# ================================================================================================================
# Words per footing and reading
# ================================================================================================================
analytic = json.load(open(os.path.join(HERE, f"mbf12_analytic{TAG}.json")))
aword = analytic["analytic_word"]
say("=" * 110)
say(f"Analytic word (from mbf12_analytic{TAG}.json): {aword}")
MW_MAP = {"i": "i_newtonian_source", "ii": "ii_actual_GRADED", "iii": "iii_baryons_only"}
words = {}
for foot in A0:
    for rd in MAIN_READINGS:
        C = counts[f"{foot}|{rd}"]
        n = C["gX|10Gyr"]["n_gal"]
        mw_sets = {}
        for model in MODELS:
            v = mw_res[f"{model}|{foot}|{MW_MAP[rd]}"]
            mw_sets[model] = [s for s, d in v["sets"].items() if d["exposed_10Gyr"] and not s.endswith("_INFO")]
        any_mw = bool(mw_sets["C0_McMillan"])
        if aword == "PUSH-EQUALS-EFE" and (n > 0 or any_mw):
            w = f"ISOLATED-EXPOSED ({n})"
        elif aword == "PUSH-EQUALS-EFE" or PF == 0:
            w = "ISOLATED-SAFE"
        else:
            w = "ISOLATED-SAFE" if (n == 0 and not any_mw) else f"(analytic {aword}) exposed {n}"
        words[f"{foot}|{rd}"] = {"word": w, "n": n, "n_with_eN": C["n_with_eN"], "n_3Gyr": C["gX|3Gyr"]["n_gal"],
                                 "n_4gX_10Gyr": C["4gX|10Gyr"]["n_gal"], "n_4gX_3Gyr": C["4gX|3Gyr"]["n_gal"],
                                 "mw_sets_exposed": mw_sets,
                                 "mw_graded": rd == "ii"}
        say(f"  {foot:9s} reading {rd:4s}: {w:24s} n = {n}/{C['n_with_eN']} (3 Gyr {C['gX|3Gyr']['n_gal']}; r_t/2 edge "
            f"10 Gyr {C['4gX|10Gyr']['n_gal']}, 3 Gyr {C['4gX|3Gyr']['n_gal']}); Milky Way sets exposed (C0): "
            f"{mw_sets['C0_McMillan']}; (L1): {mw_sets['L1_low_census']}" + ("  [MW GRADED reading]" if rd == "ii" else ""))
if MUT:
    allzero = all(counts[k]["gX|10Gyr"]["n_gal"] == 0 for k in counts) and all(
        not any(d["exposed_10Gyr"] for d in v["sets"].values()) for v in mw_res.values())
    say(f"MUTATION EXPECTATION (push zero, nothing exposed, analytic check fails): "
        f"{'MET' if (allzero and aword == 'PUSH-DIFFERS') else 'NOT MET'}")

res = {"mutate": MUT, "constants": {"a0": A0, "a0_chae": A0_CHAE, "Ups_disk": UPS_D, "Ups_bulge": UPS_B,
                                     "g_MW_actual": G_MW_ACTUAL, "eN_MW_baryons": EN_MW_BARYONS},
       "controls": {"C1": bool(c1), "C2": bool(c2 and c2_present), "C3": bool(c3), "C3b": c3b, "C4": not mism},
       "sparc_counts": counts, "mw_masses": masses, "mw": mw_res, "mw_gX": GX_MW, "dwarf": dwarf, "words": words,
       "analytic_word": aword}
with open(JS, "w") as fh:
    json.dump(res, fh, indent=1, default=lambda o: float(o) if isinstance(o, (np.floating,)) else str(o))
with open(TSV, "w") as fh:
    cols = list(per_gal_rows[0].keys())
    fh.write("\t".join(cols) + "\n")
    for r in per_gal_rows:
        fh.write("\t".join(f"{r[c]:.4g}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
with open(OUT, "w") as fh:
    fh.write("\n".join(lines) + "\n")
