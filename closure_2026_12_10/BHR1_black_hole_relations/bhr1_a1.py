"""BHR1 addendum A1 scoring (items 7a-7c). No network.
  BHR1_RAW=<raw dir> python3 -I bhr1_a1.py [--mutate]   -> bhr1_a1.json / .out (or _MUTATE); derived tables only."""
import sys, math, json, csv
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import bhr1_a1_common as C
from astropy.coordinates import SkyCoord, Galactocentric
import astropy.units as u

MUT = "--mutate" in sys.argv
HERE = C.HERE; LINES = []; OUT = {"mutate": MUT}
def say(*a):
    s = " ".join(str(x) for x in a); LINES.append(s); print(s)

A0 = {k: v * (1e6 if MUT else 1) for k, v in C.A0.items()}
drop = C.wb_ids()
S = C.systems()
say(f"systems: {len(S)} ({sum(s['origin']=='known' for s in S)} known, {sum(s['origin']!='known' for s in S)} DR4 candidates)")

# ---------- 7a ----------
say("\n7a inner orbits: g = G M_tot / a_rel^2; bare-law shift dP/P = -(nu-1)/2; screened shift 0")
A = []
for s in S:
    if not s["P_d"]:
        continue
    Mt = s["M_BH"] + s["M_star"]
    if s["a_mas"]:
        a_star = s["a_mas"] / s["plx"]; a_rel = a_star * Mt / s["M_BH"]
    else:  # spectroscopic only: Kepler with the nss_masses m1 + m2 (departure D-A1-4)
        a_rel = (Mt * (s["P_d"] / 365.25)**2)**(1 / 3)
    g = C.G * Mt * C.Msun / (a_rel * C.AU)**2
    row = {"name": s["name"], "M_BH": s["M_BH"], "M_BH_bracket": s["M_BH_bracket"], "a_rel_AU": a_rel, "P_d": s["P_d"],
           "e": s["e"], "g": g, "sigP_over_P": (s["P_err_d"] or float("nan")) / s["P_d"], "solution_type": s["solution_type"]}
    for fo, a0 in A0.items():
        y = g / a0; n = C.nu(y)
        row[fo] = {"y": y, "nu_minus_1": n - 1, "dP_over_P": -(n - 1) / 2}
    row["shift_below_error"] = all(abs(row[f]["dP_over_P"]) < row["sigP_over_P"] for f in A0)
    A.append(row)
    say(f"  {s['name']:<24} M_BH {s['M_BH']:.2f} a_rel {a_rel:.2f} AU P {s['P_d']:.1f} d g {g:.2e} | canon y {row['canonical']['y']:.2e} "
        f"dP/P {row['canonical']['dP_over_P']:.1e}; alt {row['alt']['dP_over_P']:.1e} | sigP/P {row['sigP_over_P']:.1e} below: {row['shift_below_error']}")
w7a = "CONSISTENT" if A and all(r["shift_below_error"] for r in A) and max(abs(r[f]["dP_over_P"]) for r in A for f in A0) < 1e-6 else "SEE ROWS"
OUT["7a"] = {"rows": A, "word": w7a}; say(f"  7a word: {w7a}")

# K-a: Kepler on candidates with nss_masses m1, m2 (photocentre ~ star orbit when dark)
ka = []
for s in S:
    if s["origin"] == "known" or not (s["a_mas"] and s["P_d"]): continue
    Mt = s["M_BH"] + s["M_star"]; a_rel_kep = (Mt * (s["P_d"] / 365.25)**2)**(1 / 3)
    a_star_kep = a_rel_kep * s["M_BH"] / Mt
    ka.append(a_star_kep / (s["a_mas"] / s["plx"]))
OUT["K_a"] = {"N": len(ka), "median_ratio": float(np.median(ka)) if ka else None}
say(f"  K-a Kepler (DR4 candidates with m1, m2): N {len(ka)} median a_kepler/a_photocentre {OUT['K_a']['median_ratio']}")

# ---------- 7b ----------
say("\n7b wide companions: r_M, Milky Way field, co-movers in 5 r_M (frozen selection), R = dv_tan / sqrt(2 G M_tot / s)")
B = []; bg_counts = []; fg_counts = []
for s in S:
    d_kpc = 1 / s["plx"]
    co = SkyCoord(ra=s["ra"] * u.deg, dec=s["dec"] * u.deg, distance=d_kpc * u.kpc).transform_to(Galactocentric(galcen_distance=C.R0 * u.kpc))
    Rgc = math.hypot(co.x.to_value(u.kpc), co.y.to_value(u.kpc))
    gMW = C.VC**2 / (Rgc * C.kpc)
    row = {"name": s["name"], "M_BH": s["M_BH"], "d_kpc": d_kpc, "R_GC_kpc": Rgc}
    for fo, a0 in A0.items():
        rM = C.r_M_AU(s["M_BH"], a0); vdeep = (C.G * s["M_BH"] * C.Msun * a0)**0.25
        row[fo] = {"r_M_AU": rM, "r_M_arcsec": rM / (d_kpc * 1e3), "gMW_over_a0": gMW / a0, "v_deep_kms": vdeep / 1e3,
                   "dmu_deep_masyr": vdeep / 1e3 / (4.74 * d_kpc)}
    row["sig_mu_BH"] = math.hypot(s["pmra_err"], s["pmdec_err"])
    comps = []; nbg = []
    for k in range(6):
        p = C.RAW / f"q3_{s['source_id']}_{k}.csv"
        if not p.exists(): continue
        rows = [r for r in C.read_csv(p) if int(r["source_id"]) != s["source_id"]]
        nd = sum(int(r["source_id"]) in drop for r in rows); rows = [r for r in rows if int(r["source_id"]) not in drop]
        if k: nbg.append(len(rows)); continue
        row["dropped_wb_components"] = nd
        for r in rows:
            dra = (C.fnum(r["ra"]) - s["ra"]) * math.cos(math.radians(s["dec"])) * 3600; dde = (C.fnum(r["dec"]) - s["dec"]) * 3600
            th = math.hypot(dra, dde); sAU = th * d_kpc * 1e3
            dmu = math.hypot(C.fnum(r["pmra"]) - s["pmra"], C.fnum(r["pmdec"]) - s["pmdec"])
            sdmu = math.sqrt(C.fnum(r["pmra_error"])**2 + s["pmra_err"]**2 + C.fnum(r["pmdec_error"])**2 + s["pmdec_err"]**2) / math.sqrt(2)
            dv = 4.74 * dmu * d_kpc
            sdv = dv * math.hypot(sdmu / max(dmu, 1e-9), s["plx_err"] / s["plx"])
            Mt = s["M_BH"] + s["M_star"] + 0.8
            vb = math.sqrt(2 * C.G * Mt * C.Msun / (sAU * C.AU)) / 1e3
            R = dv / vb; sR = sdv / vb
            if sR > 0.3: wd = "NOT EVALUABLE"
            elif R - 3 * sR > 1: wd = "UNBOUND under Newton (NOT EVALUABLE for gravity)"
            elif R + 2 * sR <= 1: wd = "Newton-bound"
            else: wd = "between"
            comps.append({"source_id": int(r["source_id"]), "G": C.fnum(r["phot_g_mean_mag"]), "theta_arcsec": th, "s_AU": sAU,
                          "beyond_rM_canonical": sAU > row["canonical"]["r_M_AU"], "beyond_rM_alt": sAU > row["alt"]["r_M_AU"],
                          "dv_tan_kms": dv, "sig_dv": sdv, "v_bound_kms": vb, "R": R, "sig_R": sR, "word": wd})
    row["companions"] = comps; row["n_companions"] = len(comps); row["bg_counts"] = nbg
    row["bg_mean"] = float(np.mean(nbg)) if nbg else None
    nb = [c_ for c_ in comps if c_["beyond_rM_canonical"]]
    if not comps or (row["bg_mean"] is not None and len(comps) <= row["bg_mean"]): row["word"] = "NONE FOUND (at or below background)" if comps else "NONE FOUND"
    elif not nb: row["word"] = "NONE FOUND beyond r_M"
    else: row["word"] = "; ".join(sorted({c_["word"] for c_ in nb}))
    if row["bg_mean"] is not None: bg_counts.append(row["bg_mean"]); fg_counts.append(len(comps))
    B.append(row)
    say(f"  {s['name']:<24} d {d_kpc:.3f} kpc R_GC {Rgc:.2f} | r_M {row['canonical']['r_M_AU']:.0f}/{row['alt']['r_M_AU']:.0f} AU "
        f"= {row['canonical']['r_M_arcsec']:.0f}\" | gMW/a0 {row['canonical']['gMW_over_a0']:.2f}/{row['alt']['gMW_over_a0']:.2f} | "
        f"dmu_deep {row['canonical']['dmu_deep_masyr']:.3f} mas/yr vs sig_mu(BH) {row['sig_mu_BH']:.3f} | co-movers {len(comps)} "
        f"(bg {row['bg_mean']}) -> {row['word']}")
    for c_ in sorted(comps, key=lambda c_: c_["s_AU"])[:6]:
        say(f"      {c_['source_id']} G {c_['G']:.2f} s {c_['s_AU']:.0f} AU dv {c_['dv_tan_kms']:.2f}+-{c_['sig_dv']:.2f} km/s "
            f"v_bound {c_['v_bound_kms']:.2f} R {c_['R']:.2f}+-{c_['sig_R']:.2f} -> {c_['word']}")
OUT["7b"] = {"rows": B, "form_B_prediction": "Newtonian (11-05 reading, rule 5, screen; no EFE rule)"}

# ---------- 7c ----------
say("\n7c population (described only; no form-B-specific prediction, frozen)")
q1p = C.RAW / "q1_candidates.csv"
if q1p.exists():
    rows = [r for r in C.read_csv(q1p) if int(r["source_id"]) not in drop]
    ids = {}
    for r in rows: ids.setdefault(int(r["source_id"]), r)
    m2 = np.array([C.fnum(r["m2"]) for r in ids.values() if C.fnum(r["m2"])])
    e = np.array([C.fnum(r["eccentricity"]) for r in ids.values() if C.fnum(r["eccentricity"]) is not None])
    P = np.array([C.fnum(r["period"]) for r in ids.values() if C.fnum(r["period"])])
    fr = np.array([C.fnum(r["fluxratio"]) for r in ids.values() if C.fnum(r["fluxratio"]) is not None])
    q = lambda x: [float(v) for v in np.percentile(x, [10, 50, 90])] if len(x) else None
    OUT["7c"] = {"rows_fetched": len(rows), "systems": len(ids), "m2_q10_50_90": q(m2), "e_q": q(e), "P_days_q": q(P),
                 "fluxratio_q": q(fr), "n_m2_gt_5": int((m2 > 5).sum()), "n_m2_gt_10": int((m2 > 10).sum()), "word": "none (no form-B-specific prediction)"}
    say(f"  {json.dumps(OUT['7c'])}")

if MUT:
    bite = {"a0x1e6_shift_exceeds_error": any(not r["shift_below_error"] for r in A)}
    OUT["bites"] = bite; say(f"MUTATE bites: {bite}")
name = "bhr1_a1_MUTATE" if MUT else "bhr1_a1"
json.dump(OUT, open(HERE / f"{name}.json", "w"), indent=1, default=float)
open(HERE / f"{name}.out", "w").write("\n".join(LINES) + "\n")
sys.exit(0 if (not MUT or all(OUT["bites"].values())) else 1)
