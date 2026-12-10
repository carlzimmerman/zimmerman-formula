"""BHR1 addendum A1: shared loading and system definitions (no network). Raw rows live outside the repo (argv / env)."""
import csv, math, os
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RAW = Path(os.environ.get("BHR1_RAW", ""))
G = 6.674e-11; c = 2.99792458e8; Msun = 1.989e30; AU = 1.495978707e11; pc = 3.0857e16; kpc = 1e3 * pc; Mpc = 1e6 * pc
yr = 3.15576e7
H0 = 67.40e3 / Mpc; OL = 0.6847; kappa = 0.5
rho_crit = 3 * H0**2 / (8 * math.pi * G)
A0 = {"canonical": kappa * c * math.sqrt(G * OL * rho_crit), "alt": kappa * c * math.sqrt(G * rho_crit)}
VC = 233e3; R0 = 8.2  # kpc, frozen
KNOWN = {4373465352415301632: "Gaia BH1", 5870569352746779008: "Gaia BH2", 4318465066420528000: "Gaia BH3"}
MSTAR = 1.0; MSTAR_BRACKET = (0.7, 1.3)  # departure D-A1-1: visible-star mass assumed (not on disk)

def nu(y): return 0.5 + math.sqrt(0.25 + 1.0 / y)

def fnum(s):
    try:
        v = float(s); return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None

def read_csv(p):
    with open(p, newline="") as f: return list(csv.DictReader(f))

def wb_ids():
    return set(np.load(REPO / "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/G5_superset_ids.npz")["source_id"].tolist())

def mbh_from_orbit(a_mas, plx, P_d, mstar=MSTAR):
    """dark companion: photocentre = star orbit; a_star^3/P^2 = M_BH^3/(M_BH+M*)^2 (AU, yr, Msun); solve for M_BH."""
    a = a_mas / plx; P = P_d / 365.25; f = a**3 / P**2
    lo, hi = 1e-3, 1e4
    for _ in range(200):
        m = 0.5 * (lo + hi)
        if m**3 / (m + mstar)**2 < f: lo = m
        else: hi = m
    return m

def systems():
    """BH1-3 (Q2, best orbital solution) + Q1 candidates with m2_lower > 5 and parallax_over_error > 10 (<= 30, largest m2)."""
    out = []
    q2 = read_csv(RAW / "q2_known.csv")
    for sid, nm in KNOWN.items():
        rows = [r for r in q2 if int(r["source_id"]) == sid]
        rows = [r for r in rows if fnum(r["semi_major_axis"])] or rows
        r = rows[0]
        plx = fnum(r["parallax"]); a = fnum(r["semi_major_axis"]); P = fnum(r["period"])
        mbh = mbh_from_orbit(a, plx, P)
        out.append({"name": nm, "source_id": sid, "ra": fnum(r["ra"]), "dec": fnum(r["dec"]), "plx": plx,
                    "plx_err": fnum(r["parallax_error"]), "pmra": fnum(r["pmra"]), "pmdec": fnum(r["pmdec"]),
                    "pmra_err": fnum(r["pmra_error"]), "pmdec_err": fnum(r["pmdec_error"]), "M_BH": mbh,
                    "M_BH_bracket": [mbh_from_orbit(a, plx, P, m) for m in MSTAR_BRACKET], "M_star": MSTAR,
                    "P_d": P, "P_err_d": fnum(r["period_error"]), "e": fnum(r["eccentricity"]), "a_mas": a,
                    "solution_type": r["solution_type"], "origin": "known"})
    q1 = RAW / "q1_candidates.csv"
    if q1.exists():
        drop = wb_ids(); rows = read_csv(q1)
        rows = [r for r in rows if int(r["source_id"]) not in drop and int(r["source_id"]) not in KNOWN]
        best = {}
        for r in rows:
            m2l = fnum(r["m2_lower"]); poe = (fnum(r["parallax"]) or 0) / (fnum(r["parallax_error"]) or 1e9)
            if m2l and m2l > 5 and poe > 10:
                sid = int(r["source_id"])
                if sid not in best or fnum(r["m2"]) > fnum(best[sid]["m2"]): best[sid] = r
        for r in sorted(best.values(), key=lambda r: -fnum(r["m2"]))[:30]:
            out.append({"name": f"DR4 {r['source_id']}", "source_id": int(r["source_id"]), "ra": fnum(r["ra"]),
                        "dec": fnum(r["dec"]), "plx": fnum(r["parallax"]), "plx_err": fnum(r["parallax_error"]),
                        "pmra": fnum(r["pmra"]), "pmdec": fnum(r["pmdec"]), "pmra_err": fnum(r["pmra_error"]),
                        "pmdec_err": fnum(r["pmdec_error"]), "M_BH": fnum(r["m2"]), "M_BH_bracket": [fnum(r["m2_lower"]), fnum(r["m2_upper"])],
                        "M_star": fnum(r["m1"]) or MSTAR, "P_d": fnum(r["period"]), "P_err_d": fnum(r["period_error"]),
                        "e": fnum(r["eccentricity"]), "a_mas": fnum(r["semi_major_axis"]), "solution_type": r["solution_type"],
                        "fluxratio": fnum(r["fluxratio"]), "origin": "dr4_candidate"})
    return out

def r_M_AU(M, a0): return math.sqrt(G * M * Msun / a0) / AU
