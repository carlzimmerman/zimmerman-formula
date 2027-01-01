#!/usr/bin/env python3
"""PRG1 separation report (written after the sealed tables were made; reads only them; no data of any kind).

    python3 -I -B prg1_separation.py        writes prg1_separation.out

For the vertical-force tables: per quantity, the values of ODF1 (five rows), RM-v and the halo (census rows, four
masses), the same-row gap (min over census rows, and masses), the cross-row separation (ODF1's five rows against every
rival row; 0 when the ranges overlap) and the 1-sigma precision PL1 asks (= the same-row gap), the 3-sigma precision
for a cross-row split (= separation / 3). For the pulsars: how many are blocked by their own distance band, and the ten
with the largest gap over forecast error in 10 years. Information only; no gate word moves; footings never pooled.
"""
import csv, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
R0 = 8.122
ODF = ["mcm", "R_Lian_F_Lia", "R_Lian_F_Val", "R_APO_L_Lia", "R_APO_L_Val"]
CEN = ODF[1:]
MAS = ["H_M085", "H_M101", "H_M117", "H_M138"]
OUT = []


def say(s=""):
    print(s); OUT.append(s)


def load_kz(foot):
    T = {}
    for r in csv.DictReader(l for l in open(os.path.join(HERE, f"PRG1_KZ_PREDICTIONS_{foot}.csv")) if not l.startswith("#")):
        T[r["model"], r["baryon_row"], round(float(r["R_kpc"]), 3), round(float(r["z_kpc"]), 2)] = (float(r["Kz_over_2piG"]), float(r["Sigma_lt_z"]))
    return T


def quantities(T):
    def K(m, t, R, z): return T[m, t, round(R, 3), z][0]
    def Sg(m, t, R, z): return T[m, t, round(R, 3), z][1]
    return [
        ("K_z/2piG (R0, 1.1)", lambda m, t: K(m, t, R0, 1.1), "Msun/pc^2"),
        ("K_z/2piG (R0, 0.5)", lambda m, t: K(m, t, R0, 0.5), "Msun/pc^2"),
        ("K_z/2piG (R0, 2.0)", lambda m, t: K(m, t, R0, 2.0), "Msun/pc^2"),
        ("Sigma(<1.1) at R0", lambda m, t: Sg(m, t, R0, 1.1), "Msun/pc^2"),
        ("ratio K_z(R0, 2.0)/K_z(R0, 1.1)", lambda m, t: K(m, t, R0, 2.0) / K(m, t, R0, 1.1), ""),
        ("ratio K_z(R0, 1.1)/K_z(R0, 0.5)", lambda m, t: K(m, t, R0, 1.1) / K(m, t, R0, 0.5), ""),
        ("K_z/2piG (12, 1.1)", lambda m, t: K(m, t, 12.0, 1.1), "Msun/pc^2"),
        ("scale length of K_z(R, 1.1), R 6 to 12 (kpc)", lambda m, t: 6.0 / math.log(K(m, t, 6.0, 1.1) / K(m, t, 12.0, 1.1)), "kpc"),
        ("ratio K_z(12, 1.1)/K_z(R0, 1.1)", lambda m, t: K(m, t, 12.0, 1.1) / K(m, t, R0, 1.1), ""),
    ]


def sep(a, b):
    if min(a) <= max(b) and min(b) <= max(a):
        return 0.0
    return min(abs(x - y) for x in a for y in b)


for foot in ("canonical", "alt"):
    T = load_kz(foot)
    say(f"=== {foot}: vertical force (K_z/2piG and Sigma in Msun/pc^2)")
    say("quantity | ODF1 (5 rows) | RM-v (census) | halo (census x 4 masses) | same-row gap RM-v / halo | cross-row separation RM-v / halo | 3-sigma precision for the cross-row split")
    for name, f, u in quantities(T):
        o = [f("ODF1", t) for t in ODF]; v = [f("RMv", t) for t in CEN]; h = [f(m, t) for m in MAS for t in CEN]
        gv = min(abs(f("ODF1", t) - f("RMv", t)) for t in CEN); gh = min(abs(f("ODF1", t) - f(m, t)) for t in CEN for m in MAS)
        sv, sh = sep(o, v), sep(o, h)
        say(f"{name} | {min(o):.3f}-{max(o):.3f} | {min(v):.3f}-{max(v):.3f} | {min(h):.3f}-{max(h):.3f} | {gv:.3f} / {gh:.3f} | {sv:.3f} / {sh:.3f} | "
            f"{(sv / 3 if sv else float('nan')):.3f} / {(sh / 3 if sh else float('nan')):.3f} {u}")
    # census-only ODF1 (McMillan left out), information
    say("  census rows only for ODF1 (McMillan left out), information:")
    for name, f, u in quantities(T)[:5]:
        o = [f("ODF1", t) for t in CEN]; v = [f("RMv", t) for t in CEN]; h = [f(m, t) for m in MAS for t in CEN]
        say(f"  {name}: ODF1 {min(o):.3f}-{max(o):.3f}; separation RM-v {sep(o, v):.3f}, halo {sep(o, h):.3f}")
    # pulsars
    rows = list(csv.DictReader(l for l in open(os.path.join(HERE, f"PRG1_PULSAR_POWER_{foot}.csv")) if not l.startswith("#")))
    cov = [r for r in rows if r["gap_RMv"] != "nan"]
    blockR = sum(float(r["sigma_band"]) >= float(r["gap_RMv"]) for r in cov); blockH = sum(float(r["sigma_band"]) >= float(r["gap_halo"]) for r in cov)
    say(f"=== {foot}: pulsars: {len(rows)} predicted, {len(cov)} with rivals covered; blocked by their own distance band (half-band >= gap): RM-v {blockR}, halo {blockH}")
    gv = sorted(float(r["gap_RMv"]) for r in cov)
    say(f"  gap to RM-v: median {gv[len(gv) // 2]:.2e}, 90th pct {gv[int(0.9 * len(gv))]:.2e}, max {gv[-1]:.2e} m/s^2")
    top = sorted(cov, key=lambda r: -float(r["gap_RMv"]) / float(r["sigma_fc_10yr"]))[:10]
    for r in top:
        say(f"  {r['name']:14s} {r['distance_method']:8s} gap RM-v {float(r['gap_RMv']):.2e} halo {float(r['gap_halo']):.2e} band {float(r['sigma_band']):.2e} "
            f"needed (1 sigma, RM-v) {float(r['sigma_needed_RMv_1sig']):.2e}; forecast now {float(r['sigma_fc_now']):.2e}, 10 yr {float(r['sigma_fc_10yr']):.2e} {r['pta_memory_unverified']}")
    pta = [r for r in cov if r["pta_memory_unverified"]]
    say(f"  timing-array pulsars (memory list) among those predicted: {len(pta)}: " +
        ", ".join(f"{r['name']} (gap RM-v {float(r['gap_RMv']):.1e}, needed {float(r['sigma_needed_RMv_1sig']):.1e})" for r in pta))
open(os.path.join(HERE, "prg1_separation.out"), "w").write("\n".join(OUT) + "\n")
