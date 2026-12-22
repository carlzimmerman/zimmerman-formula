#!/usr/bin/env python3
"""MBF11 B-2, the bound (CANDIDATES.md section 2): which SPARC galaxies and which Milky Way tracer sets carry radii where
the push of distant structure exceeds the baryons' own Newtonian pull (g_bar < g_X, and < 4 g_X as information), with
the drain time t_f = 2.3 sqrt(2 r / g_X) within 10 Gyr (3 Gyr as information). Record numbers only, no download.

  python3 mbf11_counts.py            -> mbf11_counts.out / .json
  python3 mbf11_counts.py --mutate   -> mbf11_counts_MUTATE.out / .json  (grad Xi_ext dropped from the charge's force
                                        law: the push is 0, nothing may be exposed, the analytic check must FAIL)
mu_K = 0; P9 not evaluated. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; the charge is
cold dark energy, never a particle."""
import contextlib
import csv
import io
import json
import math
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
import mbf11_mw as MW  # noqa: E402

MUT = "--mutate" in sys.argv
SUF = "_MUTATE" if MUT else ""
OUT = open(os.path.join(HERE, f"mbf11_counts{SUF}.out"), "w")


def say(s=""):
    print(s)
    OUT.write(str(s) + "\n")


A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
A0_EFC1 = {"canonical": 9.36e-11, "alt": 1.13e-10}
FOOTS = ("canonical", "alt")
A0_CHAE = 1.2e-10
KPC, GYR, G, MSUN = MW.KPC, MW.GYR, MW.G, MW.MSUN
C_TF = 2.3
TIMES = (10.0, 3.0)
CUTS = (1.0, 4.0)
EFC1 = json.load(open(os.path.join(REPO, "closure_2026_11_12", "EFC1_external_field_convention", "efc1_results.json")))
G_TOT, G_BAR = EFC1["g_tot"], EFC1["g_baryons_only"]
R3_KPC = 99.5                                  # RSC1, rule 6's R_3 for the Milky Way

AN = json.load(open(os.path.join(HERE, f"mbf11_analytic{SUF}.json")))
FAILS = []


def ka(name, ok, detail):
    say(f"  [{'PASS' if ok else 'FAIL'}] {name} ({detail})")
    if not ok:
        FAILS.append(name)


def push_of(gX):
    """the push on the charge: grad Xi_ext (B-1, PUSH-EQUALS-EFE); the mutant drops it from the force law."""
    return 0.0 if MUT else gX


def t_f(r_m, g):
    return float("inf") if g <= 0 else C_TF * math.sqrt(2.0 * r_m / g)


def r_T(g, T_gyr):
    """radius [m] where t_f = T."""
    return g * (T_gyr * GYR) ** 2 / (2.0 * C_TF ** 2)


# ---------------------------------------------------------------- SPARC (QX8's loader logic, copied)
def load_sparc():
    d_ = os.path.join(REPO, "real_research", "data", "sparc_data")
    keys = ("T", "D", "eD", "fD", "Inc", "eInc", "L36", "eL36", "Reff", "SBeff", "Rdisk", "SBdisk", "MHI", "RHI",
            "Vflat", "eVflat", "Q")
    meta = {}
    for line in open(os.path.join(REPO, "real_research", "data", "SPARC_Lelli2016c.mrt")):
        tok = line.split()
        if len(tok) != 19:
            continue
        try:
            meta[tok[0]] = dict(zip(keys, [float(t) for t in tok[1:18]]))
        except ValueError:
            continue
    gal = {}
    nfiles = 0
    for f in sorted(os.listdir(d_)):
        if not f.endswith("_rotmod.dat"):
            continue
        nfiles += 1
        d = np.genfromtxt(os.path.join(d_, f), comments="#")
        if d.ndim != 2 or d.shape[1] < 6:
            continue
        nm = f.replace("_rotmod.dat", "")
        R = d[:, 0] * KPC
        VB2 = np.sign(d[:, 3]) * d[:, 3] ** 2 + 0.50 * d[:, 4] ** 2 + 1.4 * 0.50 * d[:, 5] ** 2   # Upsilon 0.50 / 0.70
        GB = VB2 * 1e6 / R
        GO = (d[:, 1] * 1e3) ** 2 / R
        OK = (GB > 0) & (GO > 0) & np.isfinite(GB) & (d[:, 1] > 0)
        gal[nm] = dict(R=R[OK], GB=GB[OK], n_all=len(R), meta=meta[nm])
    return gal, meta, nfiles


def expose_one(R, GB, g, cut, T):
    """per galaxy: is R_last exposed in time; the exposed radius; points of the outer run with t_f <= T; any point."""
    if g <= 0 or len(R) == 0:
        return dict(exposed=False, r_X=None, n_pts=0, any_pt=False)
    below = GB < cut * g
    intime = np.array([t_f(r, g) <= T * GYR for r in R])
    any_pt = bool(np.any(below & intime))
    if not below[-1]:
        return dict(exposed=False, r_X=None, n_pts=0, any_pt=any_pt)
    j0 = len(R) - 1
    while j0 > 0 and below[j0 - 1]:
        j0 -= 1
    run = np.zeros(len(R), bool)
    run[j0:] = True
    return dict(exposed=bool(intime[-1]), r_X=float(R[j0] / KPC), n_pts=int(np.sum(run & intime)), any_pt=any_pt)


def count(gal, fields, cut, T, subset=None):
    """fields: name -> push [m/s^2]. Returns counts over galaxies with a field and a loaded curve."""
    names = [n for n in sorted(fields) if n in gal and (subset is None or n in subset)]
    ex, npts, anyp, lst = 0, 0, 0, []
    for n in names:
        q = gal[n]
        e = expose_one(q["R"], q["GB"], fields[n], cut, T)
        if e["exposed"]:
            ex += 1
            npts += e["n_pts"]
            lst.append(dict(name=n, R_last_kpc=round(float(q["R"][-1] / KPC), 2), gbar_last=float(q["GB"][-1]),
                            gX=fields[n], r_X_kpc=e["r_X"], n_pts=e["n_pts"],
                            tf_last_Gyr=round(t_f(q["R"][-1], fields[n]) / GYR, 2)))
        anyp += e["any_pt"]
    return dict(n_field=len(names), exposed=ex, points=npts, any_point=int(anyp), list=lst)


# ---------------------------------------------------------------- known answers
say("MBF11 B-2: exposure of bodies the hosted result calls hosts" + ("   [MUTATE: grad Xi_ext dropped; push = 0]" if MUT else ""))
say("criteria: CANDIDATES.md (a6a07ce809); contract FROZEN_CRITERIA_START_AND_ISOLATED_ADDENDUM.md Part B (5db076a1ab)")
say("")
say("KNOWN ANSWERS")
gal, meta, nfiles = load_sparc()
ka("SPARC rotmod files", nfiles == 175 and len(gal) == 175, f"{nfiles} files, {len(gal)} loaded")
Mt = MW.M_sph(1000.0) / MSUN
ka("census total 6.6814e10 Msun (MWI1 KA1, EFC1)", abs(Mt / 6.6814e10 - 1) < 1e-3, f"M_sph(1000 kpc) = {Mt:.5e}")
f27 = MW.M_sph(27.0) / MW.M_sph(1000.0)
ka("Lean premise of MBF11.mw_dr4_inside: census M(<27 kpc) / M_tot > 0.0942", f27 > 0.0942, f"{f27:.4f}")
rt = max(abs(MW.nu1(MW.invert(x)) * MW.invert(x) / x - 1) for x in (0.0127, 0.01053, 0.053, 0.12))
ka("nu(e) e = x round trip", rt < 1e-10, f"worst {rt:.1e}")
for fo in FOOTS:
    a0e = A0_EFC1[fo]
    for nm, e in (("R  record's (Newtonian source)", G_TOT / a0e), ("B  baryons-only source", G_BAR / a0e)):
        ref = EFC1["results"][fo][nm]["actual_a0"]
        got = MW.actual(e)
        ka(f"EFC1 {fo} reading {nm[0]} actual field", abs(got / ref - 1) < 1e-3, f"{got:.5f} against {ref:.5f} a0")
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_05", "EFT1_external_field_versus_tides_on_sparc"))
with contextlib.redirect_stdout(io.StringIO()):
    import eft1_env as E  # noqa: E402  (read-only import)
CH = E.chae()
ka("Chae 2021 Table 3 rows matched to SPARC", len(CH) == 109 and all(n in gal for n in CH), f"{len(CH)} rows")
names = sorted(gal)
KT, H0 = E.kt_env(names, meta)
kt_ok = [n for n in names if KT[n]["kt"]]
memb = sum(KT[n]["member"] == 1 for n in kt_ok)
ukt = [KT[n]["U_kt"] for n in kt_ok]
both = [n for n in kt_ok if n in CH]
ukb = [KT[n]["U_kt"] for n in both]
# DEPARTURES D1: the inventory prints the U_kt range over the 86 galaxies with both fields, not over all 137
ka("KT2017 proxy (EFT1 inventory: 137 defined, 45 members; 86 with Chae too, their U_kt -13.23 .. -10.46)",
   len(kt_ok) == 137 and memb == 45 and len(both) == 86 and abs(min(ukb) + 13.23) < 0.006 and abs(max(ukb) + 10.46) < 0.006,
   f"{len(kt_ok)} defined, {memb} members, {len(both)} with Chae, their range {min(ukb):.3f} .. {max(ukb):.3f}; "
   f"all 137: {min(ukt):.3f} .. {max(ukt):.3f}")
ka("analytic word read from mbf11_analytic" + SUF + ".json", AN["word"] == "PUSH-EQUALS-EFE",
   f"word {AN['word']}")
if FAILS and not MUT:
    say("STOPPED: a known answer failed")
    sys.exit(1)
if MUT and FAILS != ["analytic word read from mbf11_analytic_MUTATE.json"]:
    say(f"MUTANT: unexpected known-answer failures {FAILS}")

# ---------------------------------------------------------------- fields per reading
UND = {n for n in CH if meta[n]["Q"] <= 2 and meta[n]["Inc"] >= 30}


def sparc_fields(fo):
    a0 = A0[fo]
    F = {}
    F["(i) Chae maxclu, Newtonian source"] = {n: MW.actual(10 ** c["U_max"] * A0_CHAE / a0) * a0 for n, c in CH.items()}
    F["(ii) Chae maxclu, actual field"] = {n: 10 ** c["U_max"] * A0_CHAE for n, c in CH.items()}
    F["(iii) KT2017 proxy (baryons), Newtonian source"] = {n: MW.actual(10 ** KT[n]["U_kt"] / a0) * a0 for n in kt_ok}
    F["info: Chae noclu, Newtonian source"] = {n: MW.actual(10 ** c["U_no"] * A0_CHAE / a0) * a0 for n, c in CH.items()}
    F["info: Chae noclu, actual field"] = {n: 10 ** c["U_no"] * A0_CHAE for n, c in CH.items()}
    F["info: KT2017 proxy as the actual field"] = {n: 10 ** KT[n]["U_kt"] for n in kt_ok}
    return {k: {n: push_of(g) for n, g in v.items()} for k, v in F.items()}, F


def mw_fields(fo):
    a0 = A0[fo]
    F = {"(i) R: item 81 as a Newtonian source (information)": MW.actual(G_TOT / a0) * a0,
         "(ii) A: item 81 as the actual field (GRADED, Carl's decision 2026-11-12)": G_TOT,
         "(iii) B: baryons-only source (information)": MW.actual(G_BAR / a0) * a0,
         "info: R' 0.01273 as the lanes used it": MW.actual(0.01273) * a0}
    return {k: push_of(v) for k, v in F.items()}, F


# Milky Way tracer sets (radii in kpc)
MG = json.load(open(os.path.join(REPO, "closure_2026_12_21", "MGR1_milky_way_gate_rescore", "mgr1_sb1_repaired_mwb1.json")))
PLT = json.load(open(os.path.join(REPO, "closure_2026_11_12", "PLT1_outer_mass_vs_literature", "plt1_results.json")))
LVD = list(csv.DictReader(open(os.path.join(REPO, "real_research", "data", "dsph", "lvd_dwarf_mw.csv"))))
SETS = {
    "DR4 curve (G12): the gate's 39 bins": [float(r) for r in MG["curve"]["R"]],
    "DR4 curve (G12): published points and slope rows (V(20); 15-27.5 kpc)": [20.0, 27.5],
    "outer halo tracers: DR4 halo run OCR1 / OCR1B (20-80 kpc)": [20.0, 80.0],
    "outer halo tracers: PLT1 halo-star rows H": [float(r["r"]) for r in PLT["rows"]["H"]],
    "satellites: Local Volume Database, 68 Milky Way satellites": [float(r["distance_gc"]) for r in LVD],
    "satellites: PLT1 satellite and cluster rows S": [float(r["r"]) for r in PLT["rows"]["S"]],
}
ka("tracer sets read", len(SETS["DR4 curve (G12): the gate's 39 bins"]) == 39 and len(SETS["satellites: Local Volume Database, 68 Milky Way satellites"]) == 68
   and len(SETS["outer halo tracers: PLT1 halo-star rows H"]) == 8 and len(SETS["satellites: PLT1 satellite and cluster rows S"]) == 10,
   "39 / 68 / 8 / 10")


def mw_block(g, cut, T, gas=None):
    rX = MW.r_edge(cut * g, gas) if g > 0 else float("inf")
    rT = r_T(g, T) / KPC if g > 0 else 0.0
    out = {}
    for nm, rs in SETS.items():
        Rmax = max(rs)
        members = [r for r in rs if r > rX and r <= rT]
        out[nm] = dict(R_max=Rmax, outermost_exposed_in_time=bool(Rmax > rX and Rmax <= rT), n_members=len(rs),
                       n_beyond_edge=sum(r > rX for r in rs), n_beyond_edge_in_time=len(members),
                       tf_Rmax_Gyr=t_f(Rmax * KPC, g) / GYR)
    return dict(r_X_kpc=rX, r_T_kpc=rT, sets=out)


RES = dict(mutate=MUT, analytic_word=AN["word"], sparc={}, mw={}, dwarf={}, words={})
for fo in FOOTS:
    say("")
    say("=" * 118)
    say(f"FOOTING {fo} (a0 = {A0[fo]:.4e} m/s^2)")
    say("=" * 118)
    SF, SF_raw = sparc_fields(fo)
    RES["sparc"][fo] = {}
    say("SPARC (Upsilon 0.50 / 0.70; valid points as QX8; exposed: g_bar(R_last) below the cut, t_f(R_last) <= T)")
    say(f"  {'reading':52s} {'N field':>7s} {'missing':>7s}   exposed galaxies (points) at  g_X,10Gyr | g_X,3Gyr | 4g_X,10Gyr | 4g_X,3Gyr   [Q<=2,i>=30 at g_X,10]  any point g_X,10")
    for rd, fields in SF.items():
        cells = {}
        for cut in CUTS:
            for T in TIMES:
                cells[f"{int(cut)}gX_{int(T)}Gyr"] = count(gal, fields, cut, T)
        und = count(gal, fields, 1.0, 10.0, subset=UND)
        c0 = cells["1gX_10Gyr"]
        gx = np.array(list(SF_raw[rd].values()))
        RES["sparc"][fo][rd] = dict(cells=cells, undisturbed_1gX_10Gyr=und, gX_median=float(np.median(gx)),
                                    gX_range=[float(gx.min()), float(gx.max())], missing=len(gal) - c0["n_field"])
        say(f"  {rd:52s} {c0['n_field']:7d} {len(gal) - c0['n_field']:7d}   "
            + " | ".join(f"{cells[k]['exposed']:3d} ({cells[k]['points']:4d})" for k in ("1gX_10Gyr", "1gX_3Gyr", "4gX_10Gyr", "4gX_3Gyr"))
            + f"   [{und['exposed']:3d} of {und['n_field']}]  {c0['any_point']:3d}")
        say(f"  {'':52s} g_X median {np.median(gx):.3e} m/s^2, range {gx.min():.3e} .. {gx.max():.3e}")
    say("")
    say("Milky Way (census baryons, spherical enclosed mass; R_3 = 99.5 kpc under rule 6, RSC1)")
    MF, MF_raw = mw_fields(fo)
    RES["mw"][fo] = {}
    for rd, g in MF.items():
        say(f"  {rd}: g_X = {MF_raw[rd]:.4e} m/s^2 ({MF_raw[rd] / A0[fo]:.5f} a0); push {g:.4e}")
        RES["mw"][fo][rd] = dict(gX=MF_raw[rd], push=g, cells={})
        for cut in CUTS:
            for T in TIMES:
                b = mw_block(g, cut, T)
                bg = mw_block(g, cut, T, gas="MB15")
                RES["mw"][fo][rd]["cells"][f"{int(cut)}gX_{int(T)}Gyr"] = dict(census=b, with_MB15_hot_gas=bg)
                exp_sets = [k for k, v in b["sets"].items() if v["n_beyond_edge_in_time"] > 0]
                say(f"     cut {int(cut)} g_X, {int(T):2d} Gyr: edge r_X = {b['r_X_kpc']:7.1f} kpc (with MB15 hot gas {bg['r_X_kpc']:7.1f}), "
                    f"drain reaches r_T = {b['r_T_kpc']:7.1f} kpc; sets with members beyond the edge in time: {len(exp_sets)}")
                for k, v in b["sets"].items():
                    if v["n_beyond_edge"] or cut == 1 and T == 10:
                        say(f"        {k:72s} R_max {v['R_max']:6.1f} kpc: {v['n_beyond_edge_in_time']:2d} of {v['n_members']:2d} beyond the edge in time "
                            f"({v['n_beyond_edge']:2d} beyond the edge); outermost exposed in time: {v['outermost_exposed_in_time']}; t_f(R_max) {v['tf_Rmax_Gyr']:.2f} Gyr")
    say("")
    say("Illustration: a 4e8 Msun dwarf in the Milky Way's field (point mass outside the body)")
    RES["dwarf"][fo] = {}
    GMd = G * 4e8 * MSUN
    for rd, g in MF.items():
        row = {}
        for cut in CUTS:
            rX = math.sqrt(GMd / (cut * g)) / KPC if g > 0 else float("inf")
            row[f"{int(cut)}gX"] = dict(r_X_kpc=rX, tf_rX_Gyr=t_f(rX * KPC, g) / GYR if g > 0 else float("inf"))
        row["r_T10_kpc"] = r_T(g, 10.0) / KPC
        row["r_T3_kpc"] = r_T(g, 3.0) / KPC
        RES["dwarf"][fo][rd] = row
        say(f"  {rd[:60]:60s} r_X {row['1gX']['r_X_kpc']:6.2f} kpc (t_f {row['1gX']['tf_rX_Gyr']:.2f} Gyr), r_X/2 edge "
            f"{row['4gX']['r_X_kpc']:6.2f} kpc (t_f {row['4gX']['tf_rX_Gyr']:.2f} Gyr); drain reaches {row['r_T10_kpc']:.0f} / {row['r_T3_kpc']:.0f} kpc in 10 / 3 Gyr")

# ---------------------------------------------------------------- words (B3)
say("")
say("=" * 118)
say("WORDS (B3), per footing and reading of the external field")
say("=" * 118)
pushes = AN["word"] == "PUSH-EQUALS-EFE"
SPARC_TO_MW = {"(i) Chae maxclu, Newtonian source": "(i) R: item 81 as a Newtonian source (information)",
               "(ii) Chae maxclu, actual field": "(ii) A: item 81 as the actual field (GRADED, Carl's decision 2026-11-12)",
               "(iii) KT2017 proxy (baryons), Newtonian source": "(iii) B: baryons-only source (information)"}
for fo in FOOTS:
    RES["words"][fo] = {}
    for rd, mrd in SPARC_TO_MW.items():
        sc = RES["sparc"][fo][rd]["cells"]
        n = sc["1gX_10Gyr"]["exposed"]
        mwc = RES["mw"][fo][mrd]["cells"]["1gX_10Gyr"]["census"]["sets"]
        mw_out = [k for k, v in mwc.items() if v["outermost_exposed_in_time"]]
        mw_mem = [k for k, v in mwc.items() if v["n_beyond_edge_in_time"] > 0]
        mw_graded = mrd.startswith("(ii)")
        hit = n > 0 or (mw_graded and len(mw_out) > 0)
        if not pushes:
            word = "ISOLATED-SAFE (no push)"
        else:
            word = f"ISOLATED-EXPOSED ({n})" if hit else "ISOLATED-SAFE"
        RES["words"][fo][rd] = dict(word=word, n=n, n_field=sc["1gX_10Gyr"]["n_field"], n_3Gyr=sc["1gX_3Gyr"]["exposed"],
                                    n_4gX=sc["4gX_10Gyr"]["exposed"], n_4gX_3Gyr=sc["4gX_3Gyr"]["exposed"],
                                    mw_reading=mrd, mw_graded=mw_graded, mw_sets_outermost=mw_out, mw_sets_members=mw_mem)
        say(f"  {fo:9s} {rd:48s} {word:24s} n = {n} of {sc['1gX_10Gyr']['n_field']} (3 Gyr {sc['1gX_3Gyr']['exposed']}; "
            f"4 g_X {sc['4gX_10Gyr']['exposed']}; 4 g_X and 3 Gyr {sc['4gX_3Gyr']['exposed']})")
        say(f"  {'':9s} {'':48s} Milky Way ({'graded' if mw_graded else 'information'}): outermost exposed in time: "
            f"{mw_out if mw_out else 'none'}; with members exposed in time: {len(mw_mem)} sets")
if MUT:
    tot = sum(RES["sparc"][fo][rd]["cells"][c]["exposed"] for fo in FOOTS for rd in RES["sparc"][fo] for c in RES["sparc"][fo][rd]["cells"])
    tot_mw = sum(v["n_beyond_edge_in_time"] for fo in FOOTS for rd in RES["mw"][fo] for c in RES["mw"][fo][rd]["cells"].values()
                 for v in c["census"]["sets"].values())
    bit = tot == 0 and tot_mw == 0 and AN["word"] != "PUSH-EQUALS-EFE"
    say("")
    say(f"MUTATION: counts summed over every cell {tot} (SPARC) and {tot_mw} (Milky Way members); analytic word {AN['word']}: "
        + ("the push vanished, nothing is exposed and the analytic check fails: THE MUTATION BITES" if bit else "THE MUTATION DID NOT BITE"))
    RES["mutation_bites"] = bit
say("")
say("Information only. No gate word moves; the rows keep their grading. mu_K = 0; P9 not evaluated. kappa = 1/2, 5.41 and L* FITTED.")
json.dump(RES, open(os.path.join(HERE, f"mbf11_counts{SUF}.json"), "w"), indent=1, default=float)
OUT.close()
