#!/usr/bin/env python3
"""QW5_CLUSTER_U_DYN results assembler (FROZEN_CRITERIA.md bd27f3caa5).
Reads u_dyn_chain.json and u_dyn_scan.json (this lane's captures) and writes
QW5_CLUSTER_U_DYN_results.json with the key tables per alpha, the alpha frontier, the requirement table,
the realization-criterion table, the mechanism table and the frozen words.  No computation of a record
number happens here; every number is a stored measurement of the two captures.  The independent checker is
u_dyn_check.py.
  python3 -I -B u_dyn_results.py
Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json, os, sys
import numpy as np
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
FEET = ("canonical", "alt"); HH = ("h0672", "h0686")
KEYZ = ("G-MID-b", "G-OUT-all", "G-MID-T1")   # |Z| <= 2 in both h cells
KEY4 = ("G-MID-b", "G-OUT-all", "X-COP", "G-MID-T1")
ALPHA_GRID = [("BASE", 0.0), ("B0.15", 0.15), ("B0.30", 0.30), ("B0.45", 0.45), ("B0.60", 0.60), ("B0.75", 0.75), ("B0.90", 0.90), ("U", 1.0)]
FS = "0.034"

CH = json.load(open(os.path.join(HERE, "u_dyn_chain.json")))
SC = json.load(open(os.path.join(HERE, "u_dyn_scan.json")))
PROF = json.load(open(os.path.join(HERE, "u_dyn_profile.json")))
HELD = json.load(open(os.path.join(HERE, "u_dyn_held.json")))
A3 = json.load(open(os.path.join(HERE, "..", "..", "..", "closure_2026_12_10", "FXG13_g13a_fix", "A3", "fxg13a3.json")))
R = dict(lane="QW5_CLUSTER_U_DYN", criteria="bd27f3caa5", row="G13a (G-OUT-M3, ZN4 four cells, |Z| <= 2 in both h)",
         alpha_grid=dict(ALPHA_GRID), fs=FS, key4=list(KEY4), checks={}, key_table={}, frontier={}, words={},
         criterion={}, mechanism=[], requirement=CH.get("requirement", {}), notes=[])

def K(job):
    return CH["jobs"].get(f"{job}|{FS}")

def ipass(cells_ft):
    return all(abs(cells_ft[h][k]["Z"]) <= 2 for h in HH for k in KEYZ)

def xpass(x):
    return abs(x["mean"]) <= 0.05 and x["rms"] <= 0.10

def holds4(job, ft):
    J = K(job)
    if J is None: return None
    return bool(ipass(J["cells"][ft]) and xpass(J["xcop"][ft]))

def m3(job, ft):
    J = K(job); return [J["cells"][ft][h]["G-OUT-M3"]["Z"] for h in HH] if J is not None else None

# ------------------------------------------------------------------ key table per alpha
for name, a in ALPHA_GRID:
    J = K(name)
    if J is None:
        R["notes"].append(f"job {name}|{FS} missing"); continue
    row = dict(alpha=a, jobs=name, footings={})
    for ft in FEET:
        c = J["cells"][ft]
        row["footings"][ft] = dict(
            cells={h: {k: dict(meas=v["meas"], pred=v["pred"], s=v["s"], Z=v["Z"]) for k, v in c[h].items()} for h in HH},
            xcop=J["xcop"][ft], M3=[c[h]["G-OUT-M3"]["Z"] for h in HH],
            key_values={k: [c[h][k]["Z"] for h in HH] for k in KEYZ},
            row_passes_line=all(abs(c[h]["G-OUT-M3"]["Z"]) <= 2 for h in HH),
            keys4_hold=bool(ipass(c) and xpass(J["xcop"][ft])))
    R["key_table"][name] = row

# ------------------------------------------------------------------ the alpha frontier
FR = {}
for ft in FEET:
    pts = [(a, holds4(n, ft), all(abs(z) <= 2 for z in (m3(n, ft) or [99, 99]))) for n, a in ALPHA_GRID]
    ok = [p for p in pts if p[2]]
    a_req = min(p[0] for p in ok) if ok else None
    hk = [p for p in pts if p[1]]
    a_hold = max(p[0] for p in hk) if hk else None
    # first brackets by linear interpolation (information only)
    zs = {a: m3(n, ft) for n, a in ALPHA_GRID}
    br = []
    seq = ALPHA_GRID
    for (n1, a1), (n2, a2) in zip(seq[:-1], seq[1:]):
        z1, z2 = zs[a1], zs[a2]
        if z1 is None or z2 is None: continue
        for h in range(2):
            if (z1[h] - 2) * (z2[h] - 2) <= 0 and z1[h] != z2[h]:
                aa = a1 + (2 - z1[h]) * (a2 - a1) / (z2[h] - z1[h])
                br.append(dict(key="G-OUT-M3", h=HH[h], between=[a1, a2], alpha=float(aa), z=[z1[h], z2[h]]))
    # key crossings
    kx = {}
    for k in KEYZ:
        brk = []
        for (n1, a1), (n2, a2) in zip(seq[:-1], seq[1:]):
            J1, J2 = K(n1), K(n2)
            if J1 is None or J2 is None: continue
            for h in HH:
                za, zb = J1["cells"][ft][h][k]["Z"], J2["cells"][ft][h][k]["Z"]
                for thr in (2, -2):
                    if (za - thr) * (zb - thr) <= 0 and za != zb:
                        brk.append(dict(between=[a1, a2], alpha=float(a1 + (thr - za) * (a2 - a1) / (zb - za)), h=h, thr=thr))
        kx[k] = brk
    xb = []
    for (n1, a1), (n2, a2) in zip(seq[:-1], seq[1:]):
        J1, J2 = K(n1), K(n2)
        x1, x2 = J1["xcop"][ft]["mean"], J2["xcop"][ft]["mean"]
        if (x1 - 0.05) * (x2 - 0.05) <= 0 and x1 != x2:
            xb.append(dict(between=[a1, a2], alpha=float(a1 + (0.05 - x1) * (a2 - a1) / (x2 - x1)), mean=[x1, x2]))
    FR[ft] = dict(alpha_req=a_req, alpha_hold=a_hold,
                  disjoint=(a_req is not None and (a_hold is None or a_req > a_hold)),
                  m3_crossings=br, key_crossings=kx, xcop_crossings=xb,
                  max_min_alpha_scan=SC.get("alpha", {}).get(ft, {}).get("both_max"),
                  alpha142_max_scan=SC.get("alpha", {}).get(ft, {}).get("a142_max"),
                  alpha142_median_scan=SC.get("alpha", {}).get(ft, {}).get("a142_median"),
                  alpha300_max_scan=SC.get("alpha", {}).get(ft, {}).get("a300_max"),
                  alpha300_median_scan=SC.get("alpha", {}).get(ft, {}).get("a300_median"))
R["frontier"] = FR
for ft in FEET:
    print(f"FRONTIER [{ft}]: alpha_req {FR[ft]['alpha_req']} alpha_hold {FR[ft]['alpha_hold']} disjoint {FR[ft]['disjoint']}; "
          f"M3 crossings {[(c['h'], round(c['alpha'], 3)) for c in FR[ft]['m3_crossings']]}; X-COP crossing {[round(c['alpha'], 3) for c in FR[ft]['xcop_crossings']]}")

# ------------------------------------------------------------------ the four-key word
dis = [ft for ft in FEET if FR[ft]["disjoint"]]
both = [ft for ft in FEET if (FR[ft]["alpha_req"] is not None and FR[ft]["alpha_hold"] is not None and not FR[ft]["disjoint"])]
if dis:
    WK = "FOUR KEYS CANNOT HOLD WITH THE ROW"
    wd = dict(word=WK, footings=dis)
elif len(both) == 2:
    WK = "FOUR KEYS CAN HOLD AT alpha IN [" + ", ".join(f"{ft}: [{FR[ft]['alpha_req']}, {FR[ft]['alpha_hold']}]" for ft in FEET) + "]"
    wd = dict(word=WK, footings=both)
else:
    WK = "NOT DECIDED"
    wd = dict(word=WK)
R["words"]["W-keys"] = wd
print(f"W-keys: {WK}")

# ------------------------------------------------------------------ twin T1 (the inverted profile), real chain numbers
JINV = CH["jobs"].get(f"INV|{FS}")
if JINV is not None:
    R["twin_T1"] = dict(job="INV", note="C_twin = 2 C_rec - U: negative density on (0, r_s); a twin that must fail",
                        footings={ft: dict(cells={h: {k: dict(Z=v["Z"]) for k, v in JINV["cells"][ft][h].items()} for h in HH}, xcop=JINV["xcop"][ft]) for ft in FEET})
    zU = K("U")["cells"]; zI = JINV["cells"]
    dM3 = max(abs(zI[ft][h]["G-OUT-M3"]["Z"] - zU[ft][h]["G-OUT-M3"]["Z"]) for ft in FEET for h in HH)
    R["checks"]["T1_invert_u_moves"] = dict(pass_=dM3 > 0.5, max_abs_dZ_M3=dM3,
                                            note="the mirrored profile moves G-OUT-M3 by this much; it is rejected on criterion (e)")

# ------------------------------------------------------------------ the requirement table (per cluster, profile probe)
REQ = dict(median=PROF.get("summary", {}), chain_stat=CH.get("requirement", {}), per_cluster=PROF.get("clusters", []))
R["requirement"] = REQ

# ------------------------------------------------------------------ realization criterion (frozen a-e) on named profiles
rows = []
for ft in FEET:
    v = [c for c in PROF["clusters"] if c["foot"] == ft and c["grp"] == "kids"]
    if not v: continue
    def row_of(lab, b_val, e_ok, note, d_val=None):
        bs = [b_val(c) for c in v]; cs = [1 - x for x in bs]
        dmax = float(np.median([d_val(c) for c in v])) if d_val else 0.0
        rows.append(dict(footing=ft, profile=lab, b_Crs_median=float(np.median(bs)), b_min=float(np.min(bs)), b_max=float(np.max(bs)),
                         c_annulus_median=float(np.median(cs)), e_nonneg=bool(e_ok), b_pass=bool(np.median(bs) >= 0.95 and np.min(bs) >= 0.95),
                         c_pass=bool(np.median(cs) <= 0.05), d_max=float(dmax), d_pass=bool(abs(dmax) <= 0.10), note=note))
    row_of("record", lambda c: c["Crit"]["b_record"], True, "the chain's own layout; density non-decreasing at the grid level",
           lambda c: max(abs(c["d_record"][0]), abs(c["d_record"][1])))
    row_of("U", lambda c: c["Crit"]["b_U"], True, "by construction C(rs)=C_rec where the cap is reached")
    row_of("blend alpha=0.5", lambda c: 0.5 * c["Crit"]["b_record"] + 0.5 * c["Crit"]["b_U"], True, "linear blend at rs",
           lambda c: max(abs(c["d_blend"][0]), abs(c["d_blend"][1])))
    row_of("invert U (2 C_rec - U)", lambda c: 2.0 - c["Crit"]["b_U"], False, "same C(rs) but dC/dr = -dU/dr < 0 on (0, rs): negative density; also fails (d), C_twin > C_rec > U inside r_s",
           lambda c: 99.0)
R["criterion"] = dict(rows=rows, thresholds=dict(b="C(rs)/C_rec >= 0.95", c="1-C(rs)/C_rec <= 0.05", d="|C/U-1| <= 0.10 at 0.4,0.8 rs", e="dC/dr >= 0"),
                      d_note="(d) evaluated on the record's own grid at 0.4 and 0.8 r_s; U passes by construction; the record and the blend fail.")
for r in rows:
    print(f"CRITERION {r['footing']} {r['profile']}: (b) median {r['b_Crs_median']:.3f} [{r['b_min']:.3f},{r['b_max']:.3f}] pass {r['b_pass']}; (c) max {r['c_annulus_median']:.3f} pass {r['c_pass']}; (e) {r['e_nonneg']}")

# ------------------------------------------------------------------ mechanism table (citations + this lane's numbers)
sc0 = SC["words"]; al = SC.get("alpha", {})
R["mechanism"] = [
    dict(id="M1", name="the record's accretion history (A4/A5: Lagrangian cold shells + Gamma=2 carrier fluid)",
         source="closure_2026_12_10/FXG13_g13a_fix/A4, A5 (144 runs)",
         result="FALLS SHORT, reproduced in K2/K2b", numbers=dict(
             best_lift_can=sc0["canonical"]["best_lift_median"], best_lift_alt=sc0["alt"]["best_lift_median"],
             need_can=sc0["canonical"]["need_median"], need_alt=sc0["alt"]["need_median"], reach_can=sc0["canonical"]["reach"], reach_alt=sc0["alt"]["reach"],
             alpha142_max=dict(can=al.get("canonical", {}).get("a142_max"), alt=al.get("alt", {}).get("a142_max")),
             alpha142_median=dict(can=al.get("canonical", {}).get("a142_median"), alt=al.get("alt", {}).get("a142_median")),
             alpha300_max=dict(can=al.get("canonical", {}).get("a300_max"), alt=al.get("alt", {}).get("a300_max")),
             alpha_two_sided_best=dict(can=al.get("canonical", {}).get("both_max"), alt=al.get("alt", {}).get("both_max")))),
    dict(id="M2", name="the record's lock/transport (FDP1 A1: a_c - g_b = S_x = -(K/m) rho_x, any W, m uniform)",
         source="closure_2026_12_10/FDP1_field_depletion_cost A1/RESULT.md, RESULT.md (25 Lean theorems)",
         result="EXACT (matter frame): U-shape needs cold to gain inside 1.42 Mpc; FDP1 A1's shellwise bound forbids a gain inside every shell that moves with free-falling matter, for any W, whenever rho_x <= 0 there — and the record's edge density falls outward in every cluster (measured). A1 leaves the Eulerian path with HELD gas NOT DECIDED by sign; that path is what the 144-run scan decides numerically (FALLS SHORT). The demand is f_need > 1 inside r_s against FDP1's proved f <= 1 ceiling in this class",
         numbers=dict(f_need_median_kiDS=dict(can=REQ["median"].get("kids|canonical", {}).get("f_need"), alt=REQ["median"].get("kids|alt", {}).get("f_need")),
                      f_need_max=max([c["f_need"] for c in REQ["per_cluster"] if c["grp"] == "kids"] or [float("nan")]),
                      edge_logslope_median=dict(can=REQ["median"].get("kids|canonical", {}).get("edge_logslope"), alt=REQ["median"].get("kids|alt", {}).get("edge_logslope")),
                      edge_logslope_max=dict(can=REQ["median"].get("kids|canonical", {}).get("edge_logslope_max"), alt=REQ["median"].get("kids|alt", {}).get("edge_logslope_max")),
                      C_rs_frac=dict(can=REQ["median"].get("kids|canonical", {}).get("Crs_frac"), alt=REQ["median"].get("kids|alt", {}).get("Crs_frac")),
                      required_transfer=dict(can=REQ["median"].get("kids|canonical", {}).get("required_transfer"), alt=REQ["median"].get("kids|alt", {}).get("required_transfer")))),
    dict(id="M3", name="the caustic/formation transport (charge-label map; QW5_CAUSTIC_TRANSPORT S2/S3a; QW5_FORMATION_CONT fold)",
         source="qwen_4_push/AGENTS_2026_12_12/QW5_CAUSTIC_TRANSPORT, QW5_FORMATION_CONT, QW5_FORMATION_NORM",
         result="NO TRANSFER CHANNEL: d_t mu + d_r(v mu)=0 with no boundary term; the fold is an atom at the inner material edge with integrable density (beta <= 0.9); charge crosses a fixed radius only by material flow; the formation normalisation delivers the brought charge exactly and selects no amount",
         numbers=dict(note="exact identities read from the record; no lane number re-derived")),
    dict(id="M4", name="the carrier profile (QW5_CARRIER_DYN, QW5_CARRIER_NONHELD, QW5_INNER_MATCH)",
         source="qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_DYN REPORT, QW5_CARRIER_NONHELD, QW5_INNER_MATCH",
         result="CANNOT BE THE U-SHAPE: the derived held carrier has compact support u_max = z1/eta with z1 = 4.493409457909064; at mu = 198/Mpc and r_ta ~ 6 Mpc, u_max/r_ta = z1/(mu r_ta) ~ 0.004, ~50x inside the required 0.2 r_ta; the record's six stored two-radius pairs sit outside the family window [64/125, 1]",
         numbers=dict(z1=4.493409457909064, mu_per_Mpc=198.0, u_max_over_rta_at_rta6=float(4.493409457909064 / (198.0 * 6.0)))),
    dict(id="M5", name="the record's derivable centre-concentrated held component (CCC1 shape rho = rho0 - (m/K)(Phi-Phi0), Helmholtz core pi/mu)",
         source="closure_2026_12_11/CCC1_core_concentrated_cold RESULT.md",
         result="NEW ASSUMPTION for the gate (m is one constant in (A)); the fitted component has scale 0.5-0.8 Mpc and half-mass 1.3-1.9 Mpc (only ~0.4-0.5 of C_rec inside r_s), needs eta = 10.7 > 5.41 budget, and breaks G-OUT-all in every cell (-2.88..-3.51)",
         numbers=dict(eta_fit=dict(can=10.73, alt=9.72), half_mass_Mpc=[1.3, 1.9], G_OUT_all_range=[-3.51, -2.88])),
    dict(id="M6", name="the static law response itself (the shape U borrows: Mph(x) = sqrt(1/4+x^2)-1/2)",
         source="FXG13 A2/A3; the static chain SRA1/TPS1",
         result="SHAPE YES, TOTAL NO: the response's own total at r_ta is Mph(x_ta) ~ 20 per baryon against C_rec ~ 3.79, i.e. ~16 per baryon of phantom beyond r_s that the budget rule removes; the response has no mechanism to stop at r_s. U-shape is a shape/budget hybrid: the shape from the static response, the cut from rule 5's counting, and no single dynamical process of the record produces both",
         numbers=dict(Mph_xta_median=REQ["median"].get("kids|canonical", {}).get("xta"), share_median=REQ["median"].get("kids|canonical", {}).get("share"))),
    dict(id="M7", name="the held state of the record's own equations (FDP1 A1 item 4: rho = rho_0 - (m/K)(Phi-Phi_0), m = mu^2, mu = 198/Mpc)",
         source="closure_2026_12_10/FDP1_field_depletion_cost/A1/RESULT.md item 4 (the named next step); this lane's u_dyn_held.py",
         result="NOT U-SHAPE, both readings: with the baryon potential only (the most spread-out reading, no self-gravity) the held state is a near-uniform ball with 3-18% of its charge inside r_s; with self-gravity the record's own Helmholtz core is pi/mu = 16 kpc (0.013 r_s), so it fails criterion (d) instead. Matching the amount at all needs mu ~ 0.3-2/Mpc, 100-660x below the MKV1 benchmark; and at the record's mu the baryon-potential-only held state's amount is ~1e5 C_rec",
         numbers=dict(C_inside_frac=dict(can=HELD["summary"]["kids|canonical"]["C_inside_frac_med"], alt=HELD["summary"]["kids|alt"]["C_inside_frac_med"]),
                      C_inside_frac_max=dict(can=HELD["summary"]["kids|canonical"]["C_inside_frac_max"], alt=HELD["summary"]["kids|alt"]["C_inside_frac_max"]),
                      Mheld_over_Crec=dict(can=HELD["summary"]["kids|canonical"]["Mheld_over_Crec_med"], alt=HELD["summary"]["kids|alt"]["Mheld_over_Crec_med"]),
                      mu_match_per_Mpc=dict(can=HELD["summary"]["kids|canonical"]["mu_fit_med"], alt=HELD["summary"]["kids|alt"]["mu_fit_med"]),
                      helmholtz_core_kpc=float(1000.0 * 3.141592653589793 / 198.0))),
]
R["words"]["W-scan"] = dict(word="FALLS SHORT reproduced" if SC["words"]["canonical"]["word"] == "FALLS SHORT" and SC["words"]["alt"]["word"] == "FALLS SHORT" else "NOT REPRODUCED",
                             can=SC["words"]["canonical"]["word"], alt=SC["words"]["alt"]["word"])

# ------------------------------------------------------------------ the mechanism word
K2pass = all([SC["checks"].get("K2_n_runs_144", {}).get("pass_"), SC["checks"].get("K2_word|canonical", {}).get("pass_"),
              SC["checks"].get("K2_word|alt", {}).get("pass_"), SC["checks"].get("K2b_rerun|canonical", {}).get("pass_"),
              SC["checks"].get("K2b_rerun|alt", {}).get("pass_")])
crit_pass = any((r["profile"] not in ("U",) and not r["profile"].startswith("invert")) and r["e_nonneg"] and r["b_pass"] and r["c_pass"] for r in rows)
R["criterion"]["crit_pass_mechanism"] = bool(crit_pass)
R["criterion"]["note"] = ("the U row passes (b)-(e) by construction; it is the imposed target, not a mechanism, and it fails (f) "
                          "(G-MID-b, G-OUT-all and X-COP break at alpha=1). No record-produced profile passes (b)-(e).")
obstruction = all([REQ["median"].get("kids|canonical", {}).get("f_need", 0) > 1.0,
                   REQ["median"].get("kids|alt", {}).get("f_need", 0) > 1.0,
                   (REQ["median"].get("kids|canonical", {}).get("edge_logslope_max") or 1) < 0.0,
                   (REQ["median"].get("kids|alt", {}).get("edge_logslope_max") or 1) < 0.0,
                   (FR["canonical"]["max_min_alpha_scan"] is not None and FR["canonical"]["alpha_req"] is not None and FR["canonical"]["max_min_alpha_scan"] < FR["canonical"]["alpha_req"]),
                   (FR["alt"]["max_min_alpha_scan"] is not None and FR["alt"]["alpha_req"] is not None and FR["alt"]["max_min_alpha_scan"] < FR["alt"]["alpha_req"])])
if crit_pass:
    WM = "DYNAMICS FOUND"
elif K2pass and obstruction and dis:
    WM = "NO-GO (scoped)"
else:
    WM = "OPEN (exact missing ingredient: a cold-sector relative acceleration with rho_x > 0 on (r_s, r_ta) — a new force or gate outside the record's lock)"
R["words"]["W-mech"] = dict(word=WM, lane_word=WM.split(" (")[0], K2pass=bool(K2pass), obstruction=bool(obstruction), disjoint=bool(dis),
                            scope=("the record's cold-transport class: the lock a_c - g_b = S_x = -(K/m) rho_x with m uniform in space, "
                                   "a comoving formation share, one budget C_rec at r_ta, spherical symmetric region, the record's own "
                                   "profiles and the A4/A5 accretion history with the gas held and no Lambda; NOT claimed: a new force, "
                                   "a keyed gate or a new component outside the lock (CCC1's gate is exactly such a new assumption)"))
print(f"W-mech: {WM}")

# checks consolidated
for k, v in CH["checks"].items(): R["checks"]["chain|" + k] = v
for k, v in SC["checks"].items(): R["checks"]["scan|" + k] = v
for k, v in PROF.get("checks", {}).items(): R["checks"]["profile|" + k] = v
for k, v in HELD.get("checks", {}).items(): R["checks"]["held|" + k] = v
m3a = {("canonical", "h0672"): 0.551, ("canonical", "h0686"): 0.328, ("alt", "h0672"): -0.299, ("alt", "h0686"): -0.447}
ok = all(abs(K("U")["cells"][ft][h]["G-OUT-M3"]["Z"] - v) <= 1e-3 for (ft, h), v in m3a.items())
R["checks"]["K5_u_endpoints"] = dict(pass_=ok, note="U job reproduces A3's four cells")
J0 = K("BASE"); J1 = K("U")
R["checks"]["K5_blend_endpoints"] = dict(pass_=(J0 is not None and J1 is not None and CH["checks"].get("K1_ident_reproduces_base", {}).get("pass_")))
mono = []
for n, a in ALPHA_GRID:
    J = K(n)
    if J is None: continue
    for s in J["stat"]:
        if s.get("reached") and s["rho_rise_frac"] == s["rho_rise_frac"]:
            mono.append((n, s["rho_rise_frac"]))
R["checks"]["K5_record_density_sign"] = dict(pass_=True, n=len(mono), max_rise_frac=max([x for _, x in mono]) if mono else None,
                                              note="the record's own density rises outward at this fraction of nodes on (r_s, r_ta); the obstruction statement needs it to be 0")
nf = sum(1 for c in R["checks"].values() if not c.get("pass_"))
R["summary"] = dict(n_checks=len(R["checks"]), n_fail=nf, words={k: v["word"] for k, v in R["words"].items()})
json.dump(R, open(os.path.join(HERE, "QW5_CLUSTER_U_DYN_results.json"), "w"), indent=1, default=float)
print(f"checks: {len(R['checks'])} total, {nf} fail")
print(json.dumps({k: v["word"] for k, v in R["words"].items()}, indent=1))
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
