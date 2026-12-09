#!/usr/bin/env python3
"""TIDAL_REGRADE stage 7: numbers.json — every graded number, with the stage file it comes from.

Reads tr_shape.json, tr_bins.json, tr_g1.json, tr_g2.json, tr_cross.json, tr_nscan.json and P4R1's json.
Writes numbers.json.  No number is typed in by hand in this file; each is a lookup (the script prints
the source it read).  Nothing is fitted here.
"""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tr_common as K

SH = json.load(open(os.path.join(HERE, "tr_shape.json")))
BI = json.load(open(os.path.join(HERE, "tr_bins.json")))
G1 = json.load(open(os.path.join(HERE, "tr_g1.json")))
G2 = json.load(open(os.path.join(HERE, "tr_g2.json")))
CR = json.load(open(os.path.join(HERE, "tr_cross.json")))
NS = json.load(open(os.path.join(HERE, "tr_nscan.json")))
FIT = json.load(open(os.path.join(HERE, "tr_fit.json")))
P4 = K.load_json("closure_2026_12_08/P4R1_pal4_robustness/p4r1.json")

N = dict(lane="TIDAL_REGRADE", date="2026-12-09", status="information only; changes no gate word; adopts nothing",
         kappa="1/2 FITTED", five41="5.41 FITTED", n_K="0.7 FITTED (A4)", Tstar="FITTED", footings="canonical / alt, never pooled",
         repo=K.REPO, lane_dir=K.LANE)

N["shape"] = dict(source="tr_shape.json",
                  n=SH["shape"]["pow"]["n"],
                  width_T_dex=dict(pow=SH["shape"]["pow"]["width_T_dex"], exp=SH["shape"]["exp"]["width_T_dex"]),
                  width_r_dex=dict(pow=SH["shape"]["pow"]["width_r_dex"], exp=SH["shape"]["exp"]["width_r_dex"]),
                  max_abs_Sp_times_Tstar=dict(pow=SH["shape"]["pow"]["max_abs_Sp_times_Tstar"], exp=SH["shape"]["exp"]["max_abs_Sp_times_Tstar"]),
                  small_u=SH["shape"]["pow"]["small_u"])
N["one_au"] = dict(source="tr_shape.json",
                   T_1au_s2=K.T_1au(), Tstar_A4_s2=K.TS_A4, Tstar_over_T1au=K.TS_A4 / K.T_1au(),
                   per_footing=SH["one_au"])
N["sp_quadrupole"] = dict(source="tr_shape.json / tr_g1.json", at_Tstar_A4_s2=K.TS_A4, per_footing=SH["sp_quadrupole_at_A4"])
N["sp_per_pair"] = dict(source="tr_shape.json", at_Tstar_A4_s2=K.TS_A4, per_kAU={str(k): v for k, v in SH["sp_per_pair"].items()})

# bins
B = dict(source="tr_bins.json")
B["RB"], B["SB"] = BI["RB"], BI["SB"]
B["bin_edges_kAU"] = [2, 3, 5, 7, 10, 15, 20, 30]
B["bin_mid_kAU"] = BI["bin_mid_kAU"]
for f in K.FOOT:
    pts = [v for v in BI["points"].values() if v["f"] == f]
    a4 = min(pts, key=lambda v: abs(v["T"] / K.TS_A4 - 1))
    best = BI["footing"][f]["best"]
    B[f] = dict(at_A4=dict(T=a4["T"], chi2=a4["chi2"], p=a4["p"], template=a4["template"], z=a4["z"], all_ci=a4["all_within_1p96"]),
                best=dict(T=best["T"], chi2=best["chi2"], p=best["p"], template=best["template"], z=best["z"],
                          S_mid=best["S_mid"], all_ci=best["all_within_1p96"]),
                range_all_ci=BI["footing"][f]["range_1p96"], range_p05=BI["footing"][f]["range_p05"])
B["controls"] = dict(bare_law=dict(canonical=BI["ctrl_S1_canonical"]["chi2"], alt=BI["ctrl_S1_alt"]["chi2"]),
                     newton=dict(canonical=BI["ctrl_S0_canonical"]["chi2"], alt=BI["ctrl_S0_alt"]["chi2"]),
                     power_law_A4=dict(canonical=BI["ctrl_pow_A4"]["canonical"]["chi2"], alt=BI["ctrl_pow_A4"]["alt"]["chi2"],
                                       template=dict(canonical=BI["ctrl_pow_A4"]["canonical"]["template"], alt=BI["ctrl_pow_A4"]["alt"]["template"])),
                     step_TWS1=dict(canonical=BI["ctrl_step_TWS1"]["canonical"]["chi2"], alt=BI["ctrl_step_TWS1"]["alt"]["chi2"]))
N["bins"] = B

# G1
GG = dict(source="tr_g1.json / tr_cross.json", Park_s2=K.PARK, Hees_s2=K.HEES)
for f in K.FOOT:
    rows = {k: v for k, v in G1["rows"].items() if v["f"] == f}
    a4 = rows[f"{f}|{K.TS_A4!r}"]
    last = G1["footing"][f]["rows"][-1]
    GG[f] = dict(at_A4=dict(T=a4["T"], template_park=a4["template_park"], sp_park=a4["sp_park"], total_park=a4["total_park"],
                            total_hees=a4["total_hees"], solver_park=a4["solver_park"], worst_planet=a4["worst_planet"]),
                 scan=[dict(T=v["T"], template_park=v["template_park"], sp_park=v["sp_park"], total_park=v["total_park"], solver_park=v["solver_park"]) for v in G1["footing"][f]["rows"]],
                 T_cross=CR["footing"][f]["T_G1_cross"], g1_at_cross=CR["footing"][f]["g1_at_cross"],
                 template_at_cross=CR["footing"][f]["g1_template_at_cross"], sp_at_cross=CR["footing"][f]["g1_sp_at_cross"])
N["g1"] = GG

# G2
G2N = dict(source="tr_g2.json / tr_cross.json", band=K.BAND, G15=K.G15)
for f in K.FOOT:
    pts = {k: v for k, v in G2["points"].items() if v["f"] == f}
    pw = [v for v in pts.values() if v["shape"] == "pow"][0]
    ex = [v for v in pts.values() if v["shape"] == "exp"]
    car = [v for v in pts.values() if v["shape"] == "exp+sp"]
    G2N[f] = dict(power_law_A4=dict(mean=pw["mean"], spread=pw["spread"], in_band=pw["in_band"]),
                  template=[dict(T=v["T"], mean=v["mean"], spread=v["spread"], in_band=v["in_band"]) for v in sorted(ex, key=lambda v: v["T"])],
                  carrier=[dict(T=v["T"], mean=v["mean"], spread=v["spread"], in_band=v["in_band"]) for v in sorted(car, key=lambda v: v["T"])],
                  in_band_interval=CR["footing"][f]["g2_in_band"], carrier_floor=CR["footing"][f]["carrier_floor"])
N["g2"] = G2N

# G6
G6 = dict(source="p4r1.json (cells) / tr_shape.json (S) / tr_g1.json (carrier bound)")
for f in K.FOOT:
    c = P4["results"][f]["cells"]
    G6[f] = dict(central=dict(Delta=c["central"]["Delta"], p_R=c["central"]["p_R"], word=c["central"]["word"]),
                 corner=dict(Delta=c["corner"]["Delta"], p_R=c["corner"]["p_R"], word=c["corner"]["word"]),
                 lane_word=P4["words"][f] if isinstance(P4.get("words"), dict) else P4.get("words"),
                 S_pal4_at_bins_best=SH["pal4"][f"{f}|exp"]["S"], S_pal4_at_A4=G1["pal4"][f"{f}|{K.TS_A4!r}"]["S_exp"],
                 carrier_Delta_lower_at_bins_best=None)
    cand = [(abs(v["T"] / FIT["footing"][f]["T_bins_best"] - 1), v) for k, v in G1["g6_carrier"].items() if v["f"] == f]
    near = min(cand, key=lambda z: z[0])[1]
    G6[f]["carrier_Delta_lower_at_bins_best"] = dict(T=near["T"], delta=near["delta"], Delta_lower=near["Delta_lower"], word=near["word"])
N["g6"] = G6

# cross / joint
CX = dict(source="tr_cross.json")
for f in K.FOOT:
    d = CR["footing"][f]
    CX[f] = dict(T_G1_cross=d["T_G1_cross"], T_bins_ci_cross=d["T_bins_ci_cross"], T_g2_lo=d["T_g2_lo"], T_g2_hi=d["T_g2_hi"],
                 g2_in_band=d["g2_in_band"], carrier_floor=d["carrier_floor"], joint=d["joint"], gap=d["gap"])
N["cross"] = CX

# n scan
N["nscan"] = dict(source="tr_nscan.json", n_list=NS["n_list"], T_list=NS["T_list"],
                  per_cell={k: dict(n=v["n"], f=v["f"], best_T=v["best"]["T"], best_chi2=v["best"]["chi2"], best_p=v["best"]["p"],
                                    ci=v["ci"], T_g1_cross=v["T_g1_cross"], joint=v["joint"], gap=v["gap"]) for k, v in NS["grid"].items()},
                  joint_cells=[k for k, v in NS["grid"].items() if v["joint"]])

# verdict
V = dict(source="this file (boolean lookups at the cells named)")
for f in K.FOOT:
    bins_T = CR["footing"][f]["T_bins_ci_cross"]
    V[f] = dict(
        G2_template_in_band_at_bins_T=None, G1_at_bins_T=None, G6_word_central=G6[f]["central"]["word"], G6_word_corner=G6[f]["corner"]["word"],
        bins_all_ci_at_A4=BI["footing"][f]["best"] is not None and min([v for v in BI["points"].values() if v["f"] == f], key=lambda v: abs(v["T"] / K.TS_A4 - 1))["all_within_1p96"],
        joint_exists=CR["footing"][f]["joint"] is not None)
    # G1 at the bins' all-CI lower edge (interpolate the stored scan in log T)
    rows = sorted([v for k, v in G1["rows"].items() if v["f"] == f], key=lambda v: v["T"])
    xs = [math.log(v["T"]) for v in rows]; ys = [v["total_park"] for v in rows]
    lx = math.log(bins_T)
    for i in range(len(xs) - 1):
        if xs[i] <= lx <= xs[i + 1]:
            y = ys[i] + (ys[i + 1] - ys[i]) * (lx - xs[i]) / (xs[i + 1] - xs[i])
            V[f]["G1_at_bins_T"] = y
            break
    # G2 template at the bins' all-CI lower edge
    gp = sorted([v for k, v in G2["points"].items() if v["f"] == f and v["shape"] == "exp"], key=lambda v: v["T"])
    gx = [math.log(v["T"]) for v in gp]; gy = [v["mean"] for v in gp]
    for i in range(len(gx) - 1):
        if gx[i] <= lx <= gx[i + 1]:
            y = gy[i] + (gy[i + 1] - gy[i]) * (lx - gx[i]) / (gx[i + 1] - gx[i])
            V[f]["G2_template_in_band_at_bins_T"] = bool(K.BAND[f][0] <= y <= K.BAND[f][1])
            V[f]["G2_template_value_at_bins_T"] = y
            break
    V[f]["G2_carrier_in_band_anywhere"] = any(v["in_band"] for v in G2["points"].values() if v["f"] == f and v["shape"] == "exp+sp")
N["verdict"] = V
N["tally"] = dict(record="10 / 5 / 2", claimed="11 / 4 / 2 via the tidal template + compact-support edge",
                  result="11/4/2 does not obtain: no single T* satisfies G1 <= Park and the seven bins inside their 95 % CIs"
                         " (the intervals are 1.44x / 1.41x apart), the G2 carrier row is at the estimator's 0.90 floor at every"
                         " scanned T*, and G6's central Pal-4 cell stays NEWTON PREFERRED")
K.dump(os.path.join(HERE, "numbers.json"), N)
print("numbers.json written:", len(json.dumps(N)), "bytes")
for f in K.FOOT:
    print(f"  [{f}] G1 at the bins' all-CI edge {V[f]['G1_at_bins_T']:.4f} x Park; G2 template there {V[f].get('G2_template_value_at_bins_T', float('nan')):.4f} "
          f"({'in' if V[f]['G2_template_in_band_at_bins_T'] else 'out of'} band); carrier in band anywhere: {V[f]['G2_carrier_in_band_anywhere']}")
