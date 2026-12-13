#!/usr/bin/env python3
"""QW7_TWOFLUID_BOGOLIUBOV · R1 assembler (FROZEN_CRITERIA.md sections 2 R1, 3, 4, 5 T2/C1/C2).
Reads the job captures written by r1_chain.py (R1/_scratch/jobs/*.json) and writes R1/R1_results.json and
R1/r1_results.out.  No record number is computed here; every number is a stored measurement of a capture.
    python3 -I -B r1_results.py
Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import glob, json, os, sys
import numpy as np
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); R1D = os.path.dirname(HERE); JD = os.path.join(R1D, "_scratch", "jobs")
FEET = ("canonical", "alt"); HH = ("h0672", "h0686"); KEYZ = ("G-MID-b", "G-OUT-all", "G-MID-T1")
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
VC_GRID = list(range(250, 381))
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); OUT.append(s); print(s, flush=True)
J = {}
for fp in sorted(glob.glob(os.path.join(JD, "*_0.034.json"))):
    d = json.load(open(fp)); J[d["name"]] = d
P(f"R1 assembler: jobs found {sorted(J)}")
R = dict(lane="QW7_TWOFLUID_BOGOLIUBOV", regime="R1 (G13a cluster shear)", criteria_file="FROZEN_CRITERIA.md",
         fs="0.034", gas="+0.005", a0=A0, jobs={}, checks={}, notes=[])
def chk(name, ok, **kw):
    R["checks"][name] = dict(pass_=bool(ok), **kw); P(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {json.dumps(kw)}")

def grade(job, ft):
    c = J[job]["cells"][ft]; x = J[job]["xcop"][ft]
    keys = {k: [c[h][k]["Z"] for h in HH] for k in KEYZ}
    ok_z = all(abs(z) <= 2 for k in KEYZ for z in keys[k]); ok_x = abs(x["mean"]) <= 0.05 and x["rms"] <= 0.10
    m3 = [c[h]["G-OUT-M3"]["Z"] for h in HH]; ok_m3 = all(abs(z) <= 2 for z in m3)
    T = max([abs(z) for k in KEYZ for z in keys[k]] + [abs(x["mean"]) / 0.05, x["rms"] / 0.10])
    # R1 = the G13a row (G-OUT-M3, |Z| <= 2 in both h) AND the four keys; T is the frozen statistic (four keys + X-COP)
    return dict(keys=keys, xcop=x, M3=m3, row_M3_pass=ok_m3, four_keys_pass=bool(ok_z and ok_x), T_incl_M3=max(T, max(abs(z) for z in m3)),
                all15={h: {k: v["Z"] for k, v in c[h].items()} for h in HH},
                over2={h: sorted(k for k, v in c[h].items() if abs(v["Z"]) > 2) for h in HH},
                keys_z_pass=ok_z, xcop_pass=ok_x, passes=bool(ok_m3 and ok_z and ok_x), T_part=T)
def maxdz(a, b):
    return max(abs(J[a]["cells"][ft][h][k]["Z"] - J[b]["cells"][ft][h][k]["Z"]) for ft in FEET for h in HH for k in J[a]["cells"][ft][h])
def maxdx(a, b):
    return max(abs(J[a]["xcop"][ft][q] - J[b]["xcop"][ft][q]) for ft in FEET for q in ("mean", "rms"))

for n in J:
    R["jobs"][n] = dict(cfg=J[n]["cfg"], seconds=J[n].get("seconds"), footings={ft: grade(n, ft) for ft in FEET})
    for ft in FEET:
        g = R["jobs"][n]["footings"][ft]
        P(f"[{n}] {ft}: R1 {'PASS' if g['passes'] else 'FAIL'} (G-OUT-M3 row {'pass' if g['row_M3_pass'] else 'FAIL'}, four keys {'pass' if g['four_keys_pass'] else 'FAIL'}); " + "; ".join(f"{k} {g['keys'][k][0]:+.4f}/{g['keys'][k][1]:+.4f}" for k in KEYZ)
          + f"; X-COP {g['xcop']['mean']:+.5f}/{g['xcop']['rms']:.5f}; G-OUT-M3 {g['M3'][0]:+.6f}/{g['M3'][1]:+.6f}; over 2: {g['over2']}")

# ---------------- C1: base reproduction
if "BASE" in J:
    B = J["BASE"]
    for h, ref in (("h0672", 4.408134), ("h0686", 4.073681)):
        z = B["cells"]["canonical"][h]["G-OUT-M3"]["Z"]; chk(f"C1_base_M3|canonical|{h}", abs(z - ref) <= 1e-6, Z=z, ref=ref)
    for ft in FEET:
        x = B["xcop"][ft]; chk(f"C1_base_xcop|{ft}", abs(x["mean"] - 0.0129) <= 1e-4 and abs(x["rms"] - 0.0750) <= 1e-4, mean=x["mean"], rms=x["rms"], ref=[0.0129, 0.0750])
# ---------------- C2: f = 0 wrapper identity
if "BASE" in J and "F0" in J:
    d = maxdz("F0", "BASE"); dx = maxdx("F0", "BASE"); chk("C2_f0_identity", d == 0.0 and dx == 0.0, max_abs_dZ=d, max_abs_dXCOP=dx, n_keys=15)
    fv = [s["f"] for s in J["F0"]["stat"]]; chk("C2_f0_every_call_f_zero", len(fv) > 0 and max(fv) == 0.0, n_calls=len(fv))
# ---------------- T2: f = 0 everywhere must FAIL R1
if "F0" in J:
    t2 = {ft: grade("F0", ft) for ft in FEET}
    fails = all(not t2[ft]["passes"] for ft in FEET)
    chk("T2_vc_inf_fails_R1", fails, R1_pass={ft: t2[ft]["passes"] for ft in FEET}, M3={ft: t2[ft]["M3"] for ft in FEET},
        note="twin T2 = the base layout; it fails on G-OUT-M3 (the G13a row) while the four keys hold")

# ---------------- v_vir and f per cluster (from the F1 capture; v_vir does not depend on the job)
src = J.get("F1") or next((J[n] for n in J if n.startswith("VC")), None)
if src is not None:
    st = src["stat"]; R["n_wrapper_calls"] = len(st)
    VV = {}
    for ft in FEET:
        for grp, sel in (("KiDS", lambda s: not s["xcop"]), ("X-COP", lambda s: s["xcop"])):
            v = np.array([s["vvir_kms"] for s in st if s["foot"] == ft and sel(s)]); vl = np.array([s["vvir_last_kms"] for s in st if s["foot"] == ft and sel(s)])
            if v.size == 0: continue
            VV[f"{grp}|{ft}"] = dict(n=int(v.size), vvir_min=float(v.min()), vvir_p16=float(np.percentile(v, 16)), vvir_median=float(np.median(v)),
                                     vvir_max=float(v.max()), vvir_lastgrid_min=float(vl.min()),
                                     f_at_250=[float(min(1, (v.min() / 250) ** 3)), 1.0], f_at_380=[float(min(1, (v.min() / 380) ** 3)), 1.0],
                                     n_below_380=int((v < 380).sum()), n_below_250=int((v < 250).sum()))
            P(f"v_vir {grp} [{ft}] n {v.size}: min {v.min():.2f} p16 {np.percentile(v, 16):.2f} median {np.median(v):.2f} max {v.max():.2f} km/s "
              f"(M_b at last grid point instead: min {vl.min():.2f}); below 380: {(v < 380).sum()}, below 250: {(v < 250).sum()}; "
              f"f_norm range at v_c 250 [{min(1, (v.min() / 250) ** 3):.6f}, 1], at v_c 380 [{min(1, (v.min() / 380) ** 3):.6f}, 1]")
    R["vvir"] = VV
    vmin = min(s["vvir_kms"] for s in st)
    R["vvir_global_min_kms"] = vmin
    R["f_equals_1_everywhere_for_whole_grid"] = bool(vmin >= 380.0)
    P(f"global min v_vir over every wrapper call (both footings, both h, KiDS + X-COP): {vmin:.3f} km/s -> f = 1 for every cluster at every v_c in [250, 380]: {vmin >= 380.0}")

    # ------------- section 4 amount band (fraction of M_d,tot) at fixed radii, per footing, KiDS medians
    BR = (0.2, 0.5, 1.0, 2.0, 3.0); AB = {}
    for ft in FEET:
        for grp, sel in (("KiDS", lambda s: not s["xcop"]), ("X-COP", lambda s: s["xcop"])):
            v = [s for s in st if s["foot"] == ft and sel(s) and s.get("band_sf")]
            if not v: continue
            sf = np.array([s["band_sf"] for s in v]); qp = np.array([s["band_qp"] for s in v])
            lo = np.minimum(sf, qp); hi = np.maximum(sf, qp)
            AB[f"{grp}|{ft}"] = {f"{r}Mpc": dict(sf_median=float(np.median(sf[:, j])), qp_median=float(np.median(qp[:, j])),
                                                band_lo_median=float(np.median(lo[:, j])), band_hi_median=float(np.median(hi[:, j])),
                                                frac_qp_below_sf=float(np.mean(qp[:, j] < sf[:, j]))) for j, r in enumerate(BR)}
            P(f"amount band M_dark(<r)/M_d,tot {grp} [{ft}] (medians): " + "; ".join(
                f"{r} Mpc [{AB[f'{grp}|{ft}'][f'{r}Mpc']['band_lo_median']:.3f}, {AB[f'{grp}|{ft}'][f'{r}Mpc']['band_hi_median']:.3f}] "
                f"(f=0 {AB[f'{grp}|{ft}'][f'{r}Mpc']['sf_median']:.3f}, f=1 {AB[f'{grp}|{ft}'][f'{r}Mpc']['qp_median']:.3f}, f=1 below f=0 in {AB[f'{grp}|{ft}'][f'{r}Mpc']['frac_qp_below_sf']:.2f})" for r in BR))
    R["amount_band"] = AB
    # band at the U-shape radius r_s (QW5_CLUSTER_U_DYN definition: x_s = sqrt((c + 1/2)^2 - 1/4), c = M_d,tot/M_b,t,
    # r_M = sqrt(G M_b,t / a0)); the U-shape cells (which pass G-OUT-M3) need C(<r_s)/C_rec = 1 there.  f = 1 gives r_s/r_ta;
    # the record's own f = 0 value at r_s is QW5's committed median 0.485 (canonical) / 0.460 (alt), quoted not recomputed.
    G_, MS_, MPC_ = 6.67430e-11, 1.98847e30, 3.0857e22
    RS = {}
    for ft in FEET:
        v = [s for s in st if s["foot"] == ft and not s["xcop"]]
        q = []
        for s in v:
            Mbt = s["Mb_last_msun"] * MS_; rM = (G_ * Mbt / A0[ft]) ** 0.5; xta = s["rta_mpc"] * MPC_ / rM
            c = s["MT_msun"] / s["Mb_last_msun"]; xs = ((c + 0.5) ** 2 - 0.25) ** 0.5
            if xs < xta: q.append(xs / xta)
        q = np.array(q)
        RS[ft] = dict(n_reached=int(q.size), f1_frac_at_rs_median=float(np.median(q)), f1_frac_at_rs_max=float(q.max()),
                      f0_frac_at_rs_median_QW5=(0.485 if ft == "canonical" else 0.460), U_shape_needs=1.0)
        P(f"amount band at the U-shape radius r_s, KiDS [{ft}] (n {q.size}): M_dark(<r_s)/M_d,tot in [f=1 {np.median(q):.3f} (max {q.max():.3f}), "
          f"f=0 {RS[ft]['f0_frac_at_rs_median_QW5']} (QW5 committed median)]; the U-shape layout needs 1.0 -> outside the band; "
          f"f > 0 moves charge OUTWARD, away from what G-OUT-M3 needs")
    R["amount_band_at_rs"] = RS

# ---------------- spot checks and T(v_c), P
VCJ = sorted([n for n in J if n.startswith("VC")], key=lambda n: float(n[2:]))
if src is not None:
    R["M7_check"] = dict(claim="every cluster has f_norm = 1 for every v_c in [250, 380]", holds=R["f_equals_1_everywhere_for_whole_grid"],
                         vvir_min_kms=R["vvir_global_min_kms"])
    P(f"M7 (criteria degeneracy warning) {'HOLDS' if R['M7_check']['holds'] else 'DOES NOT HOLD'}: min v_vir {R['vvir_global_min_kms']:.2f} km/s")
if "F1" in J and R.get("f_equals_1_everywhere_for_whole_grid"):
    for n in VCJ:
        d = maxdz(n, "F1"); dx = maxdx(n, "F1"); fv = [s["f"] for s in J[n]["stat"]]
        chk(f"spot_{n}_equals_F1", d == 0.0 and dx == 0.0, max_abs_dZ=d, max_abs_dXCOP=dx, f_min=min(fv), f_max=max(fv))
TV = {}
if R.get("f_equals_1_everywhere_for_whole_grid") and "F1" in J and VCJ and all(R["checks"][f"spot_{n}_equals_F1"]["pass_"] for n in VCJ):
    g = {ft: grade("F1", ft) for ft in FEET}
    T1 = max(g[ft]["T_part"] for ft in FEET); ok = all(g[ft]["passes"] for ft in FEET)
    for v in VC_GRID: TV[v] = dict(T=T1, passes=ok, source="F1 (f = 1 in every cluster at this v_c; v_vir min above 380 km/s)")
    R["notes"].append("v_c-independent: every wrapper call has v_vir >= 380 km/s, so f = 1 for every cluster at every v_c in the grid; "
                      "the R1 result at every v_c is the F1 capture; spot-checked by real runs at " + ", ".join(VCJ))
else:
    for n in VCJ:
        v = int(round(float(n[2:]))); g = {ft: grade(n, ft) for ft in FEET}
        fk = [s["f"] for s in J[n]["stat"] if not s["xcop"] and s["foot"] == "canonical"]; fx = [s["f"] for s in J[n]["stat"] if s["xcop"] and s["foot"] == "canonical"]
        fka = [s["f"] for s in J[n]["stat"] if not s["xcop"] and s["foot"] == "alt"]
        TV[v] = dict(T=max(g[ft]["T_part"] for ft in FEET), passes=all(g[ft]["passes"] for ft in FEET), source=n,
                     pass_by_footing={ft: g[ft]["passes"] for ft in FEET},
                     keys={ft: g[ft]["keys"] for ft in FEET}, xcop={ft: g[ft]["xcop"] for ft in FEET}, M3={ft: g[ft]["M3"] for ft in FEET},
                     f_kids=[min(fk), float(np.median(fk)), max(fk)], n_kids_f_below_1=int(sum(x < 1 for x in fk)), n_kids=len(fk),
                     f_xcop=[min(fx), max(fx)], f_kids_alt=[min(fka), float(np.median(fka)), max(fka)], n_kids_f_below_1_alt=int(sum(x < 1 for x in fka)),
                     T_incl_M3=max(g[ft]["T_incl_M3"] for ft in FEET), four_keys_pass={ft: g[ft]["four_keys_pass"] for ft in FEET},
                     row_M3_pass={ft: g[ft]["row_M3_pass"] for ft in FEET})
    for v in sorted(TV):
        t = TV[v]
        P(f"v_c {v}: T {t['T']:.4f} (with M3 {t['T_incl_M3']:.4f}) four keys can/alt {t['four_keys_pass']['canonical']}/{t['four_keys_pass']['alt']} R1 pass can/alt {t['pass_by_footing']['canonical']}/{t['pass_by_footing']['alt']}; f KiDS min {t['f_kids'][0]:.4f} "
          f"median {t['f_kids'][1]:.4f} ({t['n_kids_f_below_1']}/{t['n_kids']} canonical KiDS calls below 1; alt min {t['f_kids_alt'][0]:.4f}, {t['n_kids_f_below_1_alt']} below 1); f X-COP [{t['f_xcop'][0]:.4f}, {t['f_xcop'][1]:.4f}]; "
          + " ".join(f"{ft}: M3 {t['M3'][ft][0]:+.3f}/{t['M3'][ft][1]:+.3f} MIDb {t['keys'][ft]['G-MID-b'][0]:+.3f}/{t['keys'][ft]['G-MID-b'][1]:+.3f} "
                     f"OUTall {t['keys'][ft]['G-OUT-all'][0]:+.3f}/{t['keys'][ft]['G-OUT-all'][1]:+.3f} MIDT1 {t['keys'][ft]['G-MID-T1'][0]:+.3f}/{t['keys'][ft]['G-MID-T1'][1]:+.3f} "
                     f"XCOP {t['xcop'][ft]['mean']:+.4f}/{t['xcop'][ft]['rms']:.4f}" for ft in FEET))
    R["grid_complete"] = sorted(TV) == VC_GRID
    R["notes"].append("v_c-dependent case: T(v_c) is reported only at the v_c values actually run")
R["T_vc"] = {str(k): v for k, v in sorted(TV.items())}
Pset = [v for v in sorted(TV) if TV[v]["passes"]]
R["passing_set_P"] = Pset
R["vc_star"] = (min(Pset) if Pset else (min(TV, key=lambda v: (TV[v]["T"], v)) if TV else None))
R["vc_star_rule"] = "min(P)" if Pset else "argmin T (P empty; used only to grade R2-R6 blind)"
if TV:
    Ts = [TV[v]["T"] for v in sorted(TV)]
    P(f"T(v_c) over {len(TV)} grid values: min {min(Ts):.6f} max {max(Ts):.6f}; passing set P = {Pset if Pset else 'EMPTY'}; v_c* = {R['vc_star']} ({R['vc_star_rule']})")
# ---------------- the R1 word per footing (at v_c*, equivalently any v_c when degenerate)
if R["vc_star"] is not None:
    src_job = TV[R["vc_star"]]["source"].split(" ")[0]
    R["R1_word"] = {ft: ("PASS" if grade(src_job, ft)["passes"] else "FAIL") for ft in FEET}
    R["R1_word_source_job"] = src_job
    P(f"R1 word at v_c* = {R['vc_star']} km/s (job {src_job}): canonical {R['R1_word']['canonical']}, alt {R['R1_word']['alt']}")
R["comparators_printed_not_gated"] = dict(U_shape_M3={"canonical": [0.551, 0.328], "alt": [-0.299, -0.447]},
                                          U_shape_xcop={"canonical": [0.1918, 0.2090], "alt": [0.1342, 0.1561]},
                                          source="QW5_CLUSTER_U_DYN/REPORT.md section 2 (committed)")
json.dump(R, open(os.path.join(R1D, "R1_results.json"), "w"), indent=1)
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(R1D, "r1_results.out"), "w").write("\n".join(OUT) + "\n")
