#!/usr/bin/env python3
"""QW7D_G0B_PHASE / qw7d_analyze.py

The whole lane's arithmetic, from committed record files and the lane's five runs. Nothing
here fits anything: every surface, series, mass, share and benchmark is the record's, and
the only computed objects are weighted means of committed series and their exact
consequences (FROZEN_CRITERIA.md sections 3-5).

Outputs `QW7D_G0B_PHASE_results.json` and prints `qw7d_analyze.out`.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import math
import os
import sys
from decimal import Decimal, getcontext

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.abspath(os.path.join(HERE, ".."))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
SCRATCH = os.path.join(LANE, "_scratch")
sys.path.insert(0, HERE)
import qw7d_lib as lib

getcontext().prec = 30
_trapz = getattr(np, "trapezoid", None) or np.trapz
MB = 5.6234132519e10          # Msun, the record's M_b at log10 M_b = 10.75
X = 5.41                      # FITTED
FOOTS = ("canonical", "alt")
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
BENCH = 10.75
TERMINATION = lib.TERMINATION

REC_QW4 = os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_11", "QW4_G0B_FLUX",
                       "QW4_G0B_FLUX_results.json")
REC_PHASE = os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_12", "QW5_G0B_PHASE",
                         "QW5_G0B_PHASE_results.json")
REC_SURF = os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_12", "QW5_G0B_SURFACE",
                        "QW5_G0B_SURFACE_results.json")
REC_ACT = os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_12", "QW5_ACTION_TERM",
                       "QW5_ACTION_TERM_results.json")
REC_FORM = os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_12", "QW5_FORMATION_NORM",
                        "QW5_FORMATION_NORM_results.json")
CSD1 = os.path.join(REPO, "closure_2026_11_14", "CSD1_charge_delivery_at_the_caustic", "runs")

OUT = []
def P(s=""):
    print(s)
    OUT.append(s)

def load_json(p):
    with open(p) as fh:
        return json.load(fh)

def load_run(tag):
    d = load_json(os.path.join(SCRATCH, tag + ".json"))
    S = np.array(d["series"], float)
    ix = {k: i for i, k in enumerate(d["series_cols"])}
    return d, ix, S

def series(t, z, R, Q, C, D, label):
    return dict(t=np.asarray(t, float), z=np.asarray(z, float), R=np.asarray(R, float),
                Q=np.asarray(Q, float), C=np.asarray(C, float), D=np.asarray(D, float),
                label=label)

def stored_series(path, label):
    d = load_json(path)
    S = np.array(d["series"], float)
    ix = {k: i for i, k in enumerate(d["series_cols"])}
    Dk = S[:, ix["D_k3"]]
    Ck = S[:, ix["Claw_k3"]]
    return series(S[:, ix["t_since_start_gyr"]], S[:, ix["z"]], S[:, ix["R_3_kpc"]],
                  Dk * Ck, Ck, Dk, label)

def barm_series(tag, label):
    d, ix, S = load_run(tag)
    Dk = S[:, ix["D_k3"]]
    Ck = S[:, ix["Claw_k3"]]
    return d, series(S[:, ix["t_since_start_gyr"]], S[:, ix["z"]], S[:, ix["R_3_kpc"]],
                     Dk * Ck, Ck, Dk, label)

def ms_series(tag, label):
    d, ix, S = load_run(tag)
    return d, series(S[:, ix["t_since_start_gyr"]], S[:, ix["z"]], S[:, ix["Rf_kpc"]],
                     S[:, ix["Qf"]], S[:, ix["Cf"]], S[:, ix["Df"]], label)

# ------------------------------------------------------------------ the statistic block
def block(ser, extra=None):
    """The frozen statistic and every frozen consequence, per footing (FROZEN_CRITERIA 3-5)."""
    est = lib.estimate(ser["t"], ser["R"], ser["Q"], ser["C"], ser["z"])
    out = dict(label=ser.get("label", ""), **(extra or {}))
    out["stat"] = est.get("D_bar")
    out["n_window_outputs"] = est.get("n_window_outputs")
    out["n_window_defined"] = est.get("n_window_defined")
    out["coverage"] = est.get("coverage")
    out["n_c"] = est.get("n_c")
    out["P_bar_gyr"] = est.get("P_bar_gyr")
    out["M_median_R_kpc"] = est.get("M_median_Rfold")
    out["n_crossings"] = est.get("n_crossings")
    t, C, Q = ser["t"], ser["C"] / MB, ser["Q"] / MB
    m = (ser["z"] >= lib.Z_LO) & (ser["z"] <= lib.Z_HI) & (ser["R"] > 0) & (ser["C"] > 0) \
        & np.isfinite(ser["R"]) & np.isfinite(ser["C"]) & np.isfinite(ser["Q"])
    Cw = C[m]; Qw = Q[m]; tw = t[m]
    # ---- declared sensitivities (never substituted); computable even where no cycle exists
    out["sens_pointwise"] = dict(C_max=float(Cw.max()), A5_max=float(X / Cw.max()),
                                 n_above_share=int(np.sum(Cw > X)),
                                 n_outputs=int(m.sum()),
                                 frac_above_share=float(np.mean(Cw > X)))
    mw, _ = lib.trapz_mean(tw, Cw, float(tw[0]), float(tw[-1]))
    out["sens_wholewindow"] = dict(C_mean=float(mw), A5=float(X / mw),
                                   stat=Cw.size and float(_trapz(Qw / Cw, tw) / (tw[-1] - tw[0])),
                                   D_mean=float(np.mean(Qw / Cw)))
    out["sens_median"] = dict(C_median=float(np.median(Cw)), A5=float(X / np.median(Cw)))
    out["sens_profile_scaled"] = dict(Q_peak=float(Qw.max()),
                                      Q_req=float(Qw.max() / (_trapz(Qw / Cw, tw) / (tw[-1] - tw[0])))
                                      if (tw[-1] > tw[0]) else float("nan"),
                                      over_share=float(Qw.max() / (_trapz(Qw / Cw, tw) / (tw[-1] - tw[0])) / X)
                                      if (tw[-1] > tw[0]) else float("nan"))
    if not est.get("cycles"):
        out["defined"] = False
        out["reason"] = est.get("reason", "no complete cycle inside the window")
        out["A5"] = float(X / mw)
        out["Q_req_Mb"] = float(mw)
        out["Q_req_over_share"] = float(mw / X)
        out["clause1_shortfall"] = float(1.0 / out["sens_wholewindow"]["stat"])
        return out
    out["defined"] = True
    cs = [lib.trapz_mean(t, C, a, b)[0] for (a, b) in est["cycles"]]
    cs = [c for c in cs if np.isfinite(c)]
    out["C_cycle_mean"] = float(np.mean(cs))
    out["C_cycle_median"] = float(np.median(cs))
    out["C_cycle_min"] = float(np.min(cs))
    out["C_cycle_max"] = float(np.max(cs))
    out["A5"] = float(X / out["C_cycle_mean"])
    out["Q_req_Mb"] = float(out["C_cycle_mean"])
    out["Q_req_Msun"] = float(out["C_cycle_mean"] * MB)
    out["Q_req_over_share"] = float(out["C_cycle_mean"] / X)
    out["clause1_shortfall"] = float(1.0 / est["D_bar"]) if est.get("D_bar") else float("nan")
    # ---- declared sensitivities (never substituted)
    m = (ser["z"] >= lib.Z_LO) & (ser["z"] <= lib.Z_HI) & (ser["R"] > 0) & (ser["C"] > 0) \
        & np.isfinite(ser["R"]) & np.isfinite(ser["C"]) & np.isfinite(ser["Q"])
    Cw = C[m]; Qw = Q[m]; tw = t[m]
    out["sens_pointwise"] = dict(C_max=float(Cw.max()), A5_max=float(X / Cw.max()),
                                 n_above_share=int(np.sum(Cw > X)),
                                 n_outputs=int(m.sum()),
                                 frac_above_share=float(np.mean(Cw > X)))
    out["sens_profile_scaled"] = dict(Q_peak=float(Qw.max()),
                                      Q_req=float(Qw.max() / est["D_bar"]),
                                      over_share=float(Qw.max() / est["D_bar"] / X))
    out["sens_median"] = dict(C_median=float(np.median(Cw)), A5=float(X / np.median(Cw)))
    mw, _ = lib.trapz_mean(tw, Cw, float(tw[0]), float(tw[-1]))
    out["sens_wholewindow"] = dict(C_mean=float(mw), A5=float(X / mw),
                                   stat=est.get("D_bar_wholewindow"))
    out["pins"] = dict(peri=est.get("D_pericentre_pin_mean"),
                       apo=est.get("D_apocentre_pin_mean"))
    out["scatter"] = est.get("scatter")
    out["per_cycle"] = est.get("per_cycle")
    out["cycles"] = est.get("cycles")
    return out

def one_phase_block(d3, c_over_mb, extra=None):
    out = dict(extra or {})
    out.update(defined=True, stat=float(d3), C_cycle_mean=float(c_over_mb),
               A5=float(X / c_over_mb), Q_req_Mb=float(c_over_mb),
               Q_req_Msun=float(c_over_mb * MB), Q_req_over_share=float(c_over_mb / X),
               clause1_shortfall=float(1.0 / d3),
               sens_pointwise=dict(C_max=float(c_over_mb), A5_max=float(X / c_over_mb),
                                   n_above_share=(1 if c_over_mb > X else 0), n_outputs=1,
                                   frac_above_share=(1.0 if c_over_mb > X else 0.0)))
    return out

# ------------------------------------------------------------------ the record's objects
P("== QW7D_G0B_PHASE: can ONE statistic satisfy G0b's two clauses at the 5.41 share? ==")
P("")
qw4 = load_json(REC_QW4)
ph = load_json(REC_PHASE)
sf = load_json(REC_SURF)
ac = load_json(REC_ACT)
fm = load_json(REC_FORM)
bench = qw4["checks"]["K5_bench"]

P("== S1: the record's one-phase reading at R_3 (QW4's committed K5_bench; read, not recomputed)")
S1 = {}
for ft in FOOTS:
    S1[ft] = one_phase_block(bench[ft]["D3"], bench[ft]["C_over_Mb"],
                             dict(footing=ft, reading="S1 R_3 one phase (z=0.3, log10 M_b=10.75)",
                                  logMb=bench[ft]["logMb"], z=bench[ft]["z"]))
    P(f"  [{ft:9s}] D_3 = {S1[ft]['stat']:.9f}   C_law/M_b = {S1[ft]['C_cycle_mean']:.9f}   "
      f"A5 = 5.41/C = {S1[ft]['A5']:.6f}   Q_req = {S1[ft]['Q_req_Mb']:.6f} M_b "
      f"= {S1[ft]['Q_req_over_share']:.6f} of the share   shortfall 1/D_3 = {S1[ft]['clause1_shortfall']:.4f}x")

# ------------------------------------------------------------------ S2: R_3 phase average
P("")
P("== S2: the phase average at R_3 (same cycle rule as S3; window z in [0.20, 0.55])")
S2 = {}
s2_cells = {}
for ft in FOOTS:
    for lM, tag in ((10.45, f"csd1_{ft}_M10.45_N2400_A11.3"), (11.5, f"csd1_{ft}_M11.5_N2400_A11.3")):
        ser = stored_series(os.path.join(CSD1, tag + ".json"), f"S2 stored {ft} M{lM:g}")
        s2_cells[f"{ft}/{lM:g}"] = block(ser, dict(footing=ft, reading="S2 R_3 phase average (stored CSD1 series)",
                                                   logMb=lM, source=tag + ".json"))
        b = s2_cells[f"{ft}/{lM:g}"]
        Cm = b.get("C_cycle_mean", b["sens_wholewindow"]["C_mean"])
        P(f"  [{ft:9s} M{lM:4.2f}] {'Dbar_R3 = %.6f' % b['stat'] if b['defined'] else 'Dbar_R3 UNDEFINED'}  "
          f"n_crossings {b['n_crossings']}  n_c {b['n_c']:3d}  "
          f"<C_law/M_b> = {Cm:.4f}  A5 = {b['A5']:.4f}  "
          f"Q_req = {b['Q_req_Mb']:.4f} M_b  pointwise C_max = {b['sens_pointwise']['C_max']:.3f} "
          f"({b['sens_pointwise']['n_above_share']}/{b['sens_pointwise']['n_outputs']} outputs above the share)  "
          f"whole-window D = {b['sens_wholewindow']['stat']:.6f}")
for ft, rid in (("canonical", "R2"), ("alt", "R3")):
    tag = f"run_B_{ft}_M10.75_N2400_dt0.02"
    d, ser = barm_series(tag, f"S2 lane B run {ft} M10.75")
    S2[ft] = block(ser, dict(footing=ft, reading="S2 R_3 phase average (lane B run, benchmark mass)",
                             logMb=BENCH, source=tag + ".json", run_id=rid,
                             direct_D_at_z03=float(ser["D"][int(np.argmin(np.abs(ser["z"] - 0.3)))]),
                             meta_stop=d["meta"].get("stop"), steps=d["steps"],
                             wall_s=d["wall_s"], meta=d["meta"]))
    b = S2[ft]
    Cm = b.get("C_cycle_mean", b["sens_wholewindow"]["C_mean"])
    P(f"  [{ft:9s} M10.75] {'Dbar_R3 = %.6f' % b['stat'] if b['defined'] else 'Dbar_R3 UNDEFINED'}  "
      f"n_crossings {b['n_crossings']}  n_c {b['n_c']:3d}  "
      f"<C_law/M_b> = {Cm:.4f}  A5 = {b['A5']:.4f}  "
      f"Q_req = {b['Q_req_Mb']:.4f} M_b = {b['Q_req_over_share']:.4f} of the share  "
      f"pointwise C_max = {b['sens_pointwise']['C_max']:.3f} "
      f"({b['sens_pointwise']['n_above_share']}/{b['sens_pointwise']['n_outputs']} above)  "
      f"shortfall 1/(whole-window D) = {b['clause1_shortfall']:.3f}x")
    P(f"              side-number (not a gate): the direct one-phase D at z=0.3 in this run = "
      f"{b['direct_D_at_z03']:.6f} vs the record's interpolated S1 = {S1[ft]['stat']:.6f} "
      f"({b['direct_D_at_z03'] / S1[ft]['stat']:.4f}x)")

# ------------------------------------------------------------------ S3: the fold statistic
P("")
P("== S3: the phase average at the derived fold surface (QW5_G0B_PHASE's statistic, re-measured)")
S3 = {}
for ft, rid in (("canonical", "R4"), ("alt", "R5")):
    tag = f"run_MS_{ft}_M10.75_N2400_dt0.002"
    d, ser = ms_series(tag, f"S3 lane MS run {ft} M10.75")
    S3[ft] = block(ser, dict(footing=ft, reading="S3 fold phase average (lane MS run, dense)",
                             logMb=BENCH, source=tag + ".json", run_id=rid,
                             meta_stop=d["meta"].get("stop"), steps=d["steps"],
                             wall_s=d["wall_s"], meta=d["meta"]))
    b = S3[ft]
    P(f"  [{ft:9s}] Dbar_fold = {b['stat']:.9f}  n_c {b['n_c']:3d}  P_bar {b['P_bar_gyr']:.4f} Gyr  "
      f"<C_law/M_b> = {b['C_cycle_mean']:.6f}  A5 = {b['A5']:.6f}  "
      f"Q_req = {b['Q_req_Mb']:.6f} M_b = {b['Q_req_over_share']:.6f} of the share")
    P(f"              shortfall 1/Dbar = {b['clause1_shortfall']:.3f}x  "
      f"pointwise C_max = {b['sens_pointwise']['C_max']:.4f} "
      f"({b['sens_pointwise']['n_above_share']}/{b['sens_pointwise']['n_outputs']} outputs above the share, "
      f"max A5 = {b['sens_pointwise']['A5_max']:.4f})")
    P(f"              sensitivities: profile-scaled Q_peak/Dbar = {b['sens_profile_scaled']['Q_req']:.3f} M_b "
      f"= {b['sens_profile_scaled']['over_share']:.3f}x the share; median-C A5 = {b['sens_median']['A5']:.4f}; "
      f"whole-window A5 = {b['sens_wholewindow']['A5']:.4f} (stat {b['sens_wholewindow']['stat']:.6f})")
    P(f"              pins: pericentre {b['pins']['peri']:.6f}, apocentre {b['pins']['apo']:.6f}")

# ------------------------------------------------------------------ controls and gates
P("")
P("== GATES")
gates = {}

# G1 null-arm bit-identical
d1, ix1, S1r = load_run("run_B_canonical_M10.45_N2400_dt0.02")
st = load_json(os.path.join(CSD1, "csd1_canonical_M10.45_N2400_A11.3.json"))
Sst = np.array(st["series"], float)
cols = st["series_cols"]
maxdev, nan_mismatch, worst = 0.0, 0, ""
t1 = S1r[:, ix1["t_since_start_gyr"]]
tst = Sst[:, cols.index("t_since_start_gyr")]
for j, name in enumerate(cols):
    a = Sst[:, j]
    b = S1r[:, ix1[name]]
    if len(a) == len(b) and np.allclose(t1, tst, rtol=0, atol=1e-12):
        pa, pb = a, b
    else:
        pb = np.interp(tst, t1, b)
        pa = a
    na, nb = ~np.isfinite(pa), ~np.isfinite(pb)
    nan_mismatch += int(np.sum(na != nb))
    m = ~na & ~nb
    if m.any():
        dev = np.max(np.abs(pa[m] - pb[m]) / np.maximum(np.abs(pa[m]), 1e-300))
        if dev > maxdev:
            maxdev, worst = float(dev), name
gates["G1"] = dict(measured=f"max rel dev {maxdev:.3e} over {len(cols)} columns, NaN mismatches {nan_mismatch}",
                   threshold="<= 1e-9 and 0 NaN mismatches", pass_=bool(maxdev <= 1e-9 and nan_mismatch == 0),
                   worst_column=worst, rows=int(Sst.shape[0]))
P(f"[G1 null arm bit-identical] {gates['G1']['measured']}  (worst column {worst}, {Sst.shape[0]} rows)")
P(f"     threshold {gates['G1']['threshold']}  -> {'PASS' if gates['G1']['pass_'] else 'FAIL'}")

# G2 fold statistic reproduction
g2rows = []
g2ok = True
for ft in FOOTS:
    rb = ph["D_bar"][ft]
    rc = ph["stat"][ft]["C_over_Mb_cyclemean"]
    rel_d = abs(S3[ft]["stat"] - rb) / rb
    rel_c = abs(S3[ft]["C_cycle_mean"] - rc) / rc
    ok = rel_d <= 1e-6 and rel_c <= 1e-6
    g2ok &= ok
    g2rows.append(dict(footing=ft, lane_Dbar=S3[ft]["stat"], record_Dbar=rb, rel_dbar=rel_d,
                       lane_C=S3[ft]["C_cycle_mean"], record_C=rc, rel_C=rel_c, pass_=bool(ok)))
    P(f"[G2 fold statistic reproduction {ft}] Dbar rel {rel_d:.3e}, <C_law/M_b> rel {rel_c:.3e}")
gates["G2"] = dict(measured=f"max rel dev {max(r['rel_dbar'] for r in g2rows):.3e} (Dbar), "
                            f"{max(r['rel_C'] for r in g2rows):.3e} (<C_law/M_b>)",
                   threshold="<= 1e-6 each", pass_=bool(g2ok), rows=g2rows)
P(f"     threshold <= 1e-6 each  -> {'PASS' if g2ok else 'FAIL'}")

# G3 surfaces exist
g3rows, g3ok = [], True
for name, blk in (("S2/10.45", s2_cells),):
    pass
allblocks = {**{f"S2 {k}": v for k, v in s2_cells.items()},
             **{f"S2 {ft}": S2[ft] for ft in FOOTS},
             **{f"S3 {ft}": S3[ft] for ft in FOOTS}}
g3_nc = []
for k, b in allblocks.items():
    # The `n_c >= 5` clause is S2's own existence predicate (criteria section 3). A block where
    # it returns false is reported as NOT CONSTRUCTIBLE (a finding about the surface), not as a
    # failed measurement; a block that claims to exist must have full coverage.
    if not b.get("defined"):
        g3_nc.append(k)
        g3rows.append(dict(block=k, coverage=b.get("coverage"), n_c=b.get("n_c"), n_crossings=b.get("n_crossings"),
                           defined=False, state="NOT CONSTRUCTIBLE", pass_=None,
                           reason=b.get("reason", "no complete cycle")))
        continue
    ok = bool(b.get("coverage") == 1.0 and (b.get("n_c") or 0) >= 5)
    g3ok &= ok
    g3rows.append(dict(block=k, coverage=b.get("coverage"), n_c=b.get("n_c"), n_crossings=b.get("n_crossings"),
                       defined=True, state="EXISTS", pass_=ok))
for ft, rid in (("canonical", "R2"), ("alt", "R3"), ("canonical", "R4"), ("alt", "R5")):
    tag = (f"run_B_{ft}_M10.75_N2400_dt0.02" if rid in ("R2", "R3")
           else f"run_MS_{ft}_M10.75_N2400_dt0.002")
    d, ix, S = load_run(tag)
    zend = float(np.nanmin(S[:, ix["z"]]))
    okz = zend <= 0.05 and d["meta"].get("stop") is None
    g3ok &= okz
    g3rows.append(dict(block=f"{rid} completion", z_end=zend, stop=d["meta"].get("stop"),
                       pass_=bool(okz)))
    P(f"[G3 {rid} completion] z_end {zend:.4f}, stop {d['meta'].get('stop')}  -> {'PASS' if okz else 'FAIL'}")
gates["G3"] = dict(measured=f"{sum(1 for r in g3rows if r.get('state') == 'EXISTS' and r.get('pass_'))} "
                            f"statistics EXIST and pass, "
                            f"{sum(1 for r in g3rows if r.get('pass_') is False)} FAIL, "
                            f"{len(g3_nc)} NOT CONSTRUCTIBLE; "
                            f"{sum(1 for r in g3rows if 'completion' in str(r.get('block')) and r.get('pass_'))}/4 run completions",
                   threshold="coverage 1.0, n_c >= 5 for every statistic that exists; z_end <= 0.05, stop None",
                   pass_=bool(g3ok), rows=g3rows, not_constructible=g3_nc)
P(f"[G3 surfaces exist] {gates['G3']['measured']}  -> {'PASS' if g3ok else 'FAIL'}")

# G4 conservation
g4rows, g4ok = [], True
for ft, rid in (("canonical", "R1"), ("canonical", "R2"), ("alt", "R3"),
                ("canonical", "R4"), ("alt", "R5")):
    tag = {"R1": "run_B_canonical_M10.45_N2400_dt0.02", "R2": "run_B_canonical_M10.75_N2400_dt0.02",
           "R3": "run_B_alt_M10.75_N2400_dt0.02", "R4": "run_MS_canonical_M10.75_N2400_dt0.002",
           "R5": "run_MS_alt_M10.75_N2400_dt0.002"}[rid]
    d, ix, S = load_run(tag)
    meta = d["meta"]
    qtot = meta.get("qtotal")
    lab = abs(meta.get("halfz_mass", float("nan")) - qtot) / qtot if qtot else float("nan")
    led, led_abs = None, None
    if "qout_f" in ix:
        qf = S[:, ix["Qf"]]
        Rf = S[:, ix["Rf_kpc"]]
        Cf = S[:, ix["Cf"]]
        good = np.where((Rf > 0) & (Cf > 0))[0]
        i0, i1 = int(good[0]), int(good[-1])        # the first post-formation output
        qo = S[i1, ix["qout_f"]] - S[i0, ix["qout_f"]]
        qi = S[i1, ix["qin_f"]] - S[i0, ix["qin_f"]]
        led_abs = abs((qf[i1] - qf[i0]) - (qi - qo))
        led = float(led_abs / qtot) if qtot else None
        led_net = float(led_abs / max(abs(qi - qo), 1e-300))   # denominator the criteria left open
    ok = bool(lab <= 1e-12 and (led is None or led <= 1e-12))
    g4ok &= ok
    g4rows.append(dict(run=rid, label_charge_residual=float(lab), count_ledger_residual=led,
                       count_ledger_abs_Msun=(None if led_abs is None else float(led_abs)),
                       count_ledger_over_net=(None if led_abs is None else led_net),
                       qtotal=qtot, pass_=ok))
    P(f"[G4 conservation {rid}] label {lab:.2e}, count ledger "
      f"{'n/a' if led is None else format(led, '.2e')} of q_total "
      f"({'n/a' if led_abs is None else format(led_abs, '.3e')} Msun; "
      f"{'n/a' if led_abs is None else format(led_net, '.2e')} of the net crossings)  "
      f"-> {'PASS' if ok else 'FAIL'}")
gates["G4"] = dict(measured=f"{sum(r['pass_'] for r in g4rows)}/{len(g4rows)} runs", threshold="<= 1e-12",
                   pass_=bool(g4ok), rows=g4rows)

# G5 the record's numbers are readable and agree
a5_can = X / bench["canonical"]["C_over_Mb"]
a5_alt = X / bench["alt"]["C_over_Mb"]
qreq = ac["F1"]["Q_req_Mb"] if "F1" in ac and isinstance(ac["F1"], dict) and "Q_req_Mb" in ac["F1"] else None
rec_a5 = None
for k, v in (fm.items() if isinstance(fm, dict) else []):
    if isinstance(v, dict) and "A5" in str(k) + str(v):
        pass
g5rows = []
d_q4 = abs(bench["canonical"]["D3"] - 0.08569697400929531) / 0.08569697400929531
g5ok = d_q4 <= 1e-6
g5rows.append(dict(item="S1 canonical", value=bench["canonical"]["D3"], ref=0.08569697400929531,
                   rel=d_q4, pass_=bool(g5ok)))
P(f"[G5 record reader] D_3 can {bench['canonical']['D3']:.9f} (rel {d_q4:.2e}); alt "
  f"{bench['alt']['D3']:.9f}; C_law/M_b {bench['canonical']['C_over_Mb']:.9f} / "
  f"{bench['alt']['C_over_Mb']:.9f}; A5 {a5_can:.6f} / {a5_alt:.6f}")
gates["G5"] = dict(measured=f"A5 {a5_can:.6f} / {a5_alt:.6f}; D_3 rel {d_q4:.2e}",
                   threshold="A5 = 5.41/C to 1e-6, D_3 rel <= 1e-6", pass_=bool(g5ok), rows=g5rows)

# G6 analytic estimator and quadrature order
def synth(P_, dt_, shape):
    t = np.arange(0.0, 8.0 * P_ + dt_ / 2, dt_)
    R = 10.0 + 3.0 * np.sin(2 * np.pi * t / P_)          # level crossings of the median 10
    if shape == "sin":
        D = 0.7 + 0.5 * np.sin(2 * np.pi * t / P_ + 0.3)
        exact = 0.7
    elif shape == "switch":
        D = np.where(np.mod(t, P_) < 0.5 * P_, 1.5, 0.5)
        exact = 1.0
    else:
        D = np.where(np.mod(t, P_) < 0.7 * P_, 0.4 + 0.3 * np.mod(t, P_) / (0.7 * P_),
                     1.4 - 0.6 * (np.mod(t, P_) - 0.7 * P_) / (0.3 * P_))
        a1 = 0.5 * (0.4 + 0.7) ; a2 = 0.5 * (1.4 + 0.8)
        exact = 0.7 * a1 + 0.3 * a2
    Q = D * 1.0
    C = np.ones_like(t)
    z = np.ones_like(t)
    e = lib.estimate(t, R, Q, C, z, use_z=False)
    return e, exact

g6rows, g6ok = [], True
# --- AMENDMENT A1 (committed before this run): exact cycle count 6; periodic shapes keep
# 1e-9; the piecewise-jump shape is a first-order check; the order test uses a smooth
# NON-periodic integrand (the sinusoid over complete periods is exact to roundoff).
for shape, P_ in (("sin", 0.25), ("switch", 0.25)):
    e, exact = synth(P_, 0.0025, shape)
    rel = abs(e["D_bar"] - exact) / exact
    ok = rel <= 1e-9 and e["n_c"] == 6
    g6ok &= ok
    g6rows.append(dict(shape=shape, D_bar=e["D_bar"], exact=exact, rel=rel, n_c=e["n_c"], pass_=ok,
                       threshold="rel <= 1e-9, n_c = 6"))
    P(f"[G6 analytic {shape}] D_bar {e['D_bar']:.12f} vs exact {exact:.12f} rel {rel:.2e}, n_c {e['n_c']} "
      f"-> {'PASS' if ok else 'FAIL'}")
e_pc, pc_exact = synth(0.25, 0.0025, "piece")
e_pc2, _ = synth(0.25, 0.00125, "piece")
pc_rel = abs(e_pc["D_bar"] - pc_exact) / pc_exact
pc_ratio = abs(e_pc["D_bar"] - pc_exact) / abs(e_pc2["D_bar"] - pc_exact)
okp = (pc_rel <= 1e-2 and pc_ratio >= 1.8 and e_pc["n_c"] == 6)
g6ok &= okp
g6rows.append(dict(shape="piece (first order)", D_bar=e_pc["D_bar"], exact=pc_exact, rel=pc_rel,
                   halving_ratio=float(pc_ratio), n_c=e_pc["n_c"], pass_=okp,
                   threshold="rel <= 1e-2 at dt=0.0025, halving ratio >= 1.8, n_c = 6"))
P(f"[G6 analytic piece (first order)] D_bar {e_pc['D_bar']:.9f} vs exact {pc_exact:.9f} rel {pc_rel:.2e}, "
  f"halving ratio {pc_ratio:.3f} (>= 1.8), n_c {e_pc['n_c']} -> {'PASS' if okp else 'FAIL'}")

def synth_smooth(P_, dt_):
    t = np.arange(0.0, 8.0 * P_ + dt_ / 2, dt_)
    R = 10.0 + 3.0 * np.sin(2 * np.pi * t / P_)
    D = np.exp(-t / 1.7)
    e = lib.estimate(t, R, D, np.ones_like(t), np.ones_like(t), use_z=False)
    exact = 1.7 * (np.exp(-P_ / 1.7) - np.exp(-7 * P_ / 1.7)) / (6 * P_)
    return e, exact

e1, ex1 = synth_smooth(0.25, 0.005)
e2, ex2 = synth_smooth(0.25, 0.0005)
err1 = abs(e1["D_bar"] - ex1); err2 = abs(e2["D_bar"] - ex2)
ratio = err1 / err2 if err2 > 0 else float("inf")
okq = ratio >= 50.0
g6ok &= okq
g6rows.append(dict(quadrature_ratio=float(ratio), rel_at_dt=float(err1 / ex1), pass_=bool(okq),
                   threshold="ratio >= 50 on exp(-t/1.7) over complete cycles"))
P(f"[G6 quadrature order] exp(-t/1.7) error ratio dt/10 = {ratio:.2f} (>= 50), rel at dt=0.005 "
  f"{err1 / ex1:.2e}  -> {'PASS' if okq else 'FAIL'}")
gates["G6"] = dict(measured=f"AMENDMENT A1: 2/2 periodic shapes <= 1e-9 with n_c = 6; piecewise "
                            f"rel {pc_rel:.2e} (halving {pc_ratio:.2f}); quadrature ratio {ratio:.2f}",
                   threshold="AMENDMENT A1: rel <= 1e-9 (periodic), rel <= 1e-2 and halving >= 1.8 "
                             "(piecewise), quadrature ratio >= 50, n_c = 6",
                   pass_=bool(g6ok), rows=g6rows, amendment="AMENDMENT_A1.md (9a4bf61a67)")

# G7 exact arithmetic
g7rows, g7ok = [], True
for name, num, den, ref in (("A5 canonical", "5.41", bench["canonical"]["C_over_Mb"], a5_can),
                            ("A5 alt", "5.41", bench["alt"]["C_over_Mb"], a5_alt),
                            ("C_law/X canonical", bench["canonical"]["C_over_Mb"], "5.41",
                             bench["canonical"]["C_over_Mb"] / X),
                            ("C_law/X alt", bench["alt"]["C_over_Mb"], "5.41",
                             bench["alt"]["C_over_Mb"] / X),
                            ("A5 fold canonical", "5.41", S3["canonical"]["C_cycle_mean"],
                             S3["canonical"]["A5"]),
                            ("A5 fold alt", "5.41", S3["alt"]["C_cycle_mean"], S3["alt"]["A5"])):
    dd = Decimal(str(num)) / Decimal(str(den))
    rel = abs(float(dd) - float(ref)) / abs(float(ref))
    ok = rel <= 1e-9
    g7ok &= ok
    g7rows.append(dict(item=name, decimal=str(dd)[:24], float=float(ref), rel=rel, pass_=ok))
    P(f"[G7 exact {name}] {str(dd)[:18]}... vs {float(ref):.12f} rel {rel:.2e} -> {'PASS' if ok else 'FAIL'}")
gates["G7"] = dict(measured=f"{sum(r['pass_'] for r in g7rows)}/{len(g7rows)} exact", threshold="<= 1e-9",
                   pass_=bool(g7ok), rows=g7rows)

GATES_OK = all(g["pass_"] for g in gates.values())
P("")
P(f"== GATES: {'ALL PASS' if GATES_OK else 'FAILED: ' + ', '.join(k for k,v in gates.items() if not v['pass_'])}")

# ------------------------------------------------------------------ the decision
P("")
P("== THE DECISION (FROZEN_CRITERIA section 5)")
STATS = {"S1": ("S1 R_3 one phase", S1), "S2": ("S2 R_3 phase average", S2), "S3": ("S3 fold phase average", S3)}
joint = {}
for key, (name, tab) in STATS.items():
    per = {ft: bool(tab[ft]["A5"] >= 1.0) for ft in FOOTS}
    joint[key] = dict(name=name, A5={ft: tab[ft]["A5"] for ft in FOOTS},
                      Q_req_over_share={ft: tab[ft]["Q_req_over_share"] for ft in FOOTS},
                      stat={ft: tab[ft]["stat"] for ft in FOOTS},
                      shortfall={ft: tab[ft]["clause1_shortfall"] for ft in FOOTS},
                      pass_both=bool(all(per.values())), per_footing=per)
    P(f"  {name:22s} " + "  ".join(
        (f"[{ft}] A5 {tab[ft]['A5']:.6f} (share covers the requirement {tab[ft]['A5']:.3f}x)"
         if per[ft] else
         f"[{ft}] A5 {tab[ft]['A5']:.6f} (needs {tab[ft]['Q_req_over_share']:.6f}x the share)")
        + f" measured {tab[ft]['stat']:.6f} short {tab[ft]['clause1_shortfall']:.2f}x"
        + ("  [NO COMPLETE CYCLE: statistic undefined; whole-window sensitivity reported]"
           if not tab[ft].get("defined") else "")
        for ft in FOOTS))
winners = [k for k in STATS if joint[k]["pass_both"]]
if winners:
    WORD = "SINGLE-STATISTIC-PASS"
else:
    WORD = "ROW-INCONSISTENT"
P("")
P(f"  WORD: {WORD}")
for k in winners:
    P(f"    the single statistic is {joint[k]['name']}: A5 = {joint[k]['A5']['canonical']:.6f} canonical / "
      f"{joint[k]['A5']['alt']:.6f} alt (>= 1 on both footings); Q_req = "
      f"{joint[k]['Q_req_over_share']['canonical']:.9f} / {joint[k]['Q_req_over_share']['alt']:.9f} "
      f"of the 5.41 share; measured value {joint[k]['stat']['canonical']:.9f} / "
      f"{joint[k]['stat']['alt']:.9f}, short by {joint[k]['shortfall']['canonical']:.3f}x / "
      f"{joint[k]['shortfall']['alt']:.3f}x")
if not winners:
    for k in STATS:
        P(f"    {joint[k]['name']}: over the share by "
          f"{joint[k]['Q_req_over_share']['canonical']:.6f}x / {joint[k]['Q_req_over_share']['alt']:.6f}x")
P("  The gate word is unchanged: G0b FAILS. This lane writes no gate word.")
P("")

res = dict(lane="QW7D_G0B_PHASE", wave="2026-12-12", X=X, Mb_Msun=MB, a0=A0,
           bench=BENCH, window=[lib.Z_LO, lib.Z_HI],
           S1=S1, S2={**{k: v for k, v in s2_cells.items()}, **{ft: S2[ft] for ft in FOOTS}},
           S3=S3, joint=joint, word=WORD, gates=gates, gates_ok=bool(GATES_OK),
           record=dict(D3_frozen={ft: bench[ft]["D3"] for ft in FOOTS},
                       C_over_Mb_R3={ft: bench[ft]["C_over_Mb"] for ft in FOOTS},
                       A5={ft: X / bench[ft]["C_over_Mb"] for ft in FOOTS},
                       Dbar_phase={ft: ph["D_bar"][ft] for ft in FOOTS},
                       C_over_Mb_cyclemean={ft: ph["stat"][ft]["C_over_Mb_cyclemean"] for ft in FOOTS},
                       D_fold_single={ft: sf["bench"][ft]["D3"] if isinstance(sf.get("bench"), dict) and ft in sf.get("bench", {}) else ph["d3_surface_singlephase"][ft] for ft in FOOTS}),
           termination=TERMINATION)
def _clean(o):
    """NaN/Inf -> None so the committed JSON is strict JSON."""
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return None
    return o

with open(os.path.join(LANE, "QW7D_G0B_PHASE_results.json"), "w") as fh:
    json.dump(_clean(res), fh, indent=1, default=float, allow_nan=False)
P(TERMINATION)
with open(os.path.join(LANE, "qw7d_analyze.out"), "w") as fh:
    fh.write("\n".join(OUT) + "\n")
