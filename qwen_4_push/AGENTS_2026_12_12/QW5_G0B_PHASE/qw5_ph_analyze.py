#!/usr/bin/env python3
"""QW5_G0B_PHASE / qw5_ph_analyze.py

Applies the frozen criteria of FROZEN_CRITERIA.md to the runs in `_scratch/`: gates
G1-G7, the phase-independent statistic D_bar per footing with its phase scatter, its
independent-phase counts, its branch decomposition and the four uncertainty components
(u1 cycle SE, u2 half-period window shift, u3 decimation, u4 resolution ladder), the
record comparison at 10.45 / 11.5, the charitable reading, the G0b survival sentence and
the verdict word. Writes `QW5_G0B_PHASE_results.json` and `qw5_ph_analyze.out`.

    python3 -B qw5_ph_analyze.py

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import math
import os
import subprocess
import sys

import numpy as np

sys.dont_write_bytecode = True
import qw5_ph_lib as lib

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
RUNS = os.path.join(REPO, "closure_2026_11_14", "CSD1_charge_delivery_at_the_caustic", "runs")
PREV = os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_12", "QW5_G0B_POST",
                    "QW5_G0B_POST_results.json")
SCRATCH = os.path.join(HERE, "_scratch")
TERMINATION = lib.TERMINATION

XSH = 5.41
BENCH_LM = 10.75
BENCH_Z = 0.3
FOOTS = ("canonical", "alt")
SURF_RES = os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_12", "QW5_G0B_SURFACE",
                        "QW5_G0B_SURFACE_results.json")
_surf = json.load(open(SURF_RES))
# SURFACE's committed single-phase D_3 at z = 0.3, full precision from its results JSON
D3_SURF = {ft: float(_surf["bench"][ft]["D3"]) for ft in ("canonical", "alt")}
D3_SURF_TEXT = {"canonical": 0.09353, "alt": 0.00419}   # the REPORT's rounding, printed beside
D3_FROZEN = {"canonical": 0.08570, "alt": 0.07770}    # QW4's frozen record benchmark
DEXT_POST = {("canonical", 10.45): 0.005464641463035237,
             ("canonical", 11.5): 0.008326077770878484,
             ("alt", 10.45): 0.004953953867726988,
             ("alt", 11.5): 0.00753545997708953}

OUT, RES = [], {"lane": "QW5_G0B_PHASE", "script": "qw5_ph_analyze.py", "X": XSH,
                "criteria": "FROZEN_CRITERIA.md", "d3_frozen": D3_FROZEN,
                "d3_surface_singlephase": D3_SURF, "_termination": TERMINATION}


def P(*x):
    s = " ".join(str(y) for y in x)
    print(s, flush=True)
    OUT.append(s)


def check(name, measured, threshold, ok, extra=""):
    P(f"[{name}] measured: {measured}")
    P(f"  threshold: {threshold}")
    P(f"  {'PASS' if ok else 'FAIL'}" + (f" | {extra}" if extra else ""))
    RES[name] = {"measured": measured, "threshold": threshold, "pass": bool(ok), "extra": extra}
    return bool(ok)


def run_name(arm, ft, lM, N=2400, odt=0.002):
    return f"run_{arm}_{ft}_M{lM:g}_N{N}_dt{odt:g}.json"


def load(fn):
    p = os.path.join(SCRATCH, fn)
    if not os.path.exists(p):
        return None
    d = json.load(open(p))
    S = np.array(d["series"], float)
    a = {k: S[:, i] for i, k in enumerate(d["series_cols"])}
    a["_d"] = d
    return a


def load_stored(ft, M):
    p = os.path.join(RUNS, f"csd1_{ft}_M{M:g}_N2400_A11.3.json")
    if not os.path.exists(p):
        return None
    d = json.load(open(p))
    return {k: np.array(d["series"], float)[:, i] for i, k in enumerate(d["series_cols"])}, d["series_cols"]


def bench_idx(a):
    return int(np.argmin(np.abs(a["z"] - BENCH_Z)))


def series_for_estimate(a):
    return (a["t_since_start_gyr"], a["Rf_kpc"], a["Qf"], a["Cf"], a["z"])


def charitable(a, est):
    """1 - X / <C_law/M_b> with the same cycle weights (equal weight per complete cycle)."""
    Mb = 10.0 ** BENCH_LM
    if not est.get("cycles"):
        return float("nan")
    vals = [lib.trapz_mean(a["t_since_start_gyr"], a["Cf"] / Mb, t0, t1)[0] for (t0, t1) in est["cycles"]]
    vals = [v for v in vals if np.isfinite(v)]
    if not vals:
        return float("nan")
    return 1.0 - XSH / float(np.mean(vals)), float(np.mean(vals))


P("== QW5_G0B_PHASE: the phase-independent delivery statistic at the inherited fold surface")
P("")

# ------------------------------------------------------------------ G5 first: does the benchmark exist
P("== G5: the benchmark runs complete (both footings, log10 M_b = 10.75, N = 2400)")
g5_rows, g5_ok = [], True
bench = {}
for ft in FOOTS:
    a = load(run_name("MS", ft, BENCH_LM))
    if a is None:
        P(f"  {ft:9s}: run missing")
        g5_ok = False
        continue
    jb = bench_idx(a)
    d = a["_d"]
    ok = (d["meta"].get("stop") is None) and float(np.min(a["z"])) <= 0.05 and abs(a["z"][jb] - BENCH_Z) <= 0.06
    g5_ok = g5_ok and ok
    g5_rows.append(dict(footing=ft, steps=d["steps"], stop=d["meta"].get("stop"),
                        z_min=float(np.min(a["z"])), z_bench=float(a["z"][jb]), t_bench=float(a["t_since_start_gyr"][jb]),
                        rows=int(d["n_rows"]), wall_s=d["wall_s"], pass_=bool(ok)))
    P(f"  {ft:9s}: steps {d['steps']}, stop {d['meta'].get('stop')}, rows {d['n_rows']}, "
      f"wall {d['wall_s']:.0f}s, z_min {float(np.min(a['z'])):.4f}, z(z=0.3 output) {a['z'][jb]:.4f}, "
      f"t(bench) {a['t_since_start_gyr'][jb]:.3f} Gyr -> {'PASS' if ok else 'FAIL'}")
g5 = check("G5 the benchmark runs complete", f"{sum(1 for r in g5_rows if r['pass_'])}/2 footings complete "
           f"to z <= 0.05 with no stop", "both 10.75 runs, no stop, z_min <= 0.05, |z(bench)-0.3| <= 0.06", g5_ok)
RES["G5_rows"] = g5_rows

# ------------------------------------------------------------------ C1b (dense cadence is the device)
P("")
P("== C1b: the dense cadence (0.002 Gyr) reproduces SURFACE's committed single-phase D_3")
c1b_rows, c1b_ok = [], True
for ft in FOOTS:
    a = load(run_name("MS", ft, BENCH_LM))
    jb = bench_idx(a)
    D = float(a["Df"][jb])
    ref = D3_SURF[ft]
    rel = abs(D - ref) / abs(ref)
    ok = rel <= 1e-4
    c1b_ok = c1b_ok and ok
    c1b_rows.append(dict(footing=ft, D_dense=D, D_surface_committed=ref, rel=rel,
                         D_surface_text=D3_SURF_TEXT[ft], pass_=bool(ok)))
    P(f"  {ft:9s}: D(R_fold) at the z=0.3 output = {D:.9f} vs committed {ref:.9f}; rel {rel:.2e} "
      f"(the REPORT's rounded {D3_SURF_TEXT[ft]:.5f} differs by "
      f"{abs(D - D3_SURF_TEXT[ft]) / D3_SURF_TEXT[ft]:.1e}, its own 3-digit rounding) -> "
      f"{'PASS' if ok else 'FAIL'}")
c1b = check("C1b dense cadence equivalence", f"max rel {max(r['rel'] for r in c1b_rows):.2e}",
            "<= 1e-4 against QW5_G0B_SURFACE's committed D_3 at z = 0.3 (results JSON, full "
            "precision: 0.093531647 / 0.004192729)", c1b_ok)
RES["C1b_rows"] = c1b_rows

# ------------------------------------------------------------------ G1 the null arm is the device
P("")
P("== G1: the null arm (ARM=B) is the committed S-cos device, 72 columns, every output")
g1_rows, g1_ok = [], True
b = load(run_name("B", "canonical", 10.45, 2400, 0.02))
st = load_stored("canonical", 10.45)
if b is None or st is None:
    P("  run or stored file missing")
    g1_ok = False
else:
    Sst, cols = st
    worst, nbad, nshared = 0.0, 0, 0
    for j in range(len(Sst["t_since_start_gyr"])):
        k = int(np.argmin(np.abs(b["t_since_start_gyr"] - Sst["t_since_start_gyr"][j])))
        if abs(b["t_since_start_gyr"][k] - Sst["t_since_start_gyr"][j]) > 1e-9:
            nbad += 1
            continue
        nshared += 1
        for c in cols:
            x, y = float(Sst[c][j]), float(b[c][k])
            if math.isnan(x) != math.isnan(y):
                worst = float("inf")
            elif not math.isnan(x):
                worst = max(worst, abs(x - y) / max(abs(x), 1e-300))
    ok = (worst <= 1e-9) and nbad == 0
    g1_ok = g1_ok and ok
    g1_rows.append(dict(rows_stored=len(Sst["t_since_start_gyr"]), rows_matched=nshared,
                        rows_unmatched=nbad, cols=len(cols), max_rel=worst, pass_=bool(ok)))
    P(f"  canonical logM 10.45: {nshared}/{len(Sst['t_since_start_gyr'])} stored outputs matched, "
      f"{len(cols)} columns each, max rel deviation {worst:.3e}, unmatched {nbad} -> {'PASS' if ok else 'FAIL'}")
g1 = check("G1 null arm reproduces the stored device", f"max rel {worst:.3e} over {len(cols) if st else 0} columns",
           "<= 1e-9 and every stored output time matched; NaN positions identical", g1_ok)
RES["G1_rows"] = g1_rows

# ------------------------------------------------------------------ G2 the arm is POST's MS
P("")
P("== G2: the arm is QW5_G0B_POST's MS (committed D_ext at z = 0)")
g2_rows, g2_ok = [], True
for ft in FOOTS:
    for M in (10.45, 11.5):
        a = load(run_name("MS", ft, M))
        if a is None:
            g2_ok = False
            continue
        De = float(a["Dext"][-1])
        ref = DEXT_POST[(ft, M)]
        rel = abs(De - ref) / abs(ref)
        ok = rel <= 1e-6
        g2_ok = g2_ok and ok
        g2_rows.append(dict(footing=ft, logMb=M, Dext=De, Dext_post=ref, rel=rel, pass_=bool(ok)))
        P(f"  {ft:9s} logM {M:5.2f}: D_ext(z=0) = {De:.9f} vs committed {ref:.9f}; rel {rel:.2e} -> "
          f"{'PASS' if ok else 'FAIL'}")
g2 = check("G2 MS arm reproduces QW5_G0B_POST", f"max rel {max(r['rel'] for r in g2_rows):.2e}",
           "<= 1e-6 on all four cells", g2_ok)
RES["G2_rows"] = g2_rows

# ------------------------------------------------------------------ the statistic
P("")
P("== THE STATISTIC (FROZEN_CRITERIA 5): complete-cycle mean of D over z in [0.20, 0.55]")
prim, prim_ok, g3_rows, g4_rows = {}, True, [], []
g4_ok = True
for ft in FOOTS:
    a = load(run_name("MS", ft, BENCH_LM))
    t, R, Q, C, z = series_for_estimate(a)
    est = lib.estimate(t, R, Q, C, z)
    est["footing"] = ft
    prim[ft] = (a, est)
    # ---- G3
    ok3 = (est.get("coverage", 0) == 1.0) and (est.get("n_c", 0) >= 5) and np.isfinite(est.get("P_bar_gyr", float("nan")))
    prim_ok = prim_ok and ok3
    g3_rows.append(dict(footing=ft, coverage=est["coverage"], n_c=est["n_c"], P_bar=est.get("P_bar_gyr"),
                        n_window=est["n_window_outputs"], n_defined=est["n_window_defined"], pass_=bool(ok3)))
    # ---- G4
    d = a["_d"]
    qt = float(d["meta"]["qtotal"]); half = float(d["meta"]["halfz_mass"])
    rel_lab = abs(half - qt) / qt
    first = int(np.where(R > 0)[0][0])
    jb = bench_idx(a)
    dQ = float(Q[jb] - Q[first])
    qo = float(a["qout_f"][jb]); qi = float(a["qin_f"][jb])
    lres = abs(dQ - (qi - qo)) / max(abs(qi - qo), 1e-300) if (qi - qo) else 0.0
    okq = float(np.max(Q)) <= qt * (1 + 1e-12)
    ok4 = (rel_lab <= 1e-12) and (lres <= 1e-12) and okq
    g4_ok = g4_ok and ok4
    g4_rows.append(dict(footing=ft, qtotal=qt, rel_label=rel_lab, dQ=dQ, qin_minus_qout=qi - qo,
                        residual=lres, max_Q_over_qtot=float(np.max(Q)) / qt, pass_=bool(ok4)))
    P(f"  [{ft}] window outputs {est['n_window_outputs']} (defined {est['n_window_defined']}); median R_fold "
      f"{est['M_median_Rfold']:.2f} kpc; crossings {est['n_crossings']}, complete cycles {est['n_c']}, "
      f"P_bar {est['P_bar_gyr']:.4f} Gyr")
    P(f"  [{ft}] lab {rel_lab:.1e}; count ledger residual {lres:.1e}; max Q/q_tot {float(np.max(Q))/qt:.2e}")
g3 = check("G3 the statistic exists", f"coverage {[round(r['coverage'], 4) for r in g3_rows]}; "
           f"n_c {[r['n_c'] for r in g3_rows]}; P_bar {[round(r['P_bar'], 4) for r in g3_rows]}",
           "coverage = 1.0, n_c >= 5, P_bar finite, both footings", prim_ok)
g4 = check("G4 conservation", f"label rel <= {max(r['rel_label'] for r in g4_rows):.1e}; ledger residual "
           f"<= {max(r['residual'] for r in g4_rows):.1e}",
           "label <= 1e-12, count-ledger residual <= 1e-12, max Q/q_tot <= 1", g4_ok)
RES["G3_rows"], RES["G4_rows"] = g3_rows, g4_rows

# ------------------------------------------------------------------ the number, per footing
P("")
P("== THE NUMBER: D_bar per footing with its phase scatter and independent phases")
stat = {}
frozen = {"canonical": 0.0, "alt": 0.0}
for ft in FOOTS:
    a, est = prim[ft]
    Mb = 10.0 ** BENCH_LM
    jb = bench_idx(a)
    est["D_single_phase_bench"] = float(a["Df"][jb])
    est["t_bench"] = float(a["t_since_start_gyr"][jb])
    # ---- u2: shifted window
    sw = lib.shifted_window(a["t_since_start_gyr"], a["Rf_kpc"], a["Qf"], a["Cf"], a["z"], est["P_bar_gyr"])
    est["u2_shift"] = sw.get("D_bar", float("nan"))
    est["u2_shift_n_c"] = sw.get("n_c")
    est["u2"] = abs(est["D_bar"] - sw.get("D_bar", float("nan"))) if np.isfinite(sw.get("D_bar", float("nan"))) else float("nan")
    # ---- u3: decimation by 10 (the device's default cadence)
    td, Rd, Qd, Cd, zd = lib.decimate(10, a["t_since_start_gyr"], a["Rf_kpc"], a["Qf"], a["Cf"], a["z"])
    de = lib.estimate(td, Rd, Qd, Cd, zd)
    est["u3_decimated"] = de.get("D_bar", float("nan"))
    est["u3_decimated_n_c"] = de.get("n_c")
    est["u3"] = abs(est["D_bar"] - de.get("D_bar", float("nan"))) if np.isfinite(de.get("D_bar", float("nan"))) else float("nan")
    # ---- window variants
    est["window_variants"] = {}
    for (lo, hi) in ((0.25, 0.50), (0.15, 0.60)):
        e2 = lib.estimate(a["t_since_start_gyr"], a["Rf_kpc"], a["Qf"], a["Cf"], a["z"], lo=lo, hi=hi)
        est["window_variants"][f"{hi:g}-{lo:g}"] = dict(D_bar=e2.get("D_bar"), n_c=e2.get("n_c"),
                                                        coverage=e2.get("coverage"), P_bar=e2.get("P_bar_gyr"))
    # ---- charitable with the cycle-averaged C_law/M_b
    ch, cm = charitable(a, est)
    est["charitable_required"] = ch
    est["C_over_Mb_cyclemean"] = cm
    stat[ft] = est
    s = est["scatter"]
    P(f"  [{ft}] D_bar = {est['D_bar']:.6f}  (n_c {est['n_c']}, {est['n_window_defined']} samples, "
      f"u1 {est['u1_cycle_se']:.2e} = {100*est['u1_cycle_se']/est['D_bar']:.1f}%)")
    P(f"  [{ft}] phase scatter of D over the window: min {s['min']:.5f} / q05 {s['q05']:.5f} / "
      f"q25 {s['q25']:.5f} / median {s['median']:.5f} / q75 {s['q75']:.5f} / q95 {s['q95']:.5f} / "
      f"max {s['max']:.5f} (mean {s['mean']:.5f})")
    P(f"  [{ft}] outputs with D >= 1: {s['n_ge1']} of {est['n_window_defined']}"
      + (f"  at z {[round(v,4) for v in s['z_at_ge1']]}" if s["n_ge1"] else ""))
    P(f"  [{ft}] independent phases: n_c = {est['n_c']} cycles; phase bins filled "
      f"{est['phase_bins_filled']}/{est['phase_bins_total']} ({100*est['phase_coverage_fraction']:.0f}%); "
      f"Kish n_eff = {est['n_eff_kish']:.1f}")
    P(f"  [{ft}] per-cycle D_bar_c: min {est['per_cycle_min']:.5f} / median {est['per_cycle_median']:.5f} / "
      f"max {est['per_cycle_max']:.5f}; cycle lengths {est['cycle_len_min']:.3f}-{est['cycle_len_max']:.3f} Gyr")
    P(f"  [{ft}] u1 {est['u1_cycle_se']:.3e}; u2 (half-period shift, n_c {est['u2_shift_n_c']}) "
      f"{est['u2']:.3e} -> D_bar_shift {est['u2_shift']:.6f}; u3 (decimated, n_c {est['u3_decimated_n_c']}) "
      f"{est['u3']:.3e} -> {est['u3_decimated']:.6f}")
    P(f"  [{ft}] sensitivities: whole-window {est['D_bar_wholewindow']:.6f}; median {est['D_median']:.6f}; "
      f"length-weighted {est['D_bar_lengthweighted']:.6f}; apocentre pin {est['D_apocentre_pin_mean']:.6f} "
      f"(R {est['R_apocentre_mean']:.2f} kpc); pericentre pin {est['D_pericentre_pin_mean']:.6f} "
      f"(R {est['R_pericentre_mean']:.2f} kpc)")
    P(f"  [{ft}] window variants: " + "; ".join(
        f"z {k}: D_bar {v['D_bar']:.6f} (n_c {v['n_c']}, cov {v['coverage']:.3f})"
        for k, v in est["window_variants"].items()))
    P(f"  [{ft}] branches: outer (R >= median) {100*est['branch_outer']['frac']:.0f}% of outputs, "
      f"trapz mean {est['branch_outer']['trapz']:.6f}, sample mean {est['branch_outer']['D_mean']:.6f}; "
      f"inner {100*est['branch_inner']['frac']:.0f}%, trapz mean {est['branch_inner']['trapz']:.6f}, "
      f"sample mean {est['branch_inner']['D_mean']:.6f}")
    P(f"  [{ft}] the single-phase benchmark at z = 0.3 (SURFACE's reading): "
      f"{est['D_single_phase_bench']:.5f} = {est['D_single_phase_bench']/est['D_bar']:.3f}x D_bar; "
      f"frozen record benchmark {D3_FROZEN[ft]:.5f} = {D3_FROZEN[ft]/est['D_bar']:.3f}x D_bar")
    P(f"  [{ft}] charitable: D_bar {est['D_bar']:.6f} vs required {est['charitable_required']:.6f} "
      f"(<C_law/M_b> {est['C_over_Mb_cyclemean']:.4f})")
    frozen[ft] = est["D_single_phase_bench"]
RES["stat"] = stat
RES["D_bar"] = {ft: stat[ft]["D_bar"] for ft in FOOTS}

# ------------------------------------------------------------------ u4 resolution ladder
P("")
P("== u4: the resolution ladder (the SURFACE lane's resolution-limited caustic, quantified)")
lad = {}
for ft in FOOTS:
    lad[ft] = {}
    for N in (600, 1200, 2400, 4800):
        row = {}
        if N == 2400:
            e = stat[ft]
            row = dict(D_bar=e["D_bar"], n_c=e["n_c"], coverage=e["coverage"], P_bar=e["P_bar_gyr"],
                       M_median=e["M_median_Rfold"])
        else:
            a = load(run_name("MS", ft, BENCH_LM, N))
            if a is None:
                row = dict(D_bar=float("nan"), reason="run missing")
            else:
                e = lib.estimate(a["t_since_start_gyr"], a["Rf_kpc"], a["Qf"], a["Cf"], a["z"])
                row = dict(D_bar=e.get("D_bar", float("nan")), n_c=e.get("n_c"), coverage=e.get("coverage"),
                           P_bar=e.get("P_bar_gyr"), M_median=e.get("M_median_Rfold"),
                           steps=a["_d"]["steps"], stop=a["_d"]["meta"].get("stop"),
                           single_phase=float(a["Df"][bench_idx(a)]) if a is not None else float("nan"))
        d0 = stat[ft]["D_bar"]
        row["u4_rel"] = (abs(row["D_bar"] - d0) / d0) if np.isfinite(row.get("D_bar", float("nan"))) and d0 else float("nan")
        lad[ft][N] = row
        P(f"  [{ft}] N {N:5d}: D_bar {row['D_bar']:.6f} (n_c {row.get('n_c')}, cov {row.get('coverage')}, "
          f"P_bar {row.get('P_bar') if row.get('P_bar') is None else round(row['P_bar'], 4)}, "
          f"median R {row.get('M_median') if row.get('M_median') is None else round(row['M_median'], 2)} kpc); "
          f"u4 {row['u4_rel']:.3e}" + (f"; stop {row.get('stop')}" if row.get("stop") else ""))
RES["ladder"] = lad
RES["u4"] = {ft: max((lad[ft][N]["u4_rel"] for N in (600, 1200, 4800)
                      if np.isfinite(lad[ft][N].get("u4_rel", float("nan")))), default=float("nan")) for ft in FOOTS}

# ------------------------------------------------------------------ the same statistic at 10.45 / 11.5
P("")
P("== the same statistic at the masses where the record's R_3 exists (context, not the benchmark)")
ctx = {}
for ft in FOOTS:
    for M in (10.45, 11.5):
        a = load(run_name("MS", ft, M))
        e = lib.estimate(a["t_since_start_gyr"], a["Rf_kpc"], a["Qf"], a["Cf"], a["z"])
        jb = bench_idx(a)
        ctx[(ft, M)] = dict(D_bar=e.get("D_bar"), n_c=e.get("n_c"), coverage=e.get("coverage"),
                            D_fold_single=float(a["Df"][jb]), D_R3=float(a["Dext"][jb]),
                            R_fold=float(a["Rf_kpc"][jb]), R3=float(a["Rext_kpc"][jb]),
                            frozen=D3_FROZEN[ft])
        P(f"  [{ft}] logM {M:5.2f}: D_bar {e.get('D_bar'):.6f} (n_c {e.get('n_c')}); single-phase at the fold "
          f"{float(a['Df'][jb]):.5f} (R_fold {float(a['Rf_kpc'][jb]):.2f} kpc); at the record R_3 "
          f"{float(a['Dext'][jb]):.5f} (R_3 {float(a['Rext_kpc'][jb]):.1f} kpc); frozen {D3_FROZEN[ft]:.5f}")
RES["record_context"] = {f"{ft}/{M:g}": v for (ft, M), v in ctx.items()}

# ------------------------------------------------------------------ G6 / G7 via the controls
P("")
P("== G6 / G7: the estimator control and the reader control (run as scripts)")
g6 = g7 = False
for nm, path, label in (("G6", "twins/controls/C3_analytic_estimator.py", "analytic phase-average estimator"),
                        ("G7", "twins/controls/C5_benchmark_reader.py", "reader of the frozen benchmark")):
    p = subprocess.run([sys.executable, "-B", os.path.join(HERE, path)], capture_output=True, text=True)
    tail = [ln for ln in p.stdout.strip().splitlines() if ln.startswith("C")]
    ok = p.returncode == 0
    if nm == "G6":
        g6 = ok
    else:
        g7 = ok
    P(f"  {nm} {label}: exit {p.returncode}")
    for ln in tail[-2:]:
        P(f"    {ln}")
    if p.stderr.strip():
        P(f"    stderr: {p.stderr.strip()[:300]}")
    check(nm, f"exit {p.returncode}", "exit 0 (control passes)", ok)

# ------------------------------------------------------------------ target and G0b survival
P("")
P("== P4/P5: the frozen target and the charitable reading, per footing")
p4_ok = all(stat[ft]["D_bar"] >= 1.0 for ft in FOOTS)
p5_ok = all(stat[ft]["D_bar"] >= stat[ft]["charitable_required"] for ft in FOOTS)
check("P4 frozen target", f"D_bar = {stat['canonical']['D_bar']:.6f} canonical / "
      f"{stat['alt']['D_bar']:.6f} alt against 1",
      "D_bar >= 1 on each footing separately", p4_ok,
      f"shortfall {1/stat['canonical']['D_bar']:.1f}x / {1/stat['alt']['D_bar']:.1f}x")
check("P5 charitable target", f"canonical {stat['canonical']['D_bar']:.6f} vs "
      f"{stat['canonical']['charitable_required']:.6f}; alt {stat['alt']['D_bar']:.6f} vs "
      f"{stat['alt']['charitable_required']:.6f}",
      "D_bar >= 1 - X/<C_law/M_b> on each footing (below zero = trivial pass, printed as the formula)",
      p5_ok)

# the survival rule (FROZEN_CRITERIA section 6)
avg_estimators = {}
for ft in FOOTS:
    e = stat[ft]
    avg_estimators[ft] = dict(D_bar=e["D_bar"], wholewindow=e["D_bar_wholewindow"],
                              lengthweighted=e["D_bar_lengthweighted"],
                              window_050_025=e["window_variants"]["0.5-0.25"]["D_bar"],
                              window_060_015=e["window_variants"]["0.6-0.15"]["D_bar"],
                              decimated=e["u3_decimated"], apocentre_pin=e["D_apocentre_pin_mean"],
                              pericentre_pin=e["D_pericentre_pin_mean"],
                              **{f"N{N}": lad[ft][N]["D_bar"] for N in (600, 1200, 4800)})
survive = all(stat[ft]["D_bar"] < 1.0 for ft in FOOTS) and all(
    (v < 1.0) for ft in FOOTS for k, v in avg_estimators[ft].items() if k != "D_bar" and np.isfinite(v))
bad = [(ft, k, v) for ft in FOOTS for k, v in avg_estimators[ft].items() if np.isfinite(v) and v >= 1.0]
P("")
P("== G0b survival rule (FROZEN_CRITERIA section 6)")
for ft in FOOTS:
    P(f"  [{ft}] average-type estimators: " + "; ".join(f"{k} {v:.6f}" for k, v in avg_estimators[ft].items()))
P(f"  estimators >= 1: {bad if bad else 'none'}")
P(f"  single-phase outputs with D >= 1: " + "; ".join(
    f"{ft} {stat[ft]['scatter']['n_ge1']}/{stat[ft]['n_window_defined']}" for ft in FOOTS))
surv = "SURVIVES" if survive else "DOES NOT SURVIVE"
P(f"  G0b target-FAIL part: {surv}" + ("" if survive else f" (breached by {bad})"))
RES["survival"] = {"word": surv, "avg_estimators": avg_estimators, "breaches": bad,
                   "n_ge1": {ft: stat[ft]["scatter"]["n_ge1"] for ft in FOOTS}}

# ------------------------------------------------------------------ uncertainty summary
P("")
P("== the quantified uncertainty of D_bar (per footing, never pooled)")
unc = {}
for ft in FOOTS:
    e = stat[ft]
    unc[ft] = dict(D_bar=e["D_bar"], u1=e["u1_cycle_se"], u1_rel=e["u1_cycle_se"] / e["D_bar"],
                   u2=e["u2"], u2_rel=e["u2"] / e["D_bar"], u3=e["u3"], u3_rel=e["u3"] / e["D_bar"],
                   u4=RES["u4"][ft] * e["D_bar"], u4_rel=RES["u4"][ft],
                   spread_cycle=[e["per_cycle_min"], e["per_cycle_max"]],
                   spread_window=max([abs(v["D_bar"] - e["D_bar"]) / e["D_bar"]
                                      for v in e["window_variants"].values()
                                      if np.isfinite(v["D_bar"])] or [float("nan")]),
                   spread_pins=abs(e["D_pericentre_pin_mean"] - e["D_bar"]) / e["D_bar"])
    P(f"  [{ft}] D_bar {e['D_bar']:.6f}: u1 {e['u1_cycle_se']:.2e} ({100*unc[ft]['u1_rel']:.1f}%), "
      f"u2 {e['u2']:.2e} ({100*unc[ft]['u2_rel']:.1e}%), u3 {e['u3']:.2e} ({100*unc[ft]['u3_rel']:.1f}%), "
      f"u4 {unc[ft]['u4']:.2e} ({100*unc[ft]['u4_rel']:.1f}%); cycle range "
      f"{e['per_cycle_min']:.5f}-{e['per_cycle_max']:.5f}; worst window variant "
      f"{100*unc[ft]['spread_window']:.1f}%; pericentre pin {100*unc[ft]['spread_pins']:.0f}% above")
    P(f"  [{ft}] even the largest reading of every average-type estimator ({max(v for v in avg_estimators[ft].values() if np.isfinite(v)):.6f}) "
      f"is {1/max(v for v in avg_estimators[ft].values() if np.isfinite(v)):.2f}x below 1")
RES["uncertainty"] = unc

# ------------------------------------------------------------------ verdict
P("")
P("== verdict")
gates = {"G1": g1, "G2": g2, "G3": g3, "G4": g4, "G5": g5, "G6": g6, "G7": g7}
open_flags = [k for k, v in gates.items() if not v]
if open_flags:
    word = "OPEN (exact step)"
elif p4_ok:
    word = "PHASE-INDEPENDENT D_3 (numbers; PASS)"
else:
    word = "PHASE-INDEPENDENT D_3 (numbers; FAIL)"
P(f"  statistic: mean over complete cycles of the per-cycle time average of D = Q(R_fold)/C_law(R_fold)")
P(f"  D_bar (z in [0.20,0.55], 0.002 Gyr samples, trapezoid, complete-cycle trimmed): "
  f"canonical {stat['canonical']['D_bar']:.6f} / alt {stat['alt']['D_bar']:.6f}")
P(f"  frozen target P4 {'PASS' if p4_ok else 'FAIL'}; charitable P5 {'PASS' if p5_ok else 'FAIL'} (trivial where required < 0)")
P(f"  G0b target-FAIL part {surv}")
P(f"  failed gates: {open_flags if open_flags else 'none'}")
P(f"  lane word: {word}")
RES["verdict"] = {"word": word, "P4": bool(p4_ok), "P5": bool(p5_ok), "survival": surv,
                  "gates": {k: bool(v) for k, v in gates.items()}, "open_flags": open_flags,
                  "D_bar": {ft: stat[ft]["D_bar"] for ft in FOOTS}}
P("")
P(TERMINATION)
json.dump(RES, open(os.path.join(HERE, "QW5_G0B_PHASE_results.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, "qw5_ph_analyze.out"), "w").write("\n".join(OUT) + "\n")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
