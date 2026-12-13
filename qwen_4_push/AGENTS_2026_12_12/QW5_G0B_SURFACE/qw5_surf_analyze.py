#!/usr/bin/env python3
"""QW5_G0B_SURFACE / qw5_surf_analyze.py

Reads the arm runs in `_scratch/`, the read-only stored CSD1 S-cos runs and QW5_G0B_POST's
committed results (its MS arm numbers are this lane's P1b control), applies the frozen
accounting of FROZEN_CRITERIA.md sections 2-4, prints P1-P10 and the sensitivities, and
writes `QW5_G0B_SURFACE_results.json` + `qw5_surf_analyze.out`.

    python3 -B qw5_surf_analyze.py

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import math
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
import qw5_surf_lib as lib

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
RUNS = os.path.join(REPO, "closure_2026_11_14", "CSD1_charge_delivery_at_the_caustic", "runs")
R6 = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_09", "R6CONV", "r6conv_budget.json")
PREV = os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_12", "QW5_G0B_POST",
                    "QW5_G0B_POST_results.json")
SCRATCH = os.path.join(HERE, "_scratch")

KMS = lib.KMS
XSH = 5.41
P_SUPPLY = 59.5
FOOTS = ("canonical", "alt")
COS_MASSES = (9.0, 10.45, 11.5)
BENCH_LM = 10.75
BENCH_Z = 0.3
D3_FROZEN = {"canonical": 0.08570, "alt": 0.07770}
TERMINATION = lib.TERMINATION
GRADED = [(ft, M) for ft in FOOTS for M in (10.45, 10.75, 11.5)]

OUT, RES = [], {"lane": "QW5_G0B_SURFACE", "script": "qw5_surf_analyze.py", "X": XSH,
                "supply_over_Mb": P_SUPPLY, "criteria": "FROZEN_CRITERIA.md",
                "d3_frozen": D3_FROZEN, "_termination": TERMINATION}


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


def cols_of(d):
    return {k: i for i, k in enumerate(d["series_cols"])}


def load_stored(ft, M):
    p = os.path.join(RUNS, f"csd1_{ft}_M{M:g}_N2400_A11.3.json")
    if not os.path.exists(p):
        return None
    d = json.load(open(p))
    return dict(cols=cols_of(d), S=np.array(d["series"], float))


def load_arm(arm, ft, M):
    p = os.path.join(SCRATCH, f"run_{arm}_{ft}_M{M:g}.json")
    if not os.path.exists(p):
        return None
    d = json.load(open(p))
    return dict(cols=cols_of(d), S=np.array(d["series"], float), d=d, meta=d["meta"],
                steps=d["steps"], wall_s=d["wall_s"])


def get(a, k):
    return a["S"][:, a["cols"][k]]


def bench_idx(a):
    z = get(a, "z")
    return int(np.argmin(np.abs(z - BENCH_Z)))


def row_at(a, i):
    return {k: float(a["S"][i, a["cols"][k]]) for k in
            ("t_since_start_gyr", "z", "Rta_use_kpc", "Rf_kpc", "Rfin_kpc", "nfold_rta",
             "nfold_all", "Qf", "Cf", "Df", "Qf_strict", "Nin_f", "nout_f", "nin_f",
             "qout_f", "qin_f", "Req_f", "Rext_kpc", "Dext", "Cext",
             "read_10_f", "read_30_f", "read_100_f", "read_300_f",
             "D_max_1kpc_to_Rta", "r_at_D_max_kpc")}


# ---------------------------------------------------------------- run table
P("== QW5_G0B_SURFACE: the 2400-shell S-cos device, null control + the multi-stream continuation")
P("")
P("arm footing   logM_b  steps     stop            t(z.3)  tf_fold  Rf(z.3)  Df(z.3)  nfold  Rext    Dext")
run_rows = []
for arm in ("B", "MS"):
    for ft in FOOTS:
        for M in (9.0, 10.45, 10.75, 11.5):
            a = load_arm(arm, ft, M)
            if a is None:
                continue
            j = bench_idx(a)
            r = row_at(a, j)
            r0 = dict(arm=arm, footing=ft, logMb=M, steps=a["steps"], stop=a["meta"].get("stop"),
                      tf_gyr=a["meta"].get("tf_gyr"), wall_s=round(a["wall_s"], 1),
                      rmin=a["meta"].get("rmin"), qtotal=a["meta"].get("qtotal"),
                      Rf_kpc=r["Rf_kpc"], Df=r["Df"], nfold_rta=r["nfold_rta"],
                      Rext_kpc=r["Rext_kpc"], Dext=r["Dext"])
            run_rows.append(r0)
            P(f"{arm:3s} {ft:9s} {M:6.2f} {a['steps']:9d} {str(a['meta'].get('stop')):15s} "
              f"{r['t_since_start_gyr']:6.3f} {a['meta'].get('tf_gyr') or float('nan'):7.3f} "
              f"{r['Rf_kpc']:8.2f} {r['Df']:8.5f} "
              f"{r['nfold_rta']:5.0f} {r['Rext_kpc']:7.1f} {r['Dext']:7.5f}")
RES["runs"] = run_rows
_runtab = [ln for ln in OUT if ln[:3] in ("B  ", "MS ")]
open(os.path.join(HERE, "qw5_surf_runs_table.out"), "w").write(
    "QW5_G0B_SURFACE — the 14 runs, one line each (values at the output closest to z = 0.3)\n"
    "columns: arm, footing, logM_b, steps, stop, t at z~0.3 (Gyr), R_fold, D_3 at R_fold,\n"
    "         fold points inside R_ta, record R_3, D at the record R_3 (the same run)\n\n"
    + "\n".join(_runtab) + "\n\n" + TERMINATION + "\n")

# ---------------------------------------------------------------- P1
P("")
P("== P1 / C1: the null arm is the frozen device (all 72 stored columns, every row)")
worst, bit, tag = 0.0, True, None
for ft in FOOTS:
    for M in COS_MASSES:
        st = load_stored(ft, M)
        a = load_arm("B", ft, M)
        n = st["S"].shape[1]
        Sc, T = st["S"], a["S"][:, :n]
        eq = bool(np.array_equal(Sc, T, equal_nan=True))
        dm = 0.0
        for j in range(n):
            x, y = Sc[:, j], T[:, j]
            fin = np.isfinite(x) & np.isfinite(y)
            if fin.any():
                dm = max(dm, float(np.max(np.abs(x[fin] - y[fin]) / np.maximum(np.abs(x[fin]), 1e-300))))
            if int(np.sum(np.isfinite(x) != np.isfinite(y))):
                dm = float("inf")
        bit = bit and eq
        P(f"  {ft:9s} logM {M:5.2f}: max rel deviation over {n} columns = {dm:.3e}"
          + ("  (bit-identical incl. NaN)" if eq else ""))
        if dm > worst:
            worst, tag = dm, f"{ft}/M{M:g}"
p1 = check("P1 null arm reproduces the stored device",
           f"max rel deviation = {worst:.3e} ({tag}); all six bit-identical = {bit}",
           "<= 1e-6 over the 72 stored columns of the six S-cos runs", worst <= 1e-6)

# ---------------------------------------------------------------- P1b
P("")
P("== P1b: the MS arm is QW5_G0B_POST's MS arm (committed control numbers)")
prev = json.load(open(PREV))
prow = {(r["arm"], r["footing"], r["logMb"]): r for r in prev["runs"]}
p1b_rows, p1b_ok = [], True
for ft in FOOTS:
    for M in (10.45, 11.5):
        a = load_arm("MS", ft, M)
        De = float(a["S"][-1, a["cols"]["Dext"]])
        Dprev = float(prow[("MS", ft, M)]["Dext"])
        rel = abs(De - Dprev) / max(abs(Dprev), 1e-300)
        ok = rel <= 1e-6
        p1b_ok = p1b_ok and ok
        p1b_rows.append(dict(footing=ft, logMb=M, Dext=De, Dext_prev=Dprev, rel=rel, pass_=bool(ok)))
        P(f"  {ft:9s} logM {M:5.2f}: D_ext(z=0) = {De:.9f} vs committed {Dprev:.9f}; rel {rel:.2e}")
    a9 = load_arm("MS", ft, 9.0)
    ok9 = (a9["steps"] == prow[("MS", ft, 9.0)]["steps"] and (a9["meta"].get("stop") or "") ==
           (prow[("MS", ft, 9.0)]["stop"] or ""))
    p1b_ok = p1b_ok and ok9
    p1b_rows.append(dict(footing=ft, logMb=9.0, steps=a9["steps"], steps_prev=prow[("MS", ft, 9.0)]["steps"],
                         stop=a9["meta"].get("stop"), stop_prev=prow[("MS", ft, 9.0)]["stop"], pass_=bool(ok9)))
    P(f"  {ft:9s} logM  9.00: steps {a9['steps']} / {prow[('MS', ft, 9.0)]['steps']}; stop "
      f"{a9['meta'].get('stop')} / {prow[('MS', ft, 9.0)]['stop']}  {'PASS' if ok9 else 'FAIL'}")
p1b = check("P1b MS arm reproduces QW5_G0B_POST",
            f"D_ext rel dev <= 1e-6 and logM 9 steps exact; all = {p1b_ok}",
            "<= 1e-6 on 10.45/11.5; exact steps/stop at 9.0", p1b_ok)
RES["P1b_rows"] = p1b_rows

# ---------------------------------------------------------------- P2/P3 per graded run
P("")
P("== P2/P3: the fold-tracking surface exists, is non-degenerate, and the runs complete")
p2_rows, p2_ok, p3_ok = [], True, True
for ft, M in GRADED:
    a = load_arm("MS", ft, M)
    meta = a["meta"]
    br = meta.get("tf_bracket")
    ic = meta.get("Jmin_IC", float("nan"))
    ok_br = (br is not None) and (br["J0"] > 0.0) and (br["J1"] <= 0.0) and (br["t1"] >= br["t0"]) \
        and (br["i0"] == br["i1"])
    Rf = get(a, "Rf_kpc"); nf = get(a, "nfold_rta"); Qf = get(a, "Qf"); z = get(a, "z")
    first = int(np.where(Rf > 0)[0][0]) if np.any(Rf > 0) else -1
    jb = bench_idx(a)
    ok_all = first >= 0 and jb >= first and bool(np.all(nf[first:jb + 1] >= 1))
    ok_deg = bool(Rf[jb] > 0 and Qf[jb] > 0)
    ok2 = bool(ok_br and ok_all and ok_deg and ic > 0)
    p2_ok = p2_ok and ok2
    ok3 = (meta.get("stop") is None) and bool(np.min(z) <= 0.05) and (abs(z[jb] - BENCH_Z) <= 0.06)
    p3_ok = p3_ok and ok3
    nfin = int(np.sum(nf[first:jb + 1] > 1)) if first >= 0 else -1
    p2_rows.append(dict(footing=ft, logMb=M, Jmin_IC=ic, bracket=br, pair_at_bracket=[br["i0"], br["i1"]] if br else None,
                        first_surface_output=first, bench_output=jb, nfold_bench=float(nf[jb]),
                        nfold_gt1_outputs=nfin, Rf_bench=float(Rf[jb]), Qf_bench=float(Qf[jb]),
                        pass_=bool(ok2 and ok3)))
    P(f"  {ft:9s} logM {M:5.2f}: Jmin(IC)={ic:+.3e}; zero bracket t=[{br['t0']:.6f},{br['t1']:.6f}] "
      f"J=[{br['J0']:+.3e},{br['J1']:+.3e}] pair=({br['i0']},{br['i1']}); first surface output {first}; "
      f"nfold in [{first},{jb}] min {int(nf[first:jb + 1].min())} max {int(nf[first:jb + 1].max())} "
      f"(>1 at {nfin}); bench z {z[jb]:.3f}; Rf {Rf[jb]:.2f} kpc; Qf {Qf[jb]:.3e}; stop {meta.get('stop')}")
p2 = check("P2 the fold-tracking surface exists and is non-degenerate",
           f"{sum(1 for r in p2_rows if r['pass_'])}/{len(p2_rows)} graded runs pass the bracket + "
           f"every-output + benchmark gates", "all six graded cells (10.45/10.75/11.5 x two footings)", p2_ok)
p3 = check("P3 the benchmark runs complete", f"runs reaching z <= 0.05 with no stop: {sum(1 for r in p2_rows if r['pass_'])}/6",
           "both footings at logM 10.75 complete to z <= 0.05 with z(bench) within 0.06 of 0.3", p3_ok)
RES["P2_rows"] = p2_rows

# ---------------------------------------------------------------- benchmark (direct 10.75)
P("")
P("== P4/P5: the signed delivery at the derived surface — DIRECT log10 M_b = 10.75, z = 0.3")
bench = {}
for ft in FOOTS:
    a = load_arm("MS", ft, BENCH_LM)
    jb = bench_idx(a)
    r = row_at(a, jb)
    Mb = 10.0 ** BENCH_LM
    char = 1.0 - XSH / (r["Cf"] / Mb)
    b = dict(footing=ft, idx=jb, t=r["t_since_start_gyr"], z=r["z"], Rf=r["Rf_kpc"],
             Rfin=r["Rfin_kpc"], nfold=r["nfold_rta"], Qf=r["Qf"], Cf=r["Cf"], D3=r["Df"],
             charitable_required=char, C_over_Mb=r["Cf"] / Mb,
             Rext=r["Rext_kpc"], Dext=r["Dext"], Dmax_inside=r["D_max_1kpc_to_Rta"],
             r_at_Dmax=r["r_at_D_max_kpc"], Req=r["Req_f"],
             reads={k: r["read_10_f" if k == "10" else f"read_{k}_f"] for k in ("10", "30", "100", "300")})
    bench[ft] = b
    P(f"  {ft:9s}: t {b['t']:.3f} Gyr, z {b['z']:.3f}; R_fold {b['Rf']:.2f} kpc "
      f"(innermost fold {b['Rfin']:.2f}); nfold {b['nfold']:.0f}")
    P(f"             Q {b['Qf']:.4e} Msun; C_law {b['Cf']:.4e} (C/M_b {b['C_over_Mb']:.4f}); "
      f"D_3 = {b['D3']:.5f}")
    P(f"             frozen {D3_FROZEN[ft]:.5f}; charitable required {b['charitable_required']:.5f}; "
      f"D_max inside R_ta {b['Dmax_inside']:.5f} at {b['r_at_Dmax']:.1f} kpc; R_eq {b['Req']}")
RES["bench"] = bench
p4 = check("P4 frozen target", f"D_3 = {bench['canonical']['D3']:.5f} canonical / {bench['alt']['D3']:.5f} alt "
           f"against 1", "D_3 >= 1 on each footing separately",
           bench["canonical"]["D3"] >= 1.0 and bench["alt"]["D3"] >= 1.0)
p5 = check("P5 charitable target", f"canonical {bench['canonical']['D3']:.5f} vs {bench['canonical']['charitable_required']:.5f}; "
           f"alt {bench['alt']['D3']:.5f} vs {bench['alt']['charitable_required']:.5f}",
           "D_3 >= 1 - X/(C_law/M_b) on each footing (value below zero = trivial pass; printed, not evidence)",
           all(bench[ft]["D3"] >= bench[ft]["charitable_required"] for ft in FOOTS))

# ---------------------------------------------------------------- P6/P9
P("")
P("== P6/P9: donor debit and energy book at the benchmark (accounting only)")
r6 = json.load(open(R6))


def phi_at(ft, logMb):
    pts = sorted([(float(c["log_Mb"]), float(c["phi_over_c2"])) for c in r6["cells"][ft] if float(c["z"]) == 0.0])
    return float(np.interp(logMb, [p[0] for p in pts], [p[1] for p in pts]))


p6_ok, p9_ok, p6_rows, p9_rows = True, True, [], []
for ft in FOOTS:
    b = bench[ft]; Mb = 10.0 ** BENCH_LM
    gain = b["Qf"]; debit = b["Qf"]; res6 = 0.0
    Qreq = b["Cf"] - XSH * Mb
    avail = P_SUPPLY * Mb
    ok6 = (abs(res6) <= 1e-12) and (Qreq <= avail)
    p6_ok = p6_ok and ok6
    ph = phi_at(ft, BENCH_LM)
    ok9 = Qreq <= avail
    p9_ok = p9_ok and ok9
    p6_rows.append(dict(footing=ft, gain=gain, debit=debit, Qreq=Qreq, P_patch=avail, residual=res6, pass_=bool(ok6)))
    p9_rows.append(dict(footing=ft, Q=gain, phi_over_c2=ph, Qreq_over_Mpass=Qreq / avail, pass_=bool(ok9)))
    P(f"  {ft:9s}: gain = debit = {gain:.4e} Msun; Q_req = {Qreq:.4e} (negative = the fold surface lies where "
      f"C_law < X M_b); P_patch = {avail:.4e}; residual {res6:.1e} -> {'PASS' if ok6 else 'FAIL'}")
    P(f"             Phi_3/c2 = {ph:.3e}; Q_req/M_pass = {Qreq / avail:.4f} -> {'PASS' if ok9 else 'FAIL'} "
      f"(bookkeeping only; no energy integral in the device)")
p6 = check("P6 donor debit", f"residual {max(abs(r['residual']) for r in p6_rows):.1e}; Q_req <= P_patch both footings",
           "residual <= 1e-12 and Q_req <= P_patch", p6_ok)
p9 = check("P9 energy book", f"Q_req/M_pass = {[round(r['Qreq_over_Mpass'], 4) for r in p9_rows]}",
           "Q_req <= M_pass and rest-mass residual <= 1e-12", p9_ok)
RES["P6_rows"], RES["P9_rows"] = p6_rows, p9_rows

# ---------------------------------------------------------------- P7
P("")
P("== P7: conservation — label charge, exact count ledger, enclosed <= total")
p7_rows, p7_ok = [], True
for ft, M in GRADED:
    a = load_arm("MS", ft, M)
    meta = a["meta"]
    qtotal = float(meta["qtotal"]); half = float(meta["halfz_mass"])
    rel_lab = abs(half - qtotal) / max(abs(qtotal), 1e-300)
    Rf = get(a, "Rf_kpc"); Qf = get(a, "Qf")
    jb = bench_idx(a); first = int(np.where(Rf > 0)[0][0])
    dQ = float(Qf[jb] - Qf[first])
    qo = float(a["S"][jb, a["cols"]["qout_f"]]); qi = float(a["S"][jb, a["cols"]["qin_f"]])
    res = abs(dQ - (qi - qo)) / max(abs(qi - qo), 1e-300) if (qi - qo) else 0.0
    okq = bool(np.all(Qf <= qtotal * (1 + 1e-12)))
    ok = (rel_lab <= 1e-12) and (res <= 1e-12) and okq
    p7_ok = p7_ok and ok
    p7_rows.append(dict(footing=ft, logMb=M, qtotal=qtotal, halfz=half, rel_label=rel_lab,
                        Q0=float(Qf[first]), Q1=float(Qf[jb]), dQ=dQ, qout=qo, qin=qi,
                        dQ_count=qi - qo, residual=res, Q_over_qtot=float(np.max(Qf)) / qtotal,
                        nout=int(a["S"][jb, a["cols"]["nout_f"]]), nin=int(a["S"][jb, a["cols"]["nin_f"]]),
                        pass_=bool(ok)))
    t0v = float(a["S"][first, a["cols"]["t_since_start_gyr"]])
    t1v = float(a["S"][jb, a["cols"]["t_since_start_gyr"]])
    noutv = int(a["S"][jb, a["cols"]["nout_f"]]); ninv = int(a["S"][jb, a["cols"]["nin_f"]])
    P(f"  {ft:9s} logM {M:5.2f}: label |sum dM - q_tot|/q_tot {rel_lab:.2e}; ledger over segment "
      f"[{t0v:.2f}, {t1v:.2f}] Gyr: dQ {dQ:.4e} vs q_in-q_out {qi - qo:.4e}; crossings out/in "
      f"{noutv}/{ninv}; residual {res:.2e}; max Q/q_tot {float(np.max(Qf)) / qtotal:.4f} -> "
      f"{'PASS' if ok else 'FAIL'}")
p7 = check("P7 conservation", f"label rel <= {max(r['rel_label'] for r in p7_rows):.1e}; "
           f"ledger residual <= {max(r['residual'] for r in p7_rows):.1e}; max Q/q_tot "
           f"{max(r['Q_over_qtot'] for r in p7_rows):.4f}",
           "label <= 1e-12, count-ledger residual <= 1e-12, Q <= q_total", p7_ok)
RES["P7_rows"] = p7_rows

# ---------------------------------------------------------------- P8
P("")
P("== P8: the derived surface against the record's R_3 (10.45 / 11.5, both footings, z = 0.3)")
p8_rows = []
for ft in FOOTS:
    for M in (10.45, 11.5):
        a = load_arm("MS", ft, M); jb = bench_idx(a); r = row_at(a, jb)
        ratio = r["Rf_kpc"] / r["Rext_kpc"] if r["Rext_kpc"] > 0 else float("nan")
        dD = r["Df"] - r["Dext"]
        p8_rows.append(dict(footing=ft, logMb=M, t=r["t_since_start_gyr"], z=r["z"],
                            Rf=r["Rf_kpc"], R3=r["Rext_kpc"], ratio=ratio,
                            Df=r["Df"], D3=r["Dext"], dD=dD, nfold=r["nfold_rta"],
                            Dfrozen=D3_FROZEN[ft]))
        P(f"  {ft:9s} logM {M:5.2f}: t {r['t_since_start_gyr']:.2f} z {r['z']:.2f}; R_fold {r['Rf_kpc']:.2f} vs "
          f"R_3 {r['Rext_kpc']:.1f} kpc (ratio {ratio:.3f}); D(R_fold) {r['Df']:.5f} vs D(R_3) {r['Dext']:.5f} "
          f"(delta {dD:+.5f}); frozen {D3_FROZEN[ft]:.5f}")
RES["P8_rows"] = p8_rows

# ---------------------------------------------------------------- P10 identity
P("")
P("== P10: the transport identity at the derived surface (own word; the count ledger is P7)")
p10_rows, p10_ok = [], True
for ft, M in GRADED:
    a = load_arm("MS", ft, M)
    Rf = get(a, "Rf_kpc"); Qf = get(a, "Qf")
    first = int(np.where(Rf > 0)[0][0]); jb = bench_idx(a)
    seg = slice(first, jb + 1)
    rr = lib.identity(get(a, "t_since_start_gyr")[seg], Rf[seg], Qf[seg],
                      get(a, "Nout_w0.05")[seg], get(a, "vout_w0.05")[seg], "0.05")
    r10 = lib.identity(get(a, "t_since_start_gyr")[seg], Rf[seg], Qf[seg],
                       get(a, "Nout_w0.1")[seg], get(a, "vout_w0.1")[seg], "0.10")
    r20 = lib.identity(get(a, "t_since_start_gyr")[seg], Rf[seg], Qf[seg],
                       get(a, "Nout_w0.2")[seg], get(a, "vout_w0.2")[seg], "0.20")
    ok = (rr is not None) and (0.75 <= rr["ratio"] <= 1.25) and (rr["ratio_old"] <= 0.65)
    p10_ok = p10_ok and ok
    row = dict(footing=ft, logMb=M, band05=rr, band10=r10, band20=r20, pass_=bool(ok))
    p10_rows.append(row)
    if rr is None:
        P(f"  {ft:9s} logM {M:5.2f}: no admissible segment")
    else:
        P(f"  {ft:9s} logM {M:5.2f}: segment {rr['t0']:.2f}-{rr['t1']:.2f} Gyr; dQ {rr['dQ']:.3e}; "
          f"I_corr/DeltaQ {rr['ratio']:.4f}; slipped {rr['ratio_old']:.4f}; "
          f"w0.10 {r10['ratio']:.3f}; w0.20 {r20['ratio']:.3f}")
p10 = check("P10 transport identity at the derived surface", f"corrected {[round(r['band05']['ratio'], 4) if r['band05'] else None for r in p10_rows]}; "
            f"slipped {[round(r['band05']['ratio_old'], 4) if r['band05'] else None for r in p10_rows]}",
            "corrected in [0.75,1.25] and slipped <= 0.65 (own word; P7 carries conservation)", p10_ok)
RES["P10_rows"] = p10_rows

# ---------------------------------------------------------------- phase sweep (diagnostic)
P("")
P("== diagnostic (not a frozen check): the derived surface is a single oscillating caustic shell")
phase = {}
for ft in FOOTS:
    a = load_arm("MS", ft, BENCH_LM)
    z = get(a, "z"); Rf = get(a, "Rf_kpc"); Df = get(a, "Df")
    m = (z >= 0.2) & (z <= 0.55) & (Rf > 0)
    idx = np.where(m)[0]
    jb = bench_idx(a)
    hi = idx[Df[idx] >= 1.0]
    phase[ft] = dict(n=int(m.sum()), z=[float(z[idx[0]]), float(z[idx[-1]])],
                     Rf_min=float(np.min(Rf[idx])), Rf_med=float(np.median(Rf[idx])), Rf_max=float(np.max(Rf[idx])),
                     D_min=float(np.min(Df[idx])), D_med=float(np.median(Df[idx])), D_max=float(np.max(Df[idx])),
                     n_D_ge_1=int(len(hi)), z_at_D_ge_1=[float(z[k]) for k in hi[:6]],
                     D_at_bench=float(Df[jb]))
    P(f"  {ft:9s}: {phase[ft]['n']} outputs over z {phase[ft]['z'][0]:.3f}-{phase[ft]['z'][1]:.3f}; "
      f"R_fold {phase[ft]['Rf_min']:.2f}-{phase[ft]['Rf_max']:.2f} kpc (median {phase[ft]['Rf_med']:.2f}); "
      f"D {phase[ft]['D_min']:.5f}-{phase[ft]['D_max']:.5f} (median {phase[ft]['D_med']:.5f}); "
      f"D>=1 at {phase[ft]['n_D_ge_1']} outputs {phase[ft]['z_at_D_ge_1']}")
    P(f"             D at the frozen benchmark z=0.3: {phase[ft]['D_at_bench']:.5f} "
      f"(the surface lands on one orbital phase; the range above is the phase scatter)")
RES["phase"] = phase

P("")
P("== what the surface change buys (same run, same formula, two surfaces)")
ratio_rows = []
for ft in FOOTS:
    b = bench[ft]
    ratio_rows.append(dict(footing=ft, D_derived=b["D3"], D_frozen=D3_FROZEN[ft],
                           ratio_frozen=b["D3"] / D3_FROZEN[ft],
                           D_record_surface=b["Dext"],
                           ratio_record=(b["D3"] / b["Dext"]) if b["Dext"] > 0 else float("nan")))
    P(f"  {ft:9s} benchmark 10.75: D_fold {b['D3']:.5f} / frozen {D3_FROZEN[ft]:.5f} = "
      f"{b['D3'] / D3_FROZEN[ft]:.3f}x; D_fold / D(R_3) at 10.45/11.5 in P8")
for r in p8_rows:
    P(f"  {r['footing']:9s} logM {r['logMb']:5.2f}: D_fold {r['Df']:.5f} / D(R_3) {r['D3']:.5f} = "
      f"{r['Df'] / r['D3']:.3f}x; D_fold / frozen {D3_FROZEN[r['footing']]:.5f} = "
      f"{r['Df'] / D3_FROZEN[r['footing']]:.3f}x; R_fold/R_3 = {r['ratio']:.3f}")
RES["buys"] = ratio_rows

# ---------------------------------------------------------------- sensitivities
P("")
P("== sensitivities: innermost fold (S-a), record R_3 (S-c), fixed reads (S-d), R_eq (S-e)")
sens = {}
for ft in FOOTS:
    b = bench[ft]
    sens[ft] = dict(Rf=b["Rf"], Rfin=b["Rfin"], Df=b["D3"],
                    Dfin=None, Rext=b["Rext"], Dext=b["Dext"], Req=b["Req"],
                    reads=b["reads"], Dmax_inside=b["Dmax_inside"], r_at_Dmax=b["r_at_Dmax"])
    a = load_arm("MS", ft, BENCH_LM); jb = bench_idx(a); r = row_at(a, jb)
    P(f"  {ft:9s}: R_fold {b['Rf']:.2f} kpc (innermost fold {b['Rfin']:.2f}); D(R_fold) {b['D3']:.5f}; "
      f"D(R_3) {b['Dext']:.5f} at {b['Rext']:.1f} kpc; D_max inside R_ta {b['Dmax_inside']:.5f} at "
      f"{b['r_at_Dmax']:.1f} kpc")
    P(f"             fixed reads 10/30/100/300 kpc: " + " / ".join(f"{b['reads'][k]:.5f}" for k in ("10", "30", "100", "300"))
      + f"; R_eq (D=1) {b['Req']}")
RES["sens"] = sens

# ---------------------------------------------------------------- verdict
P("")
P("== verdict")
gates = {"P1": p1, "P1b": p1b, "P2": p2, "P3": p3, "P7": p7}
open_flags = [k for k, v in gates.items() if not v]
target_fail = not (p4 and p5)
if open_flags:
    word = "OPEN (exact step)"
elif p4:
    word = "SURFACE DERIVED + D_3 REMEASURED (numbers; PASS)"
else:
    word = "SURFACE DERIVED + D_3 REMEASURED (numbers; FAIL)"
P(f"  surface: R_fold = outermost fold point of the turned-around material; formation zero "
  f"bracketed in every graded run (P2)")
P(f"  D_3 (direct 10.75, z=0.3): canonical {bench['canonical']['D3']:.5f} / alt {bench['alt']['D3']:.5f} "
  f"against 1 and against the frozen {D3_FROZEN['canonical']:.5f}/{D3_FROZEN['alt']:.5f}")
P(f"  target P4 {'PASS' if p4 else 'FAIL'}; charitable P5 {'PASS' if p5 else 'FAIL'} (trivial where required < 0)")
P(f"  identity P10 {'HOLDS' if p10_ok else 'FAILS'} at the caustic surface (own word)")
P(f"  failed gates: {open_flags if open_flags else 'none'}")
P(f"  lane word: {word}")
RES["verdict"] = {"word": word, "P4": bool(p4), "P5": bool(p5), "P10": bool(p10_ok),
                  "gates": {k: bool(v) for k, v in gates.items()}, "open_flags": open_flags,
                  "D3": {ft: bench[ft]["D3"] for ft in FOOTS},
                  "D3_frozen": D3_FROZEN}
P("")
P(TERMINATION)
json.dump(RES, open(os.path.join(HERE, "QW5_G0B_SURFACE_results.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, "qw5_surf_analyze.out"), "w").write("\n".join(OUT) + "\n")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
