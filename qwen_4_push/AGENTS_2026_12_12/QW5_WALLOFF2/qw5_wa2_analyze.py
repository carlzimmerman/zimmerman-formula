#!/usr/bin/env python3
"""QW5_WALLOFF2 / qw5_wa2_analyze.py

Applies FROZEN_CRITERIA.md sections 4-5 to the arm runs in `_scratch/`:
F1 (C2 capture), F2 (completion of the six graded cells), F3 (label charge,
barrier energy book, count ledger, the reported inter-reflection drift),
F4 (reflections/steps, consecutive-step re-hit fraction), F5 (per-shell turning
radii), the three-outcome word rule, and D_3 at the record's own R_3(t) surface
per footing (reported, not gated).

Writes `QW5_WALLOFF2_results.json` and `qw5_wa2_analyze.out`.

    python3 -B qw5_wa2_analyze.py

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
SCRATCH = os.path.join(HERE, "_scratch")
TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
               "pooled; adopts nothing; changes no gate word.")
FOOTS = ("canonical", "alt")
GRADED = (9.0, 10.45, 11.5)
BENCH_LM, BENCH_Z = 10.75, 0.3
D3_FROZEN = {"canonical": 0.08570, "alt": 0.07770}
MOVED_BAND = 0.05

OUT = []
RES = {"lane": "QW5_WALLOFF2", "script": "qw5_wa2_analyze.py", "criteria": "FROZEN_CRITERIA.md",
       "d3_frozen": D3_FROZEN, "moved_band": MOVED_BAND, "_termination": TERMINATION}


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


def load(arm, ft, M):
    p = os.path.join(SCRATCH, f"run_{arm}_{ft}_M{M:g}.json")
    if not os.path.exists(p):
        return None
    d = json.load(open(p))
    return dict(d=d, cols=cols_of(d), S=np.array(d["series"], float), meta=d["meta"],
                steps=d["steps"], wall_s=d["wall_s"])


def get(a, k):
    return a["S"][:, a["cols"][k]]


# ---------------------------------------------------------------- F1
c2p = os.path.join(HERE, "twins", "controls", "C2_algebra.out")
c2_txt = open(c2p).read() if os.path.exists(c2p) else ""
p1_c2 = "C2 ALL PASS = True" in c2_txt
P("== F1: the derivation (F1a-F1e), control C2")
P(f"  C2 algebra capture: {'present and PASS' if p1_c2 else 'MISSING or FAIL'}")
f1 = check("F1 derivation", f"C2 pass {p1_c2}; F1a-F1e stated", "all sympy residuals exactly 0", p1_c2)

# ---------------------------------------------------------------- the arm table
P("")
P("== the arms (all runs present in _scratch)")
P("arm    footing   logMb   steps      wall_s  stop            t_end_TU  z_end   r_min_kpc  turns    rehit  floor  multi  cand")
arm_rows = []
for arm in ("B", "MS", "FB", "FBD", "FD", "FBK", "FBX"):
    for ft in FOOTS:
        for M in (9.0,) if arm in ("B", "MS", "FD", "FBX") else GRADED:
            a = load(arm, ft, M)
            if a is None:
                continue
            m = a["meta"]
            ev = m.get("ev") or {}
            z = get(a, "z")
            row = dict(arm=arm, footing=ft, logMb=M, steps=a["steps"], wall_s=round(a["wall_s"], 1),
                       stop=m.get("stop"), t_end=float(a["S"][-1, 0]), z_end=float(z[-1]),
                       rmin=m.get("rmin"), turns=ev.get("turn", 0), rehit=ev.get("rehit", 0),
                       floor=ev.get("floor", 0), multi=ev.get("multi", 0), cand=ev.get("cand", 0),
                       ej=m.get("ej"), drift=m.get("drift"), qtotal=m.get("qtotal"))
            arm_rows.append(row)
            P(f"{arm:4s} {ft:9s} {M:5.2f} {a['steps']:10d} {a['wall_s']:7.0f} {str(m.get('stop')):15s} "
              f"{float(a['S'][-1, 0]):8.4f} {float(z[-1]):7.3f} {float(m.get('rmin')):10.3e} "
              f"{ev.get('turn', 0):8d} {ev.get('rehit', 0):6d} {ev.get('floor', 0):6d} {ev.get('multi', 0):6d} {ev.get('cand', 0):9d}")
RES["arms"] = arm_rows

# ---------------------------------------------------------------- F2
P("")
P("== F2: FB completes every graded cell (stop not a cap, r_min > 0, z_end <= 0.05)")
f2 = True
fb = {}
for ft in FOOTS:
    for M in GRADED:
        a = load("FB", ft, M)
        if a is None:
            P(f"  FB {ft:9s} M {M:5.2f}: MISSING")
            f2 = False
            continue
        fb[(ft, M)] = a
        z = get(a, "z")
        ok = (a["meta"].get("stop") is None) and (float(a["meta"].get("rmin", -1)) > 0) and float(z[-1]) <= 0.05
        f2 &= ok
        P(f"  FB {ft:9s} M {M:5.2f}: steps {a['steps']}, stop {a['meta'].get('stop')}, "
          f"r_min {float(a['meta'].get('rmin')):.3e} kpc, z_end {float(z[-1]):.4f} -> {'PASS' if ok else 'FAIL'}")
f2 = check("F2 completion", f"graded WB cells present {len(fb)}/6; all complete {bool(f2)}",
           "stop not NONFINITE_OR_RMIN / WALLCAP / STEPCAP; r_min > 0; z_end <= 0.05", f2)

# ---------------------------------------------------------------- F3
P("")
P("== F3: conservation (label charge, barrier energy book, exact count ledger)")
f3_rows, f3 = [], True
for (ft, M), a in fb.items():
    Mb = 10 ** M
    qrel = abs(float(a["meta"].get("qtotal", 0.0)) / (3375.0 * Mb) - 1.0)
    ej = a["meta"].get("ej") or {}
    ejmax = float(ej.get("max", 0.0))
    dr = a["meta"].get("drift") or {}
    Q = get(a, "Qext"); R = get(a, "Rext_kpc")
    qo, qi = get(a, "qout_ext"), get(a, "qin_ext")
    idx = np.where(R > 0)[0]
    j0 = int(idx[0]) if len(idx) else 0
    dQ = float(Q[-1] - Q[j0])
    dn = float((qi[-1] - qo[-1]) - (qi[j0] - qo[j0]))
    res = abs(dQ - dn) / max(abs(dn), 1e-300) if dn else 0.0
    ok = (qrel <= 1e-12) and (ejmax <= 1e-10) and (res <= 1e-12) and (float(Q[-1]) <= float(a["meta"].get("qtotal", 0.0)) * (1 + 1e-12))
    f3 &= ok
    f3_rows.append(dict(footing=ft, logMb=M, qtotal_over_3375Mb=1.0 + qrel, ej_n=int(ej.get("n", 0)),
                        ej_max=ejmax, ej_median=float(ej.get("median", 0.0)), floor=int((a["meta"].get("ev") or {}).get("floor", 0)),
                        drift_n=int(dr.get("n", 0)), drift_median=float(dr.get("median", 0.0)), drift_max=float(dr.get("max", 0.0)),
                        Q_at_surface_start=float(Q[j0]), Qend=float(Q[-1]), dQ=dQ, dQ_count=dn,
                        residual=res, pass_=bool(ok)))
    P(f"  FB {ft:9s} M {M:5.2f}: qtotal/(3375 M_b)-1 {qrel:.2e}; barrier n {int(ej.get('n', 0))}, "
      f"max |dE|/|E| {ejmax:.2e}, median {float(ej.get('median', 0.0)):.2e}; floor {int((a['meta'].get('ev') or {}).get('floor', 0))}; "
      f"inter-reflection drift n {int(dr.get('n', 0))} median {float(dr.get('median', 0.0)):.2e} max {float(dr.get('max', 0.0)):.2e}; "
      f"Q(surface start) {float(Q[j0]):.4e}, Q(end) {float(Q[-1]):.4e}; ledger out/in {qo[-1]:.0f}/{qi[-1]:.0f}; "
      f"DeltaQ {dQ:.4e}; residual {res:.2e} -> {'PASS' if ok else 'FAIL'}")
f3 = bool(f3) and len(f3_rows) == 6
f3 = check("F3 conservation", f"{len(f3_rows)} graded FB cells; max ledger residual "
           f"{max([r['residual'] for r in f3_rows] or [float('nan')]):.2e}; max barrier jump "
           f"{max([r['ej_max'] for r in f3_rows] or [float('nan')]):.2e}",
           "|qtotal/(3375 Mb) - 1| <= 1e-12; |dE| <= 1e-10|E| per reflection; ledger residual <= 1e-12", f3)
RES["F3_rows"] = f3_rows

# ---------------------------------------------------------------- F4
P("")
P("== F4: no pinning (reflections/steps < 1.0; consecutive-step re-hit fraction < 0.05)")
f4_rows, f4 = [], True
for (ft, M), a in fb.items():
    ev = a["meta"].get("ev") or {}
    n, st, rh = int(ev.get("turn", 0)), int(a["steps"]), int(ev.get("rehit", 0))
    rps = n / max(st, 1)
    frac = rh / max(n, 1)
    ok = (rps < 1.0) and (frac < 0.05)
    f4 &= ok
    f4_rows.append(dict(footing=ft, logMb=M, reflections=n, steps=st, refl_per_step=rps,
                        rehit=rh, rehit_fraction=frac, pass_=bool(ok)))
    P(f"  FB {ft:9s} M {M:5.2f}: reflections {n}, steps {st}, reflections/step {rps:.4f}, "
      f"consecutive-step re-hits {rh} (fraction {frac:.2e}) -> {'PASS' if ok else 'FAIL'}")
f4 = bool(f4) and len(f4_rows) == 6
f4 = check("F4 no pinning", f"{len(f4_rows)} graded FB cells; max reflections/step "
           f"{max([r['refl_per_step'] for r in f4_rows] or [float('nan')]):.4f}; max re-hit fraction "
           f"{max([r['rehit_fraction'] for r in f4_rows] or [float('nan')]):.2e}",
           "reflections/steps < 1.0 and consecutive-step re-hit fraction < 0.05", f4)
RES["F4_rows"] = f4_rows

# ---------------------------------------------------------------- F5
P("")
P("== F5: the turning radii, per shell (the FBD diagnostic arm, same physics as FB)")
f5_rows = []
TURNS_OUT = ["QW5_WALLOFF2 — per-shell turning radii (F5), the FBD diagnostic arm",
             "columns: shell, m (Msun), r_Q (kpc), r_t (kpc), r_t/r_Q, E ((km/s)^2), r (kpc), v (km/s), floor",
             "r_t/r_Q = 1.000000 means the F1d root sits within 1e-9 of r_Q (no representable root above",
             "the branch point); the reflection is then applied at r_te = 1.001 r_Q. r_te is printed too.", ""]
for ft in FOOTS:
    for M in GRADED:
        a = load("FBD", ft, M)
        if a is None:
            P(f"  FBD {ft:9s} M {M:5.2f}: missing")
            continue
        tt = a["meta"].get("turns") or []
        for sn in tt[:2]:
            rows = sn.get("rows") or []
            if not rows:
                continue
            rr = np.array([x[3] / x[2] for x in rows], float)
            rr = rr[np.isfinite(rr)]
            rte = [max(x[3], 1.001 * x[2]) for x in rows]
            rec = dict(footing=ft, logMb=M, z=sn["z"], t=sn["t"], n=len(rows), thr=sn.get("thr"),
                       rt_over_rQ_min=float(rr.min()) if len(rr) else None,
                       rt_over_rQ_median=float(np.median(rr)) if len(rr) else None,
                       rt_over_rQ_max=float(rr.max()) if len(rr) else None,
                       floor=int(sum(int(x[8]) for x in rows)),
                       shells=[dict(shell=x[0], m_Msun=x[1], rQ_kpc=x[2], rt_kpc=x[3], rt_over_rQ=x[4],
                                    E=x[5], r_kpc=x[6], v_kms=x[7], floor=x[8], rte_kpc=rte[k])
                               for k, x in enumerate(rows[:120])])
            f5_rows.append(rec)
            P(f"  FBD {ft:9s} M {M:5.2f} z {sn['z']:.3f} (thr {sn.get('thr')}): {len(rows)} shells; "
              f"r_t/r_Q min {rec['rt_over_rQ_min']:.6f}, median {rec['rt_over_rQ_median']:.6f}, "
              f"max {rec['rt_over_rQ_max']:.6f}; floor shells {rec['floor']}")
            P("    shell      m_Msun       r_Q(kpc)      r_t(kpc)   r_t/r_Q      r_te(kpc)        E(km/s)^2     r(kpc)      v(km/s) floor")
            for k, x in enumerate(rows[:12]):
                P(f"    {x[0]:6d} {x[1]:12.4e} {x[2]:12.5e} {x[3]:12.5e} {x[4]:9.6f} {rte[k]:12.5e} "
                  f"{x[5]:14.5e} {x[6]:11.5e} {x[7]:11.5e} {x[8]:5d}")
            TURNS_OUT.append(f"== {ft} log M_b = {M:g}, z = {sn['z']:.3f} (t = {sn['t']:.6f} TU), "
                             f"{len(rows)} innermost shells (thr {sn.get('thr')})")
            for k, x in enumerate(rows):
                TURNS_OUT.append(f"{x[0]:6d} {x[1]:12.4e} {x[2]:12.5e} {x[3]:12.5e} {x[4]:10.6f} "
                                 f"{rte[k]:12.5e} {x[5]:14.5e} {x[6]:11.5e} {x[7]:11.5e} {x[8]:5d}")
            TURNS_OUT.append("")
f5 = check("F5 turning radii printed", f"{len(f5_rows)} snapshot tables, {sum(r['n'] for r in f5_rows)} shell rows",
           "per-shell m, r_Q, r_t, r_t/r_Q, E, floor flag at every graded cell", len(f5_rows) >= 12)
RES["F5"] = f5_rows
open(os.path.join(HERE, "qw5_wa2_turns.out"), "w").write("\n".join(TURNS_OUT) + "\n" + TERMINATION + "\n")

# ---------------------------------------------------------------- D6-equivalent: the device wall vs the full-force turn (twin T1)
P("")
P("== the device wall restored (FBX, twin T1's arm): the full-force first integral at each wall reflection")
t1_rows = []
for ft in FOOTS:
    a = load("FBX", ft, 10.45)
    if a is None:
        P(f"  FBX {ft}: missing")
        continue
    ej = a["meta"].get("ej") or {}
    t1_rows.append(dict(footing=ft, n=int(ej.get("n", 0)), median=float(ej.get("median", 0.0)),
                        max=float(ej.get("max", 0.0)), steps=a["steps"], stop=a["meta"].get("stop"),
                        turns=(a["meta"].get("ev") or {}).get("turn", 0)))
    P(f"  FBX {ft:9s} M 10.45: steps {a['steps']}, stop {a['meta'].get('stop')}, wall reflections "
      f"{int(ej.get('n', 0))}, |dE_full|/|E_full| median {float(ej.get('median', 0.0)):.3e}, "
      f"max {float(ej.get('max', 0.0)):.3e}")
RES["T1_FBX"] = t1_rows

# ---------------------------------------------------------------- D_3 (reported, not gated)
P("")
P("== D_3 (reported, not gated): QW4's bilinear bench over 9 / 10.45 / 11.5 at log M_b 10.75, z 0.3")
COS_MASSES = (9.0, 10.45, 11.5)
P("  per-run cells at the record's surface (Dext, Cext/M_b) at z ~ 0, 0.3, 2.2:")
d3_cells = {}
for ft in FOOTS:
    for M in COS_MASSES:
        a = fb.get((ft, M))
        if a is None:
            P(f"    FB {ft:9s} M {M:5.2f}: no completed run")
            continue
        z = get(a, "z")
        vals = []
        cell = {}
        for zt in (0.0, 0.3, 2.2):
            j = int(np.argmin(np.abs(z - zt)))
            vals.append(f"z~{zt:g}: D {float(get(a, 'Dext')[j]):.5f} (at z {float(z[j]):.3f}"
                        f"{'' if abs(float(z[j]) - zt) <= 0.05 else ', NOT AT THIS z'}), "
                        f"C/M_b {float(get(a, 'Cext')[j] / 10 ** M):.4f}")
            cell[f"{zt:g}"] = dict(z=float(z[j]), D=float(get(a, "Dext")[j]),
                                    C_over_Mb=float(get(a, "Cext")[j] / 10 ** M),
                                    Q=float(get(a, "Qext")[j]), R_surface=float(get(a, "Rext_kpc")[j]),
                                    at_z=bool(abs(float(z[j]) - zt) <= 0.05),
                                    z_end=float(z[-1]), stop=(a["meta"].get("stop") or "None"))
        d3_cells.setdefault(ft, {})[f"{M:g}"] = cell
        P(f"    FB {ft:9s} M {M:5.2f}: " + "; ".join(vals))
RES["D3_cells"] = d3_cells


def cells_of(ft):
    out = {}
    for M in COS_MASSES:
        a = fb.get((ft, M))
        if a is None:
            return None
        z = get(a, "z")
        if float(np.min(z)) > 0.05:
            return None
        for zt in (0.0, 2.2):
            j = int(np.argmin(np.abs(z - zt)))
            out[(M, zt)] = (float(get(a, "Dext")[j]), float(get(a, "Cext")[j] / 10 ** M),
                            float(get(a, "Qext")[j]), float(z[j]))
    return out


def bench_from(cells):
    xs = np.array([9.0, 10.45, 11.5])

    def interp(zt):
        ys = np.array([cells[(m, zt)][0] for m in xs])
        cs = np.array([cells[(m, zt)][1] for m in xs])
        return float(np.interp(BENCH_LM, xs, ys)), float(np.interp(BENCH_LM, xs, cs))
    d0, c0 = interp(0.0)
    d22, c22 = interp(2.2)
    w = (BENCH_Z - 0.0) / (2.2 - 0.0)
    return dict(logMb=BENCH_LM, z=BENCH_Z, D3=(1 - w) * d0 + w * d22,
                C_over_Mb=(1 - w) * c0 + w * c22, D3_z0=d0, C_z0=c0, D3_z22=d22, C_z22=c22)


bench = {}
for ft in FOOTS:
    cells = cells_of(ft)
    if cells is None:
        P(f"  {ft:9s}: a graded FB cell is missing — bench not formable")
        bench[ft] = None
        continue
    b = bench_from(cells)
    delta = abs(b["D3"] - D3_FROZEN[ft]) / D3_FROZEN[ft]
    b["delta_vs_frozen"] = delta
    b["moved"] = delta >= MOVED_BAND
    b["target_pass"] = b["D3"] >= 1.0
    bench[ft] = b
    P(f"  {ft:9s}: D_3(bench) = {b['D3']:.5f} (frozen {D3_FROZEN[ft]:.5f}; delta {delta:.3%}); "
      f"C_law/M_b = {b['C_over_Mb']:.4f}; z=0 {b['D3_z0']:.5f}, z=2.2 {b['D3_z22']:.5f}")
    P(f"            target D_3 >= 1: {'PASS' if b['target_pass'] else 'FAIL'} "
      f"(shortfall {1.0 / b['D3']:.2f}x); MOVED band {MOVED_BAND:.0%}: {'MOVED' if b['moved'] else 'UNCHANGED'}")
RES["D3_bench"] = bench

# ---------------------------------------------------------------- the word rule (section 5, verbatim)
P("")
P("== the frozen decision rule (FROZEN_CRITERIA section 5, verbatim)")
heavy_complete = all((fb.get((ft, M)) is not None
                      and fb[(ft, M)]["meta"].get("stop") is None
                      and float(get(fb[(ft, M)], "z")[-1]) <= 0.05) for ft in FOOTS for M in (10.45, 11.5))
m9_complete = all((fb.get((ft, 9.0)) is not None
                   and fb[(ft, 9.0)]["meta"].get("stop") is None
                   and float(get(fb[(ft, 9.0)], "z")[-1]) <= 0.05) for ft in FOOTS)
if f1 and f2 and f3 and f4 and f5 and m9_complete:
    word = "TERMINATION CURED + D_3 REMEASURED (numbers)"
elif f1 and all(not heavy_complete for _ in (0,)) and not any(
        fb.get((ft, M)) is not None and fb[(ft, M)]["meta"].get("stop") is None for ft in FOOTS for M in (10.45, 11.5)):
    word = "NO-GO (named family)"
else:
    word = "OPEN (exact step)"
P(f"  F1 {f1}, F2 {f2}, F3 {f3}, F4 {f4}, F5 {f5}; heavy cells complete {heavy_complete}; M9 cells complete {m9_complete}")
P(f"  WORD: {word}")
RES["word"] = word
RES["F1"], RES["F2"], RES["F3"], RES["F4"], RES["F5"] = bool(f1), bool(f2), bool(f3), bool(f4), bool(f5)
RES["heavy_complete"], RES["m9_complete"] = bool(heavy_complete), bool(m9_complete)

json.dump(RES, open(os.path.join(HERE, "QW5_WALLOFF2_results.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, "qw5_wa2_analyze.out"), "w").write(
    "QW5_WALLOFF2 — analysis capture (arms, F1-F5, conservation, D_3)\n\n"
    + "\n".join(OUT) + "\n\n" + TERMINATION + "\n")
P("")
P("wrote QW5_WALLOFF2_results.json and qw5_wa2_analyze.out")
P(TERMINATION)
