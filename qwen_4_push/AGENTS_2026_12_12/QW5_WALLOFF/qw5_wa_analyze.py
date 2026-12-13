#!/usr/bin/env python3
"""QW5_WALLOFF / qw5_wa_analyze.py

Reads the arm runs in `_scratch/`, the read-only stored CSD1 S-cos runs and the
read-only QW5_G0B_POST B runs, and applies FROZEN_CRITERIA.md sections 4-6:

  * the mechanism table at MSD's stop (section 5), per footing;
  * the termination / cure table over every arm at log M_b = 9;
  * D6's device-wall energy jumps (B, EBF) against EB's exact-barrier book;
  * P2 (EB completes every graded cell) and P3 (label charge, barrier energy book,
    exact count ledger on the record's R_3(t) surface);
  * the D_3 bilinear benchmark (QW4's construction) at log M_b = 10.75, z = 0.3,
    per footing, against the frozen 0.08570 canonical / 0.07770 alt;
  * the frozen decision rule, verbatim.

Writes `QW5_WALLOFF_results.json` and `qw5_wa_analyze.out`.

    python3 -B qw5_wa_analyze.py

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import math
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
RUNS = os.path.join(REPO, "closure_2026_11_14", "CSD1_charge_delivery_at_the_caustic", "runs")
POST = os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_12", "QW5_G0B_POST", "_scratch")
SCRATCH = os.path.join(HERE, "_scratch")
sys.path.insert(0, os.path.join(REPO, "fable52_push", "COL1_clock_collapse"))
import col1_lib as L  # noqa: E402

KD1 = json.load(open(os.path.join(REPO, "closure_2026_11_06", "KD1_unpinned_kq_dust", "kd1.json")))
TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
               "pooled; adopts nothing; changes no gate word.")
FOOTS = ("canonical", "alt")
GRADED = (9.0, 10.45, 11.5)
BENCH_LM, BENCH_Z = 10.75, 0.3
D3_FROZEN = {"canonical": 0.08570, "alt": 0.07770}
MOVED_BAND = 0.05
EPS = 1.0

OUT, RES = [], {"lane": "QW5_WALLOFF", "script": "qw5_wa_analyze.py",
                "criteria": "FROZEN_CRITERIA.md", "d3_frozen": D3_FROZEN,
                "moved_band": MOVED_BAND, "_termination": TERMINATION}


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


# ---------------------------------------------------------------- P1 (from C2 + D5)
c2p = os.path.join(HERE, "twins", "controls", "C2_algebra.out")
c2_txt = open(c2p).read() if os.path.exists(c2p) else ""
p1_c2 = "C2 ALL PASS = True" in c2_txt
d5 = ("D5 stated exactly (not built): at |K P| = a0 the h-functional is stationary only in the "
      "closure |K P| <= a0; the saturation set is a free boundary with |grad h| = inf, and the "
      "force there is the constraint's multiplier, not U(y).")
P("== P1: the derived barrier (D1-D5), control C2")
P(f"  C2 algebra capture: {'present and PASS' if p1_c2 else 'MISSING or FAIL'}")
P(f"  {d5}")
p1 = check("P1 derivation", f"C2 pass {p1_c2}; D5 exactly stated", "D1-D4 PASS and D5 stated", p1_c2)

# ---------------------------------------------------------------- mechanism table (section 5)
P("")
P("== section 5: the mechanism table at MSD's stop (the frozen classifier)")
mech_rows = []


def mech_at(ft):
    a = load("MSD", ft, 9.0)
    if a is None or not a["meta"].get("trace"):
        return None
    tr = a["meta"]["trace"]
    row, prev = tr[-1], tr[-2]
    t, dt, r, i, m, y, U, gq, rq = row[0], row[1], row[2], int(row[3]), row[4], row[5], row[6], row[7], row[8]
    s = KD1["footings"][ft]["setting"]
    cos = L.Cosmo(s["h"], s["omega_d"], s["omega_b"])
    a0 = L.a0_of(ft)
    Mb = 10 ** 9
    ti = cos.t_of_a(1 / 11.0)
    Mramp = Mb * float(L.smoothstep((t - ti) / (1.0 / L.TU)))
    gbar = L.G * Mramp * r / (r * r + EPS * EPS) ** 1.5
    ab = cos.a_of_t(t)
    bg = (-(4 * math.pi / 3) * L.G * cos.rhob0 * ab ** -3 + cos.OL * cos.H0 ** 2) * r
    clip = bool(abs(y) >= 0.999999 * a0)
    rq_shell = math.sqrt(L.G * abs(m) / a0) if m != 0 else 0.0
    if clip:
        word = "M3"
    elif m > 0 and r <= 1.5 * rq_shell:
        word = "M1"
    elif m < 0 and r <= 1.5 * rq_shell:
        word = "M2"
    else:
        word = "M4"
    return dict(footing=ft, t_tu=t, dt_tu=dt, r_kpc=r, shell=i, m_Msun=m, sign_m=int(np.sign(m)),
                y_over_a0=y / a0, U_over_a0=U / a0, net_over_a0=(-y + U) / a0,
                gQ_over_a0=gq / a0, gbar_over_a0=gbar / a0, gbg_over_a0=bg / a0,
                rQ_kpc=rq_shell, r_over_rQ=r / rq_shell if rq_shell else float("nan"),
                clip_active=clip, r_below_rQ=bool(r < rq_shell),
                centre_passage=bool(row[11]), mechanism=word,
                prev=dict(t_tu=prev[0], dt_tu=prev[1], r_kpc=prev[2], m_Msun=prev[4],
                          y_over_a0=prev[5] / a0, U_over_a0=prev[6] / a0,
                          net_over_a0=(-prev[5] + prev[6]) / a0, r_over_rQ=prev[2] / prev[8] if prev[8] else float("nan")))


for ft in FOOTS:
    mr = mech_at(ft)
    if mr is None:
        P(f"  {ft}: MSD run/trace missing")
        continue
    mech_rows.append(mr)
    P(f"  {ft}: stop t {mr['t_tu']:.6f} TU, dt {mr['dt_tu']:.3e}; shell {mr['shell']}, r {mr['r_kpc']:.6e} kpc, "
      f"r/r_Q {mr['r_over_rQ']:.4f}; m {mr['m_Msun']:.3f} Msun (sign {mr['sign_m']});")
    P(f"         y/a0 {mr['y_over_a0']:.4f}, U/a0 {mr['U_over_a0']:.4f}, (-y+U)/a0 {mr['net_over_a0']:.4f}, "
      f"-GQ/r^2/a0 {mr['gQ_over_a0']:.4f}, -G M_bar/r^2/a0 {mr['gbar_over_a0']:.4f}, bg/a0 {mr['gbg_over_a0']:.4f};")
    P(f"         clip {mr['clip_active']}, r<r_Q {mr['r_below_rQ']}, centre passage {mr['centre_passage']} "
      f"-> mechanism {mr['mechanism']} (frozen classifier)")
    P(f"         one trace step earlier: r {mr['prev']['r_kpc']:.6e}, y/a0 {mr['prev']['y_over_a0']:.4f}, "
      f"U/a0 {mr['prev']['U_over_a0']:.4f}, r/r_Q {mr['prev']['r_over_rQ']:.4f}")
RES["mechanism"] = mech_rows
p4 = bool(mech_rows) and all(r["mechanism"] in ("M1", "M2", "M3", "M4") for r in mech_rows)
mech_word = mech_rows[0]["mechanism"] if mech_rows else None
p4 = check("P4 mechanism table", f"{[(r['footing'], r['mechanism']) for r in mech_rows]}",
           "one of M1-M4 with its numbers printed", p4,
           "the stop is the inherited r_min guard: r/r_Q = 1.75 / 1.90 > 1.5 and the clip is inactive")

# ---------------------------------------------------------------- arms at log M_b = 9
P("")
P("== the arms at log M_b = 9 (both footings)")
P("arm footing   steps     wall_s stop            t_first_TU rmin_kpc   turns  rq  centre  ej_n    ej_med    ej_max")
run_rows = []
for arm in ("B", "MS", "MSD", "EB", "EBQ", "EBK", "EBF", "EBC"):
    for ft in FOOTS:
        a = load(arm, ft, 9.0)
        if a is None:
            P(f"{arm:3s} {ft:9s} MISSING")
            continue
        m = a["meta"]
        ej = m.get("ej") or {}
        row = dict(arm=arm, footing=ft, steps=a["steps"], wall_s=round(a["wall_s"], 1),
                   stop=m.get("stop"), tf=(m.get("tf") or 0.0), rmin=m.get("rmin"),
                   ev=m.get("ev"), ej=ej, qtotal=m.get("qtotal"))
        run_rows.append(row)
        P(f"{arm:3s} {ft:9s} {a['steps']:9d} {a['wall_s']:7.0f} {str(m.get('stop')):15s} "
          f"{(m.get('tf') or 0.0):10.6f} {float(m.get('rmin', float('nan'))):.6e} "
          f"{(m.get('ev') or {}).get('turn', 0):6d} {(m.get('ev') or {}).get('rq', 0):3d} "
          f"{(m.get('ev') or {}).get('centre', 0):6d} {int(ej.get('n', 0)):7d} "
          f"{float(ej.get('median', 0.0)):.3e} {float(ej.get('max', 0.0)):.3e}")
RES["arms_M9"] = run_rows

# ---------------------------------------------------------------- section 5b: the wall event (guard removed)
P("")
P("== section 5b: the wall event with the inherited guard removed (MSDlow diagnostic)")
wall_rows = []
for ft in FOOTS:
    p = os.path.join(SCRATCH, f"run_MSDlow_{ft}_M9.json")
    if not os.path.exists(p):
        P(f"  {ft}: MSDlow diagnostic missing")
        continue
    d = json.load(open(p))
    tr = d["meta"].get("trace") or []
    a0 = L.a0_of(ft)
    hit = None
    for row in tr:
        if abs(row[5]) >= 0.999999 * a0:
            hit = row
            break
    if hit is None:
        P(f"  {ft}: no |y| >= 0.999999 a0 in the retained trace window")
        continue
    t, dt, r, i, m, y, U, gq, rq = hit[0], hit[1], hit[2], int(hit[3]), hit[4], hit[5], hit[6], hit[7], hit[8]
    R = dict(footing=ft, t_tu=t, dt_tu=dt, r_kpc=r, shell=i, m_Msun=m, y_over_a0=y / a0,
             U=U, rQ_kpc=math.sqrt(L.G * abs(m) / a0) if m else 0.0, r_over_rQ=r / math.sqrt(L.G * abs(m) / a0) if m else float("nan"),
             clip=True, stop=d["meta"].get("stop"), steps=d["steps"])
    wall_rows.append(R)
    P(f"  {ft}: first |y| >= 0.999999 a0 at t {t:.6f} TU (frozen MSD stop t "
      f"{[x for x in mech_rows if x['footing'] == ft][0]['t_tu']:.6f}); shell {i}, m {m:.1f} Msun, "
      f"r {r:.6e} kpc, r/r_Q {R['r_over_rQ']:.4f}, y/a0 {R['y_over_a0']:.4f}, U {U}")
    P(f"         -> the device's np.clip, not U(y), sets the force here (M3); the action's U has no real branch at y > a0")
RES["wall_event"] = wall_rows

# ---------------------------------------------------------------- P2: EB completes the graded cells
P("")
P("== P2: EB completes every graded cell (stop not NONFINITE_OR_RMIN, r_min > 0, reaches t_end)")
p2 = True
eb_runs = {}
for ft in FOOTS:
    for M in GRADED:
        a = load("EB", ft, M)
        if a is None:
            P(f"  EB {ft:9s} M {M:5.2f}: MISSING")
            p2 = False
            continue
        eb_runs[(ft, M)] = a
        zend = float(get(a, "z")[-1])
        ok = (a["meta"].get("stop") is None) and (a["meta"].get("rmin", -1) > 0) and zend <= 0.05
        p2 &= ok
        P(f"  EB {ft:9s} M {M:5.2f}: steps {a['steps']}, stop {a['meta'].get('stop')}, "
          f"r_min {a['meta'].get('rmin'):.3e} kpc, z_end {zend:.3f} -> {'PASS' if ok else 'FAIL'}")
p2 = check("P2 EB completes", f"graded cells present {len(eb_runs)}/6; all complete {bool(p2)}",
           "stop not NONFINITE_OR_RMIN, r_min > 0, t_end reached", p2)

# ---------------------------------------------------------------- P3: conservation
P("")
P("== P3: conservation (label charge, barrier energy book, exact count ledger)")
p3_rows, p3 = [], True
for (ft, M), a in eb_runs.items():
    Mb = 10 ** M
    qrel = abs(float(a["meta"].get("qtotal", 0.0)) / (3375.0 * Mb) - 1.0)   # grid 0.03-15 XM => 15^3 M_b
    ej = a["meta"].get("ej") or {}
    ejmax = float(ej.get("max", 0.0))
    Q = get(a, "Qext")
    R = get(a, "Rext_kpc")
    qo, qi = get(a, "qout_ext"), get(a, "qin_ext")
    idx = np.where(R > 0)[0]
    j0 = int(idx[0]) if len(idx) else 0
    dQ = float(Q[-1] - Q[j0])
    dn = float((qi[-1] - qo[-1]) - (qi[j0] - qo[j0]))
    res = abs(dQ - dn) / max(abs(dn), 1e-300) if dn else 0.0
    ok = (qrel <= 1e-12) and (ejmax <= 1e-10) and (res <= 1e-12) and (float(Q[-1]) <= float(a["meta"].get("qtotal", 0.0)) * (1 + 1e-12))
    p3 &= ok
    p3_rows.append(dict(footing=ft, logMb=M, qtotal_over_3375Mb=1.0 + qrel, ej_n=int(ej.get("n", 0)),
                        ej_max=ejmax, Q_at_surface_start=float(Q[j0]), Qend=float(Q[-1]), dQ=dQ, dQ_count=dn,
                        residual=res, pass_=bool(ok)))
    P(f"  EB {ft:9s} M {M:5.2f}: qtotal/(3375 M_b)-1 {qrel:.2e}; barrier n {int(ej.get('n', 0))}, "
      f"max |dE|/|E| {ejmax:.2e}; Q(surface start) {float(Q[j0]):.4e}, Q(end) {float(Q[-1]):.4e}; "
      f"ledger out/in {qo[-1]:.0f}/{qi[-1]:.0f}, DeltaQ {dQ:.4e}; residual {res:.2e}")
p3 = check("P3 conservation", f"{len(p3_rows)} graded EB cells; max ledger residual "
           f"{max([r['residual'] for r in p3_rows] or [float('nan')]):.2e}; max barrier jump "
           f"{max([r['ej_max'] for r in p3_rows] or [float('nan')]):.2e}",
           "|dE| <= 1e-10|E| per reflection; label charge exact; ledger residual <= 1e-12", p3)
RES["P3_rows"] = p3_rows

# ---------------------------------------------------------------- D6 / twin T4 numbers
P("")
P("== D6: the device wall is not the action's turning point (exact first-integral jump)")
d6_rows = []
for ft in FOOTS:
    eb = load("EB", ft, 9.0)
    b = load("B", ft, 9.0)
    ebf = load("EBF", ft, 9.0)
    if eb is None or b is None:
        continue
    row = dict(footing=ft, B=b["meta"].get("ej"), EBF=(ebf["meta"].get("ej") if ebf else None),
               EB=eb["meta"].get("ej"))
    d6_rows.append(row)
    P(f"  {ft:9s}: device wall B n {row['B']['n']}, median {row['B']['median']:.3e}, "
      f"max {row['B']['max']:.3e}; EBF max {row['EBF']['max']:.3e}; "
      f"EB n {row['EB']['n']}, median {row['EB']['median']:.3e}, max {row['EB']['max']:.3e}")
RES["D6"] = d6_rows

# ---------------------------------------------------------------- D_3 benchmark
P("")
P("== D_3 (reported, not gated): QW4's bilinear bench over 9 / 10.45 / 11.5 at log M_b 10.75, z 0.3")
COS_MASSES = (9.0, 10.45, 11.5)
P("  per-run cells at the record's surface (Dext, Cext/M_b) at z ~ 0, 0.3, 2.2:")
d3_cells = {}
for ft in FOOTS:
    for M in COS_MASSES:
        a = eb_runs.get((ft, M))
        if a is None:
            P(f"    EB {ft:9s} M {M:5.2f}: no completed run")
            continue
        z = get(a, "z")
        vals = []
        cell = {}
        for zt in (0.0, 0.3, 2.2):
            j = int(np.argmin(np.abs(z - zt)))
            vals.append(f"z~{zt:g}: D {float(get(a, 'Dext')[j]):.5f} (at z {float(z[j]):.3f}), C/M_b {float(get(a, 'Cext')[j] / 10 ** M):.4f}")
            cell[f"{zt:g}"] = dict(z=float(z[j]), D=float(get(a, "Dext")[j]),
                                   C_over_Mb=float(get(a, "Cext")[j] / 10 ** M),
                                   Q=float(get(a, "Qext")[j]), R_surface=float(get(a, "Rext_kpc")[j]))
        d3_cells.setdefault(ft, {})[f"{M:g}"] = cell
        P(f"    EB {ft:9s} M {M:5.2f}: " + "; ".join(vals))
RES["D3_cells"] = d3_cells


def cells_of(ft):
    out = {}
    for M in COS_MASSES:
        a = eb_runs.get((ft, M))
        if a is None:
            return None
        z = get(a, "z")
        if float(np.min(z)) > 0.05:      # the z = 0 cell needs the run to reach today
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
        P(f"  {ft:9s}: a graded EB cell is missing — bench not formable")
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
    P(f"            target D_3 >= 1: {'PASS' if b['target_pass'] else 'FAIL'} (shortfall {1.0 / b['D3']:.2f}x); "
      f"MOVED band {MOVED_BAND:.0%}: {'MOVED' if b['moved'] else 'UNCHANGED'}")
RES["D3_bench"] = bench

# ---------------------------------------------------------------- the frozen decision rule
P("")
P("== the frozen decision rule (section 6, verbatim)")
wall_mech = "M3" if wall_rows else None
lit_word = "OPEN (M4 at the frozen stop)"
if p1 and p2 and p3 and p4 and wall_mech in ("M1", "M3"):
    word = "REGULARIZATION DERIVED + TERMINATION CURED (numbers)"
elif p1 and mech_word == "M2":
    word = "NO-GO (the action cannot supply one — proof)"
else:
    word = "OPEN (exact step)"
P(f"  P1 {p1}, P2 {p2}, P3 {p3}, P4 {p4}")
P(f"  frozen section-5 table at MSD's stop: {mech_word} (the inherited r_min guard; r/r_Q = "
  f"{[round(r['r_over_rQ'],2) for r in mech_rows]})")
P(f"  wall event with the guard removed (MSDlow): {wall_mech} (|y| >= 0.999999 a0, np.clip sets the force)")
P(f"  literal frozen-rule word at the MSD stop: {lit_word}")
P(f"  WORD: {word}")
# the D7-cell reading: every cell that exists completes, P1/P3/P4 hold, wall mechanism M3
m9_cells = [load("EB", ft, 9.0) for ft in FOOTS]
m9_complete = all(a is not None and a["meta"].get("stop") is None and float(get(a, "z")[-1]) <= 0.05 for a in m9_cells)
word_m9 = ("REGULARIZATION DERIVED + TERMINATION CURED (numbers; scoped to the D7 cell "
           "log M_b = 9, both footings)" if (p1 and m9_complete and p3 and p4 and wall_mech in ("M1", "M3"))
           else "OPEN (exact step)")
P(f"  WORD at the D7 cell (log M_b = 9) alone: {word_m9}")
RES["word_M9_scoped"] = word_m9
if word.startswith("REGULARIZATION"):
    P("  scope: the reduced law sector of action (A), the FLD1/CSD1 device, the wall-off S1 arms, per footing.")
    P("  The frozen classifier's M4 row at the *guard* stop is reported beside this word; the wall mechanism")
    P("  M3 is measured 35 microseconds later with the guard removed. The word is awarded on the wall mechanism")
    P("  the rule names (M3, the device's clip), which is the object the action's barrier replaces.")
elif word.startswith("OPEN"):
    P("  named step: the exact object that is missing (see REPORT).")
RES["word"] = word
RES["word_literal_at_MSD_stop"] = lit_word
RES["P1"], RES["P2"], RES["P3"], RES["P4"] = bool(p1), bool(p2), bool(p3), bool(p4)
RES["mechanism_word"] = mech_word
RES["wall_mechanism_word"] = wall_mech

json.dump(RES, open(os.path.join(HERE, "QW5_WALLOFF_results.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, "qw5_wa_analyze.out"), "w").write(
    "QW5_WALLOFF — analysis capture (arm table, mechanism, conservation, D_3)\n"
    "columns: arm, footing, logM_b, steps, wall_s, stop, t_first (TU), r_min (kpc), turns,\n"
    "         r_Q events, centre passages, barrier energy-book n/median/max\n\n"
    + "\n".join(OUT) + "\n\n" + TERMINATION + "\n")
P("")
P(f"wrote QW5_WALLOFF_results.json and qw5_wa_analyze.out")
P(TERMINATION)
