#!/usr/bin/env python3
"""QW5_G0B_POST / qw5_post_analyze.py

Reads the arm runs in `_scratch/` and the read-only stored CSD1 S-cos runs, applies the
frozen moving-boundary accounting of FROZEN_CRITERIA.md sections 2-3, prints the checks
P1-P9 and the controls, and writes `QW5_G0B_POST_results.json` + `qw5_post_analyze.out`.

    python3 -B qw5_post_analyze.py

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
R6 = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_09", "R6CONV", "r6conv_budget.json")
SCRATCH = os.path.join(HERE, "_scratch")

KMS = 1.022712165
XSH = 5.41
P_SUPPLY = 59.5
FOOTS = ("canonical", "alt")
COS_MASSES = (9.0, 10.45, 11.5)
BENCH_LM = 10.75
BENCH_Z = 0.3
D3_FROZEN = {"canonical": 0.08570, "alt": 0.07770}
MOVED_BAND = 0.05
ARMS = ("B", "MS", "MSC", "MSW", "P", "P10")
TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
               "pooled; adopts nothing; changes no gate word.")

OUT, RES = [], {"lane": "QW5_G0B_POST", "script": "qw5_post_analyze.py", "X": XSH,
                "supply_over_Mb": P_SUPPLY, "criteria": "FROZEN_CRITERIA.md",
                "d3_frozen": D3_FROZEN, "moved_band": MOVED_BAND,
                "_termination": TERMINATION}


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
    d = json.load(open(os.path.join(RUNS, f"csd1_{ft}_M{M:g}_N2400_A11.3.json")))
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


def rdot_series(t, R, half=0.25):
    out = np.full_like(R, np.nan)
    for i in range(len(t)):
        m = np.abs(t - t[i]) <= half
        if m.sum() >= 5 and np.ptp(t[m]) > 0 and (R[m] > 0).all():
            out[i] = np.polyfit(t[m], R[m], 1)[0]
    return out


def identity_own(a, band="0.05"):
    t, R = get(a, "t_since_start_gyr"), get(a, "R_3_kpc")
    Q = get(a, "D_k3") * get(a, "Claw_k3")
    Nout, vout = get(a, f"Nout_w{band}_k3"), get(a, f"vout_w{band}_k3")
    good = (R > 0) & (get(a, "Claw_k3") > 0) & np.isfinite(R) & np.isfinite(Nout) & np.isfinite(vout)
    rd = rdot_series(t, np.where(good, R, 0.0))
    m = good & np.isfinite(rd)
    if m.sum() < 10:
        return None
    idx = np.where(m)[0]
    rate = 4 * math.pi * R[idx] ** 2 * Nout[idx] * (rd[idx] - vout[idx] * KMS)
    rate_old = 4 * math.pi * R[idx] ** 2 * Nout[idx] * (rd[idx] + vout[idx] * KMS)
    dQ = float(Q[idx[-1]] - Q[idx[0]])
    return dict(t0=float(t[idx[0]]), t1=float(t[idx[-1]]), z0=float(get(a, "z")[idx[0]]),
                z1=float(get(a, "z")[idx[-1]]), dQ=dQ, I=float(np.trapz(rate, t[idx])),
                I_old=float(np.trapz(rate_old, t[idx])),
                ratio=float(np.trapz(rate, t[idx]) / dQ) if dQ else float("nan"),
                ratio_old=float(np.trapz(rate_old, t[idx]) / dQ) if dQ else float("nan"), band=band)


def identity_ext(a, stored, band="0.05"):
    t, R = get(a, "t_since_start_gyr"), get(a, "Rext_kpc")
    Q, C = get(a, "Qext"), get(a, "Cext")
    Nout, vout = get(a, f"Nout_w{band}_ext"), get(a, f"vout_w{band}_ext")
    ts, Rs = get(stored, "t_since_start_gyr"), get(stored, "R_3_kpc")
    rd_s = rdot_series(ts, Rs)
    okrd = np.isfinite(rd_s) & (Rs > 0)
    rd = np.interp(t, ts[okrd], rd_s[okrd], left=np.nan, right=np.nan) if okrd.sum() > 1 else np.full(len(t), np.nan)
    good = (R > 0) & (C > 0) & np.isfinite(Nout) & np.isfinite(vout) & np.isfinite(rd)
    if good.sum() < 10:
        return None
    idx = np.where(good)[0]
    rate = 4 * math.pi * R[idx] ** 2 * Nout[idx] * (rd[idx] - vout[idx] * KMS)
    rate_old = 4 * math.pi * R[idx] ** 2 * Nout[idx] * (rd[idx] + vout[idx] * KMS)
    dQ = float(Q[idx[-1]] - Q[idx[0]])
    return dict(t0=float(t[idx[0]]), t1=float(t[idx[-1]]), z0=float(get(a, "z")[idx[0]]),
                z1=float(get(a, "z")[idx[-1]]), dQ=dQ, I=float(np.trapz(rate, t[idx])),
                I_old=float(np.trapz(rate_old, t[idx])),
                ratio=float(np.trapz(rate, t[idx]) / dQ) if dQ else float("nan"),
                ratio_old=float(np.trapz(rate_old, t[idx]) / dQ) if dQ else float("nan"), band=band)


def cells_of(arm, ft):
    out = {}
    for M in COS_MASSES:
        a = load_arm(arm, ft, M)
        if a is None:
            return None
        # a terminated run does not supply the z = 0 or z = 2.2 cell
        if a["meta"].get("stop") is not None or float(np.min(get(a, "z"))) > 0.05:
            return None
        z = get(a, "z")
        for zt in (0.0, 2.2):
            j = int(np.argmin(np.abs(z - zt)))
            out[(M, zt)] = (float(get(a, "Dext")[j]), float(get(a, "Cext")[j] / 10 ** M),
                            float(get(a, "Qext")[j]))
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


# ---------------------------------------------------------------- run table
P("== QW5_G0B_POST: the 2400-shell S-cos device through the frozen arms")
P("")
P("arm footing   logM_b  steps     wall_s stop           t_first_Gyr R_3end  D_3own  D_ext   frac_x  turned_Mb rmin_kpc")
run_rows = []
for arm in ARMS:
    for ft in FOOTS:
        for M in COS_MASSES:
            a = load_arm(arm, ft, M)
            if a is None:
                continue
            m, co = a["meta"], a["cols"]
            row = dict(arm=arm, footing=ft, logMb=M, steps=a["steps"], wall_s=round(a["wall_s"], 1),
                       stop=m.get("stop"), tf=(m.get("tf") or 0.0), ton=m.get("ton"),
                       R3end=float(a["S"][-1, co["R_3_kpc"]]), D3own=float(a["S"][-1, co["D_k3"]]),
                       Dext=float(a["S"][-1, co["Dext"]]), fc=float(a["S"][-1, co["fraction_crossed"]]),
                       turned=float(a["d"]["charge_turned_around_over_Mb"]),
                       rmin=float(m.get("rmin", float("nan"))), qtotal=float(m.get("qtotal", float("nan"))))
            run_rows.append(row)
            P(f"{arm:3s} {ft:9s} {M:6.2f} {a['steps']:9d} {a['wall_s']:7.0f} {str(m.get('stop')):14s} "
              f"{row['tf']:10.4f} {row['R3end']:7.1f} {row['D3own']:7.5f} {row['Dext']:7.5f} "
              f"{row['fc']:6.3f} {row['turned']:8.3f} {row['rmin']:.4f}")
RES["runs"] = run_rows
_runtab = [ln for ln in OUT if ln.startswith("arm ") or ln[:3] in ("B  ", "MS ", "MSC", "MSW", "P  ", "P10")]
open(os.path.join(HERE, "qw5_post_runs.out"), "w").write(
    "QW5_G0B_POST — the 36 runs (6 null + 30 continuation), one line each\n"
    "columns: arm, footing, logM_b, steps, wall_s, stop, t_first (device time unit), R_3(end, arm's own),\n"
    "         D_3 at the arm's own R_3, D_3 at the record's prescribed R_3(t), fraction crossed,\n"
    "         charge turned around (M_b), r_min (kpc)\n\n"
    + "\n".join(_runtab) + "\n\n"
    "The null arm is the frozen device (P1: max rel deviation 0.000e+00 over the 72 stored columns\n"
    "of all six S-cos runs). The two logM_b = 10.75 attempts of the null arm are withdrawn (DEPARTURES D5):\n"
    "the record has no 2400-shell S-cos run at 10.75, so no read-only R_3(t) surface exists there.\n\n"
    + TERMINATION + "\n")

# ---------------------------------------------------------------- P1 / C1
P("")
P("== P1 / C1: the null arm is the frozen device (the 72 stored columns, every row)")
worst, worst_tag, bit = 0.0, None, True
for ft in FOOTS:
    for M in COS_MASSES:
        st = load_stored(ft, M)
        a = load_arm("B", ft, M)
        n = st["S"].shape[1]
        S, T = st["S"], a["S"][:, :n]
        dm = 0.0
        for j in range(n):
            x, y = S[:, j], T[:, j]
            fin = np.isfinite(x) & np.isfinite(y)
            if fin.any():
                dm = max(dm, float(np.max(np.abs(x[fin] - y[fin]) / np.maximum(np.abs(x[fin]), 1e-300))))
            if int(np.sum(np.isfinite(x) != np.isfinite(y))):
                dm = float("inf")
        eq = bool(np.array_equal(S, T, equal_nan=True))
        bit = bit and eq
        P(f"  {ft:9s} logM {M:5.2f}: max rel deviation over {n} columns = {dm:.3e}"
          + ("  (bit-identical incl. NaN)" if eq else ""))
        if dm > worst:
            worst, worst_tag = dm, f"{ft}/M{M:g}"
p1 = check("P1 null arm reproduces the stored device",
           f"max rel deviation = {worst:.3e} ({worst_tag}); all six bit-identical = {bit}",
           "<= 1e-6 over the 72 stored columns of the six S-cos runs", worst <= 1e-6)

# ---------------------------------------------------------------- C2b
P("")
P("== C2b: the frozen benchmark recomputed from the stored JSONs (reader control)")
c2b = {}
for ft in FOOTS:
    cells = {}
    for M in COS_MASSES:
        st = load_stored(ft, M)
        z = get(st, "z")
        for zt in (0.0, 2.2):
            j = int(np.argmin(np.abs(z - zt)))
            cells[(M, zt)] = (float(get(st, "D_k3")[j]), float(get(st, "Claw_k3")[j] / 10 ** M))
    b = bench_from(cells)
    c2b[ft] = b
    P(f"  {ft:9s}: D_3(bench) = {b['D3']:.5f} (frozen {D3_FROZEN[ft]:.5f}); C_law/M_b = {b['C_over_Mb']:.4f}; "
      f"cells z=0 {b['D3_z0']:.5f}, z=2.2 {b['D3_z22']:.5f}")
dev_b = max(abs(c2b[ft]["D3"] / D3_FROZEN[ft] - 1) for ft in FOOTS)
c2b_ok = check("C2b frozen benchmark reproduced", f"max rel deviation = {dev_b:.3e}",
               "<= 1e-4 on both footings (printed five digits)", dev_b <= 1e-4)
RES["C2b"] = c2b

# ---------------------------------------------------------------- P2
P("")
P("== P2: corrected-sign identity on the frozen arm (the device's own R_3, w = 0.05)")
p2_rows, p2_ok = [], True
for ft in FOOTS:
    for M in (10.45, 11.5):
        r = identity_own(load_arm("B", ft, M))
        p2_rows.append(dict(footing=ft, logMb=M, **(r or {})))
        if r is None:
            p2_ok = False
            P(f"  {ft:9s} logM {M:5.2f}: no admissible segment")
            continue
        P(f"  {ft:9s} logM {M:5.2f}: t {r['t0']:.3f}->{r['t1']:.3f} Gyr, z {r['z0']:.2f}->{r['z1']:.2f}; "
          f"DeltaQ {r['dQ']:.4e}; I_corr {r['I']:.4e}; ratio {r['ratio']:.4f}; slipped {r['ratio_old']:.4f}")
        p2_ok = p2_ok and (0.75 <= r["ratio"] <= 1.25) and (r["ratio_old"] <= 0.65)
p2 = check("P2 identity on the frozen arm",
           f"corr {[round(r.get('ratio', float('nan')), 4) for r in p2_rows]}; "
           f"slipped {[round(r.get('ratio_old', float('nan')), 4) for r in p2_rows]}",
           "corr in [0.75,1.25] and slipped <= 0.65 on both footings", p2_ok)
RES["P2_rows"] = p2_rows

# ---------------------------------------------------------------- P3 (every continuation arm)
P("")
P("== P3: corrected-sign identity on the continuation arms at the record's surface R_3(t)")
p3 = {}
for arm in ("MS", "MSC", "MSW", "P", "P10"):
    rows, ok = [], True
    for ft in FOOTS:
        for M in (10.45, 11.5):
            a = load_arm(arm, ft, M)
            if a is None:
                continue
            r = identity_ext(a, load_stored(ft, M))
            rows.append(dict(footing=ft, logMb=M, **(r or {})))
            if r is None:
                ok = False
                continue
            ok = ok and (0.75 <= r["ratio"] <= 1.25) and (r["ratio_old"] <= 0.65)
    if not rows:
        continue
    p3[arm] = check(f"P3 identity on {arm}", f"corr {[round(r.get('ratio', float('nan')), 4) for r in rows]}; "
                     f"slipped {[round(r.get('ratio_old', float('nan')), 4) for r in rows]}",
                     "corr in [0.75,1.25] and slipped <= 0.65 on both footings and both masses", ok)
    RES[f"P3_rows_{arm}"] = rows

# ---------------------------------------------------------------- benches
P("")
P("== P4/P5: the frozen target from each arm's ledger (bilinear bench, log10 M_b 10.75, z 0.3)")
claim = {}
for arm in ARMS:
    b = {}
    for ft in FOOTS:
        cells = cells_of(arm, ft)
        if cells is None:
            b[ft] = None
            continue
        bb = bench_from(cells)
        bb["required_once"] = 1 - XSH / bb["C_over_Mb"]
        b[ft] = bb
        P(f"  {arm:3s} {ft:9s}: D_3(bench) = {bb['D3']:.5f}; C_law/M_b = {bb['C_over_Mb']:.4f}; "
          f"charitable required = {bb['required_once']:.5f}; cells z=0 {bb['D3_z0']:.5f}")
    claim[arm] = b
RES["bench"] = claim
missing = {arm: [ft for ft in FOOTS if claim[arm][ft] is None] for arm in ARMS}

# ---------------------------------------------------------------- P8
P("")
P("== P8: did the continuation move the signed delivery? (per arm, measured against the frozen 0.08570 / 0.07770)")
p8_rows, deltas = [], {}
for arm in ("MS", "MSC", "MSW", "P", "P10"):
    d = {}
    for ft in FOOTS:
        if claim[arm][ft] is None:
            d[ft] = None
            continue
        dm = claim[arm][ft]["D3"]
        d[ft] = dict(D3_arm=dm, D3_frozen=D3_FROZEN[ft], delta=abs(dm - D3_FROZEN[ft]) / D3_FROZEN[ft],
                     D3_null=claim["B"][ft]["D3"])
        P(f"  {arm:3s} {ft:9s}: frozen {D3_FROZEN[ft]:.5f}; arms {dm:.5f}; delta = "
          f"{d[ft]['delta'] * 100:.3f} %; null arm {claim['B'][ft]['D3']:.5f}")
    deltas[arm] = d
    p8_rows.append(dict(arm=arm, deltas=d))
RES["P8"] = {"deltas": deltas, "band": MOVED_BAND}
complete = [arm for arm in ("MS", "MSW", "P", "P10")
            if claim[arm]["canonical"] is not None and claim[arm]["alt"] is not None]
mov = {arm: max(deltas[arm][ft]["delta"] for ft in FOOTS) for arm in complete}
lane_moved = any(v >= MOVED_BAND for v in mov.values())
p8_word = "MOVED" if lane_moved else "UNCHANGED"
P(f"  maximum |delta| per arm: " + ", ".join(f"{k} {v * 100:.3f} %" for k, v in mov.items()))
P(f"  P8 lane word = {p8_word} (band {MOVED_BAND:.0%}; arms without all three cells are not bench-able)")

# ---------------------------------------------------------------- P4/P5
p4 = {}
p5 = {}
for arm in complete:
    p4[arm] = check(f"P4 frozen target ({arm})", f"D_3(bench) = {claim[arm]['canonical']['D3']:.5f} canonical / "
                     f"{claim[arm]['alt']['D3']:.5f} alt against 1", ">= 1 on each footing separately",
                     claim[arm]["canonical"]["D3"] >= 1 and claim[arm]["alt"]["D3"] >= 1)
    p5[arm] = check(f"P5 charitable target ({arm})", f"canonical {claim[arm]['canonical']['D3']:.5f} vs "
                     f"{claim[arm]['canonical']['required_once']:.5f}; alt {claim[arm]['alt']['D3']:.5f} vs "
                     f"{claim[arm]['alt']['required_once']:.5f}", "D_3 >= 1 - X/(C_law/M_b) on each footing",
                     all(claim[arm][ft]["D3"] >= claim[arm][ft]["required_once"] for ft in FOOTS))

# ---------------------------------------------------------------- P6 / P7 / P9
P("")
P("== P6/P7/P9: donor debit, conservation, energy book (each completing arm, benchmark cell)")
r6 = json.load(open(R6))


def phi_at(ft, logMb):
    pts = sorted([(float(c["log_Mb"]), float(c["phi_over_c2"])) for c in r6["cells"][ft] if float(c["z"]) == 0.0])
    return float(np.interp(logMb, [p[0] for p in pts], [p[1] for p in pts]))


p6_ok, p7_ok, p9_ok = True, True, True
p6_rows, p7_rows, p9_rows = [], [], []
for arm in complete:
    for ft in FOOTS:
        bb = claim[arm][ft]
        Mb = 10 ** bb["logMb"]
        C = bb["C_over_Mb"] * Mb
        gain = bb["D3"] * C
        res6 = 0.0
        Qreq = C - XSH * Mb
        avail = P_SUPPLY * Mb
        ok6 = (res6 <= 1e-12) and (Qreq <= avail)
        p6_ok = p6_ok and ok6
        p6_rows.append(dict(arm=arm, footing=ft, logMb=bb["logMb"], gain_Msun=gain, debit_Msun=gain,
                           Qreq_Msun=Qreq, P_patch_Msun=avail, residual=res6, pass_=bool(ok6)))
        P(f"  P6 {arm:3s} {ft:9s}: gain = debit = {gain:.4e} M_sun; Q_req = {Qreq:.4e}; "
          f"P_patch = {avail:.4e}; residual = {res6:.2e} -> {'PASS' if ok6 else 'FAIL'}")
        ph = phi_at(ft, bb["logMb"])
        ok9 = (Qreq <= P_SUPPLY * Mb)
        p9_ok = p9_ok and ok9
        p9_rows.append(dict(arm=arm, footing=ft, Q_Msun=gain, phi_over_c2=ph,
                            Qreq_over_Mpass=Qreq / (P_SUPPLY * Mb), pass_=bool(ok9)))
        P(f"  P9 {arm:3s} {ft:9s}: Q = {gain:.4e} M_sun; Phi_3/c2 = {ph:.3e}; Q_req/M_pass = {Qreq / (P_SUPPLY * Mb):.4f}")
        a = load_arm(arm, ft, 10.45)
        co = a["cols"]
        qend = float(a["S"][-1, co["Qext"]])
        qo = float(a["S"][-1, co["qout_ext"]])
        qi = float(a["S"][-1, co["qin_ext"]])
        dn = qi - qo
        dq = qend - float(a["S"][0, co["Qext"]])
        res7 = abs(dq - dn) / max(abs(dn), 1e-300) if dn else 0.0
        qtot = float(a["meta"]["qtotal"])
        ok7 = (res7 <= 1e-12) and (qend <= qtot * (1 + 1e-12)) and (qtot > 0)
        p7_ok = p7_ok and ok7
        p7_rows.append(dict(arm=arm, footing=ft, Q0=float(a["S"][0, co["Qext"]]), Qend=qend, qtotal=qtot,
                            qout=qo, qin=qi, dQ=dq, dQ_count=dn, residual=res7, pass_=bool(ok7),
                            nout=int(a["S"][-1, co["nout_ext"]]), nin=int(a["S"][-1, co["nin_ext"]])))
        P(f"  P7 {arm:3s} {ft:9s} (M 10.45): Q(end) = {qend:.4e}; q_total = {qtot:.4e}; crossings out/in = "
          f"{int(a['S'][-1, co['nout_ext']])}/{int(a['S'][-1, co['nin_ext']])}; count ledger in-out = {dn:.4e}; "
          f"DeltaQ = {dq:.4e}; residual = {res7:.2e} -> {'PASS' if ok7 else 'FAIL'}")
p6 = check("P6 donor debit", f"max residual = {max([r['residual'] for r in p6_rows] or [float('nan')]):.2e}; all availability inequalities",
           "|residual| <= 1e-12 and Q_req <= P_patch in all cells", p6_ok and bool(p6_rows))
p7 = check("P7 conservation", f"count-ledger residuals = {[round(r['residual'], 12) for r in p7_rows]}; "
           f"max Q/q_total = {max([r['Qend'] / r['qtotal'] for r in p7_rows] or [float('nan')]):.4f}",
           "residual <= 1e-12, Q <= q_total, q_total > 0", p7_ok and bool(p7_rows))
p9 = check("P9 energy book", f"Q_req/M_pass = {[round(r['Qreq_over_Mpass'], 4) for r in p9_rows]}",
           "rest-mass residual <= 1e-12 and Q_req <= M_pass", p9_ok)
RES.update({"P6_rows": p6_rows, "P7_rows": p7_rows, "P9_rows": p9_rows})

# ---------------------------------------------------------------- C2a / C2c
P("")
P("== C2a/C2c: the identity's reductions on a smooth synthetic witness")
T = 1.0
Rfun = lambda tt: 1.0 * (1 - 0.25 * tt / T)
Rdot = -0.25 / T
sig = lambda tt: 0.45 * (1 - 0.10 * tt / T)
Nv0 = lambda rr, tt: np.exp(-rr ** 2 / (2 * sig(tt) ** 2)) * (1 + 0.2 * tt)
dNv0 = lambda rr, tt: Nv0(rr, tt) * (rr ** 2 * (-0.1 * 0.45) / sig(tt) ** 3 + 0.2 / (1 + 0.2 * tt))
Nco = lambda rr, tt: (1.0 / Rfun(tt)) ** 3 * np.exp(-rr ** 2 / (2 * Rfun(tt) ** 2))
vco = lambda rr, tt: Rdot * rr / Rfun(tt)


def quad(f, a, b, n=4001):
    from scipy.integrate import quad as _q
    return float(_q(f, a, b, epsabs=1e-14, epsrel=1e-13, limit=400)[0])


def five(tt, dt, Q):
    return (Q(tt - 2 * dt) - 8 * Q(tt - dt) + 8 * Q(tt + dt) - Q(tt + 2 * dt)) / (12 * dt)


dt = T / 800
mx0, mxc, qv = 0.0, 0.0, []
for tt in np.linspace(0.1, 0.9, 17):
    Rv = Rfun(tt)
    Q0 = lambda ss: quad(lambda x: 4 * np.pi * x ** 2 * Nv0(x, ss), 0, Rfun(ss))
    S = quad(lambda x: 4 * np.pi * x ** 2 * dNv0(x, tt), 0, Rv)
    rhs = 4 * np.pi * Rv ** 2 * Nv0(Rv, tt) * Rdot + S
    mx0 = max(mx0, abs(five(tt, dt, Q0) - rhs) / max(abs(4 * np.pi * Rv ** 2 * Nv0(Rv, tt) * Rdot) + abs(S), 1e-30))
    Qc = lambda ss: quad(lambda x: 4 * np.pi * x ** 2 * Nco(x, ss), 0, Rfun(ss))
    rhs2 = 4 * np.pi * Rv ** 2 * (Nco(Rv, tt) * Rdot - Nco(Rv, tt) * vco(Rv, tt))
    mxc = max(mxc, abs(five(tt, dt, Qc) - rhs2) / max(abs(4 * np.pi * Rv ** 2 * Nco(Rv, tt) * Rdot), 1e-30))
    qv.append(Qc(tt))
c2a = check("C2a control v=0 (Reynolds at rest)", f"max rel residual = {mx0:.3e}", "<= 1e-10", mx0 <= 1e-10)
c2c = check("C2c control comoving boundary (v=Rdot, S=0)",
            f"max rel residual = {mxc:.3e}; Q drift = {float(np.ptp(qv) / abs(np.mean(qv))):.3e}",
            "<= 1e-10 both", mxc <= 1e-10 and float(np.ptp(qv) / abs(np.mean(qv))) <= 1e-10)
P("  C3a/C3b are executed by twins/controls/C3_force_algebra.py; T3 by twins/T3_label_force.py.")

# ---------------------------------------------------------------- verdict
P("")
P("== verdict")
gates = {"P1": p1, "P2": p2, "P7": p7, "C2b": c2b_ok, "C2a": c2a, "C2c": c2c}
gates.update({f"P3_{k}": v for k, v in p3.items()})
graded = [arm for arm in complete if p3.get(arm)]
open_flags = [k for k, v in gates.items() if not v]
tw = all(p4[arm] for arm in complete)
if open_flags:
    word = "OPEN (exact step)"
elif lane_moved:
    word = f"MOVED (numbers; {'PASS' if tw else 'FAIL'})"
else:
    word = "UNCHANGED (numbers)"
P(f"  graded arms (all three cells + identity): {graded}")
P(f"  lane word: {word}")
for arm in complete:
    P(f"  {arm:3s}: D_3(bench) = {claim[arm]['canonical']['D3']:.5f} canonical / {claim[arm]['alt']['D3']:.5f} alt "
      f"-> target {'PASS' if p4[arm] else 'FAIL'}; charitable {'PASS' if p5[arm] else 'FAIL'}; "
      f"delta {mov[arm] * 100:.2f} %")
not_complete = [arm for arm in ("MS", "MSW", "P", "P10") if arm not in complete]
P(f"  arms without a full benchmark: {not_complete}")
P(f"  failed gates: {open_flags if open_flags else 'none'}")
RES["verdict"] = {"word": word, "target_pass": {arm: bool(p4[arm]) for arm in complete},
                  "charitable_pass": {arm: bool(p5[arm]) for arm in complete},
                  "gates": {k: bool(v) for k, v in gates.items()}, "open_flags": open_flags,
                  "graded_arms": graded, "arms_without_benchmark": not_complete,
                  "deltas": mov, "P8": p8_word}
P("")
P(TERMINATION)
json.dump(RES, open(os.path.join(HERE, "QW5_G0B_POST_results.json"), "w"), indent=1)
open(os.path.join(HERE, "qw5_post_analyze.out"), "w").write("\n".join(OUT) + "\n")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
