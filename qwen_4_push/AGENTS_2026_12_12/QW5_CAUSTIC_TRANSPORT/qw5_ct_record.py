#!/usr/bin/env python3
"""QW5_CAUSTIC_TRANSPORT / qw5_ct_record.py

P3, P7, P8 of FROZEN_CRITERIA.md: the record replay, all read-only.

P3 — the committed count ledger (QW5_G0B_SURFACE P7_rows) re-derived: Delta Q = q_in - q_out.
P7 — the committed band ladder (QW5_G0B_SURFACE P10_rows, three widths x six cells): the
     smooth-band estimator's non-convergence as w -> 0, with the per-cell exponent.
P8 — the positive control: QW4's K4 identity at the record's R_3 recomputed from the
     committed CSD1 S-cos runs with this lane's own D8 implementation.

No device run, no network. Writes qw5_ct_record.out and _scratch/qw5_ct_record.json.
Adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import math
import os
import sys

import numpy as np

import qw5_ct_lib as L

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
CSD1 = os.path.join(REPO, "closure_2026_11_14", "CSD1_charge_delivery_at_the_caustic", "runs")
QW4 = os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_11", "QW4_G0B_FLUX", "QW4_G0B_FLUX_results.json")
SURF = os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_12", "QW5_G0B_SURFACE", "QW5_G0B_SURFACE_results.json")
FOOTS = ("canonical", "alt")
COS_MASSES = (9.0, 10.45, 11.5)

OUT, RES = [], {}


def P(s=""):
    OUT.append(str(s))
    print(s, flush=True)


def check(name, measured, threshold, ok, extra=""):
    P(f"[{name}] measured: {measured}")
    P(f"    threshold: {threshold}")
    P(f"    {'PASS' if ok else 'FAIL'}")
    RES[name] = dict(measured=measured, threshold=threshold, pass_=bool(ok), extra=extra)
    return bool(ok)


def relpath(p):
    return os.path.relpath(p, REPO)


surf = json.load(open(SURF))
qw4 = json.load(open(QW4))

# ================================================================ P3: the committed ledger
P("== P3: the committed count ledger re-derived (QW5_G0B_SURFACE P7_rows)")
P(f"  source: {relpath(SURF)} (committed, read-only)")
p3_rows, p3_ok = [], True
for r in surf["P7_rows"]:
    dQ = float(r["dQ"])
    qin = float(r["qin"])
    qout = float(r["qout"])
    res = abs(dQ - (qin - qout)) / abs(dQ) if dQ else 0.0
    ok = (res <= 1e-12) and (float(r["Q1"]) <= float(r["qtotal"]) * (1.0 + 1e-12))
    p3_ok = p3_ok and ok
    p3_rows.append(dict(footing=r["footing"], logMb=float(r["logMb"]), dQ=dQ, qin=qin, qout=qout,
                        residual=res, crossing_out=int(r["nout"]), crossing_in=int(r["nin"]),
                        gross_over_net=(qin / abs(dQ) if dQ else None), pass_=bool(ok)))
    P(f"  {r['footing']:9s} logM {float(r['logMb']):5.2f}: dQ {dQ:.6e} vs q_in-q_out {qin-qout:.6e}; "
      f"residual {res:.2e}; crossings out/in {int(r['nout'])}/{int(r['nin'])}; "
      f"gross/net = q_in/|dQ| = {qin/abs(dQ):.1f}")
p3 = check("P3 the committed count ledger is the identity (Delta Q = q_in - q_out)",
           f"max relative residual {max(r['residual'] for r in p3_rows):.2e} over {len(p3_rows)} cells; "
           f"Q <= q_total everywhere; gross/net {min(r['gross_over_net'] for r in p3_rows):.1f}.."
           f"{max(r['gross_over_net'] for r in p3_rows):.1f}",
           "residual <= 1e-12; Q <= q_total", p3_ok)
RES["P3_rows"] = p3_rows

# ================================================================ P7: the record's band ladder
P("")
P("== P7: the committed band ladder at the caustic surface (QW5_G0B_SURFACE P10_rows, w = 0.05/0.10/0.20)")
P(f"  source: {relpath(SURF)} (committed, read-only)")
p7_rows, p7_ok = [], True
for r in surf["P10_rows"]:
    b05, b10, b20 = r["band05"], r["band10"], r["band20"]
    if not (b05 and b10 and b20):
        p7_ok = False
        continue
    a05, a10, a20 = abs(float(b05["ratio"])), abs(float(b10["ratio"])), abs(float(b20["ratio"]))
    span = a05 / a20 if a20 else float("inf")
    expo = math.log(span) / math.log(4.0) if span > 0 else float("nan")
    mono = (a05 >= a10 >= a20)
    ok = (span >= 3.0) and (0.8 <= expo <= 1.3) and mono
    p7_ok = p7_ok and ok
    p7_rows.append(dict(footing=r["footing"], logMb=float(r["logMb"]), r05=float(b05["ratio"]),
                        r10=float(b10["ratio"]), r20=float(b20["ratio"]), abs_span=span,
                        exponent=expo, monotone=bool(mono), band_masses=None, pass_=bool(ok)))
    P(f"  {r['footing']:9s} logM {float(r['logMb']):5.2f}: |ratio| {a05:.1f} -> {a10:.1f} -> {a20:.1f}; "
      f"span {span:.3f}; local exponent {expo:+.3f}; monotone {mono} -> {'PASS' if ok else 'FAIL'}")
p7 = check("P7 the record's own band ladder is non-convergent as the band narrows",
           f"spans {[round(r['abs_span'], 3) for r in p7_rows]}; exponents "
           f"{[round(r['exponent'], 3) for r in p7_rows]}",
           "|ratio(0.05)|/|ratio(0.20)| >= 3 and local exponent in [0.8,1.3], every cell", p7_ok)
RES["P7_rows"] = p7_rows
P("  reading: the exponents sit near the DISCRETE one-shell law N_out ~ 1/w (S4c), not the")
P("  continuum cusp law w^(-1/2) (S4d): at N = 2400 the band at the fold is a few shells.")

# ================================================================ P8: QW4's K4 reproduced
P("")
P("== P8: the positive control — QW4's K4 identity at the record's R_3, recomputed")
P(f"  sources: {relpath(CSD1)}/csd1_*_N2400_A11.3.json (committed) and {relpath(QW4)} (committed)")
qw4_ratio = {(r["footing"], float(r["logMb"])): float(r["ratio"]) for r in qw4["checks"]["K4_runs"]}
p8_rows, p8_ok = [], True
for ft in FOOTS:
    for M in COS_MASSES:
        tag = f"csd1_{ft}_M{M:g}_N2400_A11.3.json"
        d = json.load(open(os.path.join(CSD1, tag)))
        cols = d["series_cols"]
        S = np.array(d["series"], float)
        g = lambda k: S[:, cols.index(k)]
        Q = g("D_k3") * g("Claw_k3")
        r = L.identity_estimator(g("t_since_start_gyr"), g("R_3_kpc"), Q,
                                 g("Nout_w0.05_k3"), g("vout_w0.05_k3"))
        ref = qw4_ratio.get((ft, M))
        dev = abs(r["ratio"] - ref) if ref is not None else float("nan")
        ok = (0.75 <= r["ratio"] <= 1.25) and (r["ratio_old"] <= 0.65) and (dev <= 5e-3)
        p8_ok = p8_ok and ok
        p8_rows.append(dict(footing=ft, logMb=M, t0=r["t0"], t1=r["t1"], dQ=r["dQ"], I=r["I"],
                            ratio=r["ratio"], ratio_old=r["ratio_old"], qw4_ratio=ref,
                            abs_dev=dev, pass_=bool(ok)))
        P(f"  {ft:9s} logM {M:5.2f}: segment {r['t0']:.3f}-{r['t1']:.3f} Gyr; dQ {r['dQ']:.4e}; "
          f"I_corr {r['I']:.4e}; ratio {r['ratio']:.6f} (QW4 stored {ref:.6f}, dev {dev:.1e}); "
          f"slipped {r['ratio_old']:.4f} -> {'PASS' if ok else 'FAIL'}")
p8 = check("P8 QW4's K4 identity at R_3 reproduced from the committed CSD1 runs",
           f"corrected ratios {[round(r['ratio'], 6) for r in p8_rows]}; max |deviation from QW4| "
           f"{max(r['abs_dev'] for r in p8_rows):.2e}; max slipped {max(r['ratio_old'] for r in p8_rows):.4f}",
           "corrected in [0.75,1.25] on all six, slipped <= 0.65, deviation from the stored "
           "ratios <= 5e-3", p8_ok)
RES["P8_rows"] = p8_rows

P("")
P("== summary of the record checks")
RES["checks"] = dict(P3=bool(p3), P7=bool(p7), P8=bool(p8))
P(f"  P3 {'PASS' if p3 else 'FAIL'}; P7 {'PASS' if p7 else 'FAIL'}; P8 {'PASS' if p8 else 'FAIL'}")
P("")
P(L.TERMINATION)
open(os.path.join(HERE, "qw5_ct_record.out"), "w").write("\n".join(OUT) + "\n")
os.makedirs(os.path.join(HERE, "_scratch"), exist_ok=True)
json.dump(RES, open(os.path.join(HERE, "_scratch", "qw5_ct_record.json"), "w"), indent=1, default=str)
sys.exit(0 if all(RES["checks"].values()) else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
