#!/usr/bin/env python3
"""SHK1 graded 1-D spherical runs (FROZEN_CRITERIA.md sections 3, 5). One job per call:
  python3 -I -B run1d.py ROW CL DR       ROW in b0.8 b0.4 m6; CL in A B; DR in 1e-3 5e-4 2.5e-4 1.25e-4
Appends one JSON line to parts_1d.jsonl; writes the t_end profile (r <= 1.6) to work/p1d_ROW_CL_DR.npz.
A finished (ROW, CL, DR) is skipped. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import sys, os, json, time
sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import shk_core as S
from ka import ROWS, sph_solver

PARTS = os.path.join(HERE, "parts_1d.jsonl")
WORK = os.path.join(HERE, "work")
_al = np.concatenate([np.linspace(1.0, 1.001, 2001)[:-1], np.linspace(1.001, 3.0, 400001)])
_f = S.Pi0f(_al + 1e-300) * _al ** 2
_M0 = np.concatenate([[0.0], np.cumsum(0.5 * (_f[1:] + _f[:-1]) * np.diff(_al))])


def label_of_charge(M):
    return np.interp(M, _M0, _al)


def diag(s):
    P, v, _ = s.prim(); P = P[:, 0]; v = v[:, 0]
    V = (s.rf[1:] ** 3 - s.rf[:-1] ** 3) / 3.0
    Mf = np.concatenate([[0.0], np.cumsum(P * V)]); Mc = 0.5 * (Mf[1:] + Mf[:-1])
    a = label_of_charge(Mc)
    sel = (a >= 1.02) & (a <= 1.5)
    ratio = np.where(sel, P / np.maximum(S.Pi0f(a), 1e-300), 0.0)
    k = int(np.argmax(ratio))
    rf_, tr = S.front_and_transitions(s.rc, P)
    on = P > 1e-6 * P.max()
    return dict(t=s.t, C=float(ratio[k]), C_label=float(a[k]), C_r=float(s.rc[k]), front=rf_, transitions=tr,
                charged_speed=float(np.max(np.abs(v[on]))), finite=bool(np.all(np.isfinite(P)) and np.all(np.isfinite(v))),
                G=float(np.max((-np.gradient(v, s.rc))[on & (s.rc <= 1.6)]))), P, v, a


def main(row, cl, dr):
    done = set()
    if os.path.exists(PARTS):
        for ln in open(PARTS):
            if ln.strip():
                o = json.loads(ln); done.add((o["row"], o["cl"], o["dr"]))
    if (row, cl, dr) in done:
        print("done already", row, cl, dr); return
    kind, b, tb, Th, tend = ROWS[row]
    s = sph_solver(kind, b, cl, dr)
    P0, v0, _ = s.prim(); s0 = float(np.max(np.abs(v0) + s.E.c(P0)))
    T0 = s.totals()
    t0 = time.time()
    series = []; out_t = np.round(np.arange(5e-4, tend + 1e-12, 5e-4), 10)
    if out_t[-1] < tend - 1e-12: out_t = np.append(out_t, tend)
    out_t = np.unique(np.concatenate([out_t, [Th, tend]]))
    snaps = {}
    ok = True
    for T in out_t:
        ok = s.advance_to(T, book=True)
        d, P, v, a = diag(s)
        series.append(d)
        if not ok: break
        if abs(T - Th) < 1e-12 or abs(T - tend) < 1e-12:
            fr = d["front"]
            sh = S.shocks(s.rc, v, P, fr, 1.6)
            snaps["t1" if abs(T - Th) < 1e-12 else "t2"] = dict(t=float(T), shocks=sh, C=d["C"])
            if abs(T - tend) < 1e-12:
                m = s.rc <= 1.6
                np.savez_compressed(os.path.join(WORK, f"p1d_{row}_{cl}_{dr:g}.npz"), r=s.rc[m], Pi=P[m], v=v[m], a=a[m])
    T1 = s.totals()
    # T_half_w: first output time with C >= 2 (linear interpolation in C between outputs)
    Th_w, Th_lab = None, None
    for d0, d1 in zip(series[:-1], series[1:]):
        if d0["C"] < 2.0 <= d1["C"]:
            Th_w = d0["t"] + (2.0 - d0["C"]) / (d1["C"] - d0["C"]) * (d1["t"] - d0["t"]); Th_lab = d1["C_label"]; break
    if Th_w is None and series and series[0]["C"] >= 2.0: Th_w, Th_lab = series[0]["t"], series[0]["C_label"]
    third = dict(dQ=(T1["Q"] + s.acc["Fq"] - T0["Q"]) / T0["Q"],
                 dE=(T1["E"] + s.acc["Fe"] - T0["E"]) / T0["E"],
                 dP_defect=(T1["P"] - T0["P"] + s.acc["Fm"] - s.acc["Sm"]) / T1["Pabs"],
                 E0=T0["E"], P0=T0["P"], Pabs_end=T1["Pabs"])
    o = dict(row=row, cl=cl, dr=dr, N=s.Nr, ok=bool(ok), s0=s0, t_end=tend, T_half_BL3=Th,
             T_half_w=Th_w, T_half_w_label=Th_lab, snaps=snaps,
             C_end=series[-1]["C"], C_end_label=series[-1]["C_label"],
             max_charged_speed=max(d["charged_speed"] for d in series), max_transitions=max(d["transitions"] for d in series),
             min_Pi_seen=s.minPi_seen, maxPi=float(np.max(s.Pi)), all_finite=all(d["finite"] for d in series),
             third=third, front_end=series[-1]["front"],
             series=[[round(d["t"], 6), round(d["C"], 6), round(d["C_label"], 5), round(d["front"], 6), d["transitions"],
                      round(d["charged_speed"], 5), round(d["G"], 4)] for d in series[::10]],
             wall=round(time.time() - t0, 1))
    with open(PARTS, "a") as fh: fh.write(json.dumps(o) + "\n")
    print(json.dumps({k: o[k] for k in o if k != "series"})[:3000], flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], float(sys.argv[3]))
