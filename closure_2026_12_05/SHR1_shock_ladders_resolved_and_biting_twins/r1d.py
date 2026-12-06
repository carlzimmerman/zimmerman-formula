#!/usr/bin/env python3
"""SHR1 1-D spherical runs (FROZEN_CRITERIA.md sections 2, 4). One job per call:
  python3 -I -B r1d.py ROW CL DR [shk1]
ROW in b0.8 b0.4 m6; CL in A B. Outputs every 1e-4 plus t1, t_end ('shk1': every 5e-4 as SHK1's run1d, for KA-R;
written to parts_1d_kar.jsonl). Appends one JSON line to parts_1d.jsonl; t1 / t_end profiles to work/. Checkpoints to
work/ckpt_1d_* every <= 10 min and on SIGTERM; restarts resume. A finished job is skipped.
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import sys, os, json, time, signal, pickle
sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import shk_core as S
import shr_detect as D
from ka import ROWS, sph_solver
from run1d import diag

WORK = os.path.join(HERE, "work")
STOP = {"flag": False}
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("flag", True))


def rnd(x, n=7):
    return None if x is None else round(float(x), n)


def main(row, cl, dr, mode):
    parts = os.path.join(HERE, "parts_1d_kar.jsonl" if mode == "shk1" else "parts_1d.jsonl")
    if os.path.exists(parts):
        for ln in open(parts):
            if ln.strip():
                o = json.loads(ln)
                if (o["row"], o["cl"], o["dr"]) == (row, cl, dr): print("done already", row, cl, dr); return
    kind, b, tb, Th, tend = ROWS[row]
    dt_out = 5e-4 if mode == "shk1" else 1e-4
    out_t = np.round(np.arange(dt_out, tend + 1e-12, dt_out), 10)
    out_t = np.unique(np.concatenate([out_t, [Th, tend]]))
    ck = os.path.join(WORK, f"ckpt_1d_{mode}_{row}_{cl}_{dr:g}.pkl")
    if os.path.exists(ck):
        st = pickle.load(open(ck, "rb"))
        s = sph_solver(kind, b, cl, dr)
        s.Pi, s.q1, s.q2, s.t, s.minPi_seen, s.acc = st["Pi"], st["q1"], st["q2"], st["t"], st["minPi"], st["acc"]
        R = st["R"]; k0 = st["k"]; cpu0 = st["cpu"]
    else:
        s = sph_solver(kind, b, cl, dr)
        P0, v0, _ = s.prim()
        R = dict(s0=float(np.max(np.abs(v0) + s.E.c(P0))), T0=s.totals(), series=[], shocks=[], snaps={})
        k0 = 0; cpu0 = 0.0
    t_start = time.time(); c_start = time.process_time(); last_ck = time.time()
    for k in range(k0, len(out_t)):
        T = out_t[k]
        ok = s.advance_to(T, book=True)
        d, P, v, a = diag(s)
        R["series"].append(d)
        fr = d["front"]
        if mode != "shk1":
            sh = D.shocks_x(s.rc, v, P, fr, 1.6)
            R["shocks"].append([round(float(T), 10)] + [[rnd(x["r"], 8), rnd(x["d12"]), rnd(x["dv"]), rnd(x["dPi_rel"])] for x in sh])
        for lab, tt in (("t1", Th), ("t2", tend)):
            if abs(T - tt) < 1e-12:
                snap = dict(t=float(T), shk1=S.shocks(s.rc, v, P, fr, 1.6), C=d["C"])
                if mode != "shk1": snap["x"] = D.shocks_x(s.rc, v, P, fr, 1.6)
                R["snaps"][lab] = snap
                if mode != "shk1":
                    m = s.rc <= 1.6
                    np.savez_compressed(os.path.join(WORK, f"p1d_{lab}_{row}_{cl}_{dr:g}.npz"), r=s.rc[m], Pi=P[m], v=v[m], a=a[m])
        if not ok: break
        if STOP["flag"] or time.time() - last_ck > 600:
            st = dict(Pi=s.Pi, q1=s.q1, q2=s.q2, t=s.t, minPi=s.minPi_seen, acc=s.acc, R=R, k=k + 1,
                      cpu=cpu0 + time.process_time() - c_start)
            pickle.dump(st, open(ck + ".tmp", "wb")); os.replace(ck + ".tmp", ck); last_ck = time.time()
            if STOP["flag"]: print("SIGTERM: checkpointed", row, cl, dr, "at", s.t, flush=True); sys.exit(0)
    series = R["series"]
    T1 = s.totals(); T0 = R["T0"]
    Th_w, Th_lab = None, None
    for d0, d1 in zip(series[:-1], series[1:]):
        if d0["C"] < 2.0 <= d1["C"]:
            Th_w = d0["t"] + (2.0 - d0["C"]) / (d1["C"] - d0["C"]) * (d1["t"] - d0["t"]); Th_lab = d1["C_label"]; break
    if Th_w is None and series and series[0]["C"] >= 2.0: Th_w, Th_lab = series[0]["t"], series[0]["C_label"]
    o = dict(row=row, cl=cl, dr=dr, mode=mode, N=s.Nr, ok=bool(ok), s0=R["s0"], t_end=tend, T_half_BL3=Th,
             T_half_w=Th_w, T_half_w_label=Th_lab, snaps=R["snaps"], C_end=series[-1]["C"],
             C_end_label=series[-1]["C_label"], max_charged_speed=max(x["charged_speed"] for x in series),
             max_transitions=max(x["transitions"] for x in series), min_Pi_seen=s.minPi_seen, maxPi=float(np.max(s.Pi)),
             all_finite=all(x["finite"] for x in series), front_end=series[-1]["front"],
             dE=(T1["E"] + s.acc["Fe"] - T0["E"]) / T0["E"],
             shocks=R["shocks"], cpu=round(cpu0 + time.process_time() - c_start, 1))
    with open(parts, "a") as fh: fh.write(json.dumps(o) + "\n")
    if os.path.exists(ck): os.remove(ck)
    print(json.dumps({k: o[k] for k in o if k not in ("shocks", "snaps")}), flush=True)


if __name__ == "__main__":
    a = sys.argv
    main(a[1], a[2], float(a[3]), a[4] if len(a) > 4 else "x")
