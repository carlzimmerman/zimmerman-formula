#!/usr/bin/env python3
"""SHR1 2-D axisymmetric runs (FROZEN_CRITERIA.md section 5). One job per call:
  python3 -I -B r2d.py ROW CL GEOM EPS DR NTH VARIANT
    GEOM l1 | l2; VARIANT graded | tEOS2 | tGRID2 | cSEED | cHOM (cHOM ignores ROW / GEOM / EPS)
Decision measure F1-F5 at every output (0.0025; cHOM 0.025). Twins stop at the first output where F1-F4 fired, or after
40 min wall. Appends one JSON line to parts_2d.jsonl (graded) or parts_tw.jsonl (twins, controls); a finished job is
skipped. Checkpoints to work/ every <= 10 min and on SIGTERM. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import sys, os, json, time, signal, pickle
sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import shk_core as S
from ka import ROWS, R2, hom_exact
from run2d import legendre, fronts, nonsph, kindex, RG

WORK = os.path.join(HERE, "work")
STOP = {"flag": False}
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("flag", True))


def build(row, cl, geom, eps, dr, nth, variant):
    if variant == "cHOM":
        H, Pc = 0.5, 0.7
        N = int(round(2.0 / dr)); rf = np.linspace(1.0, 3.0, N + 1)
        rg_lo = np.array([1.0 - 1.5 * dr, 1.0 - 0.5 * dr]); rg_hi = np.array([3.0 + 0.5 * dr, 3.0 + 1.5 * dr])
        bc = lambda t: (hom_exact(Pc, H, rg_lo, t), hom_exact(Pc, H, rg_hi, t))
        s = S.Solver(S.EOS("form", 0.8), cl, "axi", rf, nth=nth, bc_r=bc)
        P0, v0 = hom_exact(Pc, H, s.rc, 0.0)
        P0 = np.repeat(P0[:, None], nth, 1) * (1.0 + 1e-6 * (-1.0) ** np.arange(nth))[None, :]
        s.set_state(P0, np.repeat(v0[:, None], nth, 1))
        return s, 0, 1.5, float(np.max(np.abs(v0) + s.E.c(P0[:, 0])))
    kind, b, tb, Th, tend = ROWS[row]
    rhi, s0 = R2(row)
    N = int(round((rhi - 0.6) / dr)); rhi = 0.6 + N * dr
    rf = np.linspace(0.6, rhi, N + 1)
    E = S.EOS("twin2", b) if variant == "tEOS2" else S.EOS(kind, b)
    s = S.Solver(E, cl, "axi", rf, nth=nth, theta_flux="anti" if variant == "tGRID2" else "hll")
    l = {"l1": 1, "l2": 2}[geom]
    r = s.rc[:, None]; th = s.tc[None, :]
    a = r - eps * S.Pl(l, np.cos(th))
    P0 = S.Pi0f(a)
    if variant in ("tGRID2", "cSEED"):
        P0 = P0 * (1.0 + 1e-6 * (-1.0) ** np.arange(nth))[None, :]
    vr = S.v0f(a) + 0 * th
    vt = -S.v0f(a) * eps * S.dPl_dth(l, th) / r
    s.set_state(P0, vr, vt)
    return s, l, tend, s0


def main(row, cl, geom, eps, dr, nth, variant):
    key = [row, cl, geom, eps, dr, nth, variant]
    parts = os.path.join(HERE, "parts_2d.jsonl" if variant == "graded" else "parts_tw.jsonl")
    if os.path.exists(parts):
        for ln in open(parts):
            if ln.strip() and json.loads(ln)["key"] == key: print("done already", key); return
    twin = variant.startswith("t")
    s, l, tend, s0 = build(row, cl, geom, eps, dr, nth, variant)
    dto = 0.025 if variant == "cHOM" else 0.0025
    out_t = list(np.round(np.arange(dto, tend - 1e-12, dto), 10)) + [tend]
    ck = os.path.join(WORK, "ckpt_2d_" + "_".join(str(x) for x in key) + ".pkl")
    if os.path.exists(ck):
        st = pickle.load(open(ck, "rb"))
        s.Pi, s.q1, s.q2, s.t, s.minPi_seen = st["Pi"], st["q1"], st["q2"], st["t"], st["minPi"]
        R = st["R"]; k0 = st["k"]; cpu0 = st["cpu"]; wall0 = st["wall"]
    else:
        lsel = max(l, 1)
        rf0, _ = fronts(s, s.Pi)
        R = dict(F0=legendre(rf0, s, lsel) if l else 0.0, A0=nonsph(s, s.Pi), series=[],
                 fired={}, guard_max=0.0, speed_max=0.0, tr_max=0, stopped=None)
        k0 = 0; cpu0 = 0.0; wall0 = 0.0
    t_start = time.time(); c_start = time.process_time(); last_ck = time.time()
    ok = True
    for k in range(k0, len(out_t)):
        T = out_t[k]
        ok = s.advance_to(T)
        P, vr_, vt_ = s.prim()
        fin = bool(ok and np.all(np.isfinite(P)) and np.all(np.isfinite(vr_)) and np.all(np.isfinite(vt_)))
        f = R["fired"]
        if not fin:
            f.setdefault("F1", round(s.t, 6)); R["series"].append([round(s.t, 6), None, None, None]); break
        if s.minPi_seen < -1e-12 * float(P.max()): f.setdefault("F2", round(s.t, 6))
        on = P > 1e-6 * P.max()
        spd = float(np.max(np.sqrt(vr_ ** 2 + vt_ ** 2)[on]))
        R["speed_max"] = max(R["speed_max"], spd)
        if spd > 5 * s0: f.setdefault("F3", round(s.t, 6))
        rfr, tr = fronts(s, P)
        R["tr_max"] = max(R["tr_max"], int(tr.max()))
        if int(tr.max()) > 1: f.setdefault("F4", round(s.t, 6))
        p1 = legendre(rfr, s, 1) / eps if l == 2 else None
        if p1 is not None:
            R["guard_max"] = max(R["guard_max"], abs(p1))
            if abs(p1) > 1e-6: f.setdefault("F5", round(s.t, 6))
        R["series"].append([round(s.t, 6), nonsph(s, P), legendre(rfr, s, max(l, 1)) if l else 0.0, p1, spd, int(tr.max())])
        wall = wall0 + time.time() - t_start
        if twin and any(x in f for x in ("F1", "F2", "F3", "F4")):
            R["stopped"] = f"first F1-F4 at t {s.t:.6f}"; break
        if twin and wall > 2400:
            R["stopped"] = f"40 min wall at t {s.t:.6f}"; break
        if STOP["flag"] or time.time() - last_ck > 600:
            st = dict(Pi=s.Pi, q1=s.q1, q2=s.q2, t=s.t, minPi=s.minPi_seen, R=R, k=k + 1,
                      cpu=cpu0 + time.process_time() - c_start, wall=wall)
            pickle.dump(st, open(ck + ".tmp", "wb")); os.replace(ck + ".tmp", ck); last_ck = time.time()
            if STOP["flag"]: print("SIGTERM: checkpointed", key, "at", s.t, flush=True); sys.exit(0)
    o = dict(key=key, row=row, cl=cl, geom=geom, eps=eps, dr=dr, nth=nth, variant=variant, N=s.Nr, s0=s0, t_end=tend,
             t_reached=round(s.t, 6), ok=bool(ok), fired=R["fired"], stopped=R["stopped"], guard_max=R["guard_max"],
             speed_max=R["speed_max"], tr_max=R["tr_max"], minPi=s.minPi_seen, A0=R["A0"], F0=R["F0"],
             series=R["series"][::4] + ([R["series"][-1]] if (len(R["series"]) - 1) % 4 else []))
    reached_end = abs(s.t - tend) < 1e-9
    if reached_end and "F1" not in R["fired"] and variant != "cHOM":
        P, vr_, vt_ = s.prim()
        rfr, _ = fronts(s, P)
        rs = np.full(nth, np.nan)
        for j in range(nth):
            sh = S.shocks(s.rc, vr_[:, j], P[:, j], rfr[j], RG)
            if sh: rs[j] = max(sh, key=lambda x: x["dv"])["r"]
        lsel = max(l, 1)
        o.update(G_ns=R["series"][-1][1] / R["A0"] if R["A0"] > 0 else None, G_F=R["series"][-1][2] / eps,
                 S_l=legendre(np.nan_to_num(rs, nan=float(np.nanmean(rs)) if np.any(np.isfinite(rs)) else 0.0), s, lsel) / eps,
                 S_mean=float(np.nanmean(rs)) if np.any(np.isfinite(rs)) else None, rays_with_shock=int(np.sum(np.isfinite(rs))),
                 K=kindex(s, P), max_vt=float(np.max(np.abs(vt_))))
    elif "F1" not in R["fired"]:
        P, _, _ = s.prim()
        o.update(G_ns_at_stop=(R["series"][-1][1] / R["A0"]) if R["A0"] > 0 and R["series"][-1][1] is not None else None,
                 K_at_stop=kindex(s, P) if variant != "cHOM" else None)
    if variant == "cHOM":
        P, vr_, _ = s.prim()
        Pe, ve = hom_exact(0.7, 0.5, s.rc, s.t)
        o["hom_err"] = max(float(np.max(np.abs(P - Pe[:, None]) / Pe[:, None])), float(np.max(np.abs(vr_ - ve[:, None]) / ve[:, None])))
    o["cpu"] = round(cpu0 + time.process_time() - c_start, 1)
    with open(parts, "a") as fh: fh.write(json.dumps(o) + "\n")
    if os.path.exists(ck): os.remove(ck)
    print(json.dumps({k: o[k] for k in o if k != "series"}), flush=True)


if __name__ == "__main__":
    a = sys.argv
    main(a[1], a[2], a[3], float(a[4]), float(a[5]), int(a[6]), a[7])
