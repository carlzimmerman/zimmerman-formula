#!/usr/bin/env python3
"""SHK1 graded 2-D axisymmetric runs (FROZEN_CRITERIA.md sections 3, 7). One job per call:
  python3 -I -B run2d.py ROW CL GEOM EPS DR NTH VARIANT
    GEOM sph | l1 | l2; VARIANT graded | tEOS | tGRID | cSEED
Appends one JSON line to parts_2d.jsonl (a finished job is skipped). kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import sys, os, json, time
sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import shk_core as S
from ka import ROWS, R2

PARTS = os.path.join(HERE, "parts_2d.jsonl")
RG = 1.40


def legendre(f, s, l):
    dcos = np.cos(s.tf[:-1]) - np.cos(s.tf[1:])
    return float((2 * l + 1) / 2.0 * np.sum(f * S.Pl(l, np.cos(s.tc)) * dcos))


def fronts(s, P):
    thr = 1e-6 * P.max()
    on = P > thr
    i = np.argmax(on, axis=0)
    j = np.arange(P.shape[1])
    im = np.maximum(i - 1, 0)
    P1, P2 = P[im, j], P[i, j]
    with np.errstate(invalid="ignore", divide="ignore"):
        rf = np.where(i > 0, s.rc[im] + (thr - P1) / (P2 - P1) * (s.rc[i] - s.rc[im]), s.rc[0])
    sel = s.rc <= 1.6
    tr = np.sum(on[sel][1:] != on[sel][:-1], axis=0)
    return rf, tr


def nonsph(s, P):
    dcos = np.cos(s.tf[:-1]) - np.cos(s.tf[1:])
    m = s.rc <= RG
    avg = np.sum(P * dcos[None, :], axis=1) / 2.0
    V = s.vol[m]
    return float(np.sum(np.abs(P[m] - avg[m, None]) * V) / np.sum(avg[m, None] * V))


def kindex(s, P):
    m = s.rc <= RG
    Q = P[m]
    d = np.abs(Q[:, 1:-1] - 0.25 * (Q[:, :-2] + 2 * Q[:, 1:-1] + Q[:, 2:]))
    return float(np.sum(d * s.vol[m][:, 1:-1]) / np.sum(Q * s.vol[m]))


def main(row, cl, geom, eps, dr, nth, variant):
    key = (row, cl, geom, eps, dr, nth, variant)
    if os.path.exists(PARTS):
        for ln in open(PARTS):
            if ln.strip():
                o = json.loads(ln)
                if tuple(o["key"]) == key: print("done already", key); return
    kind, b, tb, Th, tend = ROWS[row]
    rhi, s0 = R2(row)
    N = int(round((rhi - 0.6) / dr)); rhi = 0.6 + N * dr
    rf = np.linspace(0.6, rhi, N + 1)
    E = S.EOS("twin", b) if variant == "tEOS" else (S.EOS("twin2", b) if variant == "tEOS2" else S.EOS(kind, b))
    s = S.Solver(E, cl, "axi", rf, nth=nth, theta_flux={"tGRID": "central", "tGRID2": "anti"}.get(variant, "hll"))
    l = {"sph": 0, "l1": 1, "l2": 2}[geom]
    r = s.rc[:, None]; th = s.tc[None, :]
    a = r - eps * S.Pl(l, np.cos(th))
    P0 = S.Pi0f(a)
    if variant in ("tGRID", "cSEED", "tGRID2"):
        P0 = P0 * (1.0 + 1e-6 * (-1.0) ** np.arange(nth))[None, :]
    vr = S.v0f(a) + 0 * th
    vt = -S.v0f(a) * eps * S.dPl_dth(l, th) / r
    s.set_state(P0, vr, vt)
    t0 = time.time()
    rf0, _ = fronts(s, s.Pi)
    lsel = max(l, 1)
    F0 = legendre(rf0, s, lsel) if l else 0.0
    A0 = nonsph(s, s.Pi)
    series = []; flags = dict(finite=True, minPi=0.0, max_tr=0, charged_speed=0.0)
    out_t = list(np.round(np.arange(0.005, tend, 0.005), 10)) + [tend]
    ok = True
    for T in out_t:
        ok = s.advance_to(T)
        P, vr_, vt_ = s.prim()
        fin = bool(np.all(np.isfinite(P)) and np.all(np.isfinite(vr_)) and np.all(np.isfinite(vt_)))
        flags["finite"] &= fin
        if not (ok and fin):
            series.append([round(s.t, 6), None, None, None]); break
        rfr, tr = fronts(s, P)
        on = P > 1e-6 * P.max()
        spd = float(np.max(np.sqrt(vr_ ** 2 + vt_ ** 2)[on]))
        flags["max_tr"] = max(flags["max_tr"], int(tr.max())); flags["charged_speed"] = max(flags["charged_speed"], spd)
        ans = nonsph(s, P)
        series.append([round(s.t, 6), ans, legendre(rfr, s, lsel) if l else 0.0, legendre(rfr, s, 1) if l == 2 else 0.0])
        if time.time() - t0 > 3 * 3600: ok = False; break
    flags["minPi"] = s.minPi_seen
    o = dict(key=list(key), row=row, cl=cl, geom=geom, eps=eps, dr=dr, nth=nth, variant=variant, N=N, R2=rhi, s0=s0,
             t_end=tend, ok=bool(ok), flags=flags, A0=A0, F0=F0, series=series, wall=None)
    if ok and flags["finite"]:
        P, vr_, vt_ = s.prim()
        rfr, _ = fronts(s, P)
        rs = np.full(nth, np.nan); dv = np.full(nth, np.nan)
        for j in range(nth):
            sh = S.shocks(s.rc, vr_[:, j], P[:, j], rfr[j], RG)
            if sh:
                k = int(np.argmax([x["dv"] for x in sh])); rs[j] = sh[k]["r"]; dv[j] = sh[k]["dv"]
        o.update(G_ns=series[-1][1] / A0 if A0 > 0 else None, G_F=(series[-1][2] / eps) if l else None,
                 S_l=(legendre(np.nan_to_num(rs, nan=float(np.nanmean(rs)) if np.any(np.isfinite(rs)) else 0.0), s, lsel) / eps) if l else None,
                 S_mean=float(np.nanmean(rs)) if np.any(np.isfinite(rs)) else None, rays_with_shock=int(np.sum(np.isfinite(rs))),
                 dv_mean=float(np.nanmean(dv)) if np.any(np.isfinite(dv)) else None,
                 K=kindex(s, P), P1_front_over_eps=(series[-1][3] / eps) if l == 2 else None,
                 nonsph_end=series[-1][1], max_vt=float(np.max(np.abs(vt_))))
        if geom == "sph":
            m = s.rc <= 1.6
            o["profile_ray0"] = dict(Pi=P[m, 0].tolist()[::4], v=vr_[m, 0].tolist()[::4])
    o["wall"] = round(time.time() - t0, 1)
    with open(PARTS, "a") as fh: fh.write(json.dumps(o) + "\n")
    print(json.dumps({k: o[k] for k in o if k not in ("series", "profile_ray0")})[:2500], flush=True)


if __name__ == "__main__":
    a = sys.argv
    main(a[1], a[2], a[3], float(a[4]), float(a[5]), int(a[6]), a[7])
