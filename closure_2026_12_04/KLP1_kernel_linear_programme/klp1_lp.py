#!/usr/bin/env python3
"""KLP1 linear programmes (FROZEN_CRITERIA sections 2 and 4): Questions A, B, C on both footings and both classes, the y_e scan,
K3 (doubled grids), twins (a) and (b), t*, and the LP data of the headline optima for the Lean certificates.
Run (after klp1_calibrate.py reads PASS): OMP_NUM_THREADS=1 nice -n 10 python3 -B klp1_lp.py
Checkpoints: cache/resp_*.pkl (response coefficients per footing, grid and y_e), resumable.
Scope: single-kernel QUMOND, no screen, no second field, discretised; AQUAL by spot check only.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json
import math
import os
import pickle
import sys
import time

import numpy as np
from scipy.optimize import linprog, brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import klp1_core as C  # noqa: E402

CACHE = os.path.join(HERE, "cache"); os.makedirs(CACHE, exist_ok=True)
OUT = []
NV = []
TLIST = [0.02, 0.05, 0.10, 0.15]
CLASSES = ("B1", "B2")


def P(s=""):
    print(s, flush=True); OUT.append(s)


# ------------------------------------------------------------------ responses with an on-disk checkpoint
class Resp:
    def __init__(s, foot, per_dex=16, shift=0.0):
        s.foot, s.G = foot, C.Grid(per_dex=per_dex, shift=shift)
        s.a0 = C.A0[foot]; s.eta = C.eta(foot)
        s.path = os.path.join(CACHE, f"resp_d3_{foot}_{per_dex}_{shift:g}.pkl")
        s.d = pickle.load(open(s.path, "rb")) if os.path.exists(s.path) else {}
        s.SQ = None; s.px = None; s.dirty = 0

    def _pairs(s):
        if s.px is None:
            import klp1_pipe as PP
            s.px = PP.pairs(s.foot)
        return s.px

    def get(s, ye, need_proxy):
        key = round(float(ye), 12)
        e = s.d.get(key, {})
        if "q" not in e:                      # DEPARTURES D3: exact band integration
            e["q"] = C.resp_q_swap(s.G, ye)
            xm = C.R_MARS / math.sqrt(C.GM_SUN / s.a0); xs = C.R_SAT / math.sqrt(C.GM_SUN / s.a0)
            e["mars"] = C.resp_mono_band(s.G, ye, xm); e["sat"] = C.resp_mono_band(s.G, ye, xs)
            s.dirty += 1
        if need_proxy and "p" not in e:
            x, deep, anc = s._pairs()
            e["p"] = C.resp_ratio_band(s.G, ye, x[deep]) - C.resp_ratio_band(s.G, ye, x[anc])
            s.dirty += 1
        s.d[key] = e
        if s.dirty >= 10:
            s.save()
        return e

    def save(s):
        if s.dirty:
            tmp = s.path + ".tmp"; pickle.dump(s.d, open(tmp, "wb")); os.replace(tmp, s.path); s.dirty = 0


# ------------------------------------------------------------------ the programme at one y_e
def nu_rar(y):
    return 1.0 + C._nm1_rar(y)


def build(R, ye, cls, question, t=None, g1_mult=1.0, fix_rar=False):
    """returns dict(c, A_ub, b_ub, A_eq, b_eq, lb, ub, nvar, sense) or None if the box is empty.
    Variables v_0..v_{n-1} (+ s for Question A). Q2 rows in units of the Park line; monopole rows in units of their bounds."""
    G = R.G; n = G.n; et = R.eta
    if ye > et * (1 + 1e-12):
        return None
    e = R.get(ye, question in ("B", "C"))
    Kq = C.q2_factor(R.a0) / C.PARK
    qrow = Kq * e["q"]
    lb = np.zeros(n); ub = np.where(G.y <= ye, et / G.y - 1.0, et / ye - 1.0)
    if cls == "B2":
        m = G.y <= 0.01 * (1 + 1e-12)
        lb[m] = G.y[m] ** -0.5 - 1.0; ub[m] = np.minimum(ub[m], lb[m])
        if np.any(ub[m] < lb[m] - 1e-12):
            return None
        ub[m] = lb[m]
    if t is not None:
        m = (G.y >= 0.1 * (1 - 1e-12)) & (G.y <= 30 * (1 + 1e-12))
        lb[m] = np.maximum(lb[m], nu_rar(G.y[m]) * 10 ** (-t) - 1.0)
        ub[m] = np.minimum(ub[m], nu_rar(G.y[m]) * 10 ** t - 1.0)
    if fix_rar:
        lb = np.maximum(lb, G.nodes_of(C.NM1["nu_RAR"])); ub = np.minimum(ub, G.nodes_of(C.NM1["nu_RAR"]))
        lb = ub = G.nodes_of(C.NM1["nu_RAR"]).copy()
    lb = np.maximum(lb, 0.0)
    if np.any(ub < lb - 1e-12):
        return None
    ub = np.maximum(ub, lb)
    rows, rhs = [], []
    inv = 1.0 / G.d
    for j in range(n - 1):
        r = np.zeros(n); r[j + 1] = 1; r[j] = -1; rows.append(r); rhs.append(0.0)              # v_{j+1} <= v_j
        r = np.zeros(n); r[j + 1] = -(1 + inv); r[j] = inv; rows.append(r); rhs.append(1.0)    # (y nu)' >= 0 on the segment
    tie = G.interp_row(ye)
    A_eq = [tie]; b_eq = [et / ye - 1.0]
    dense = []
    if question in ("B", "C"):
        line = g1_mult
        dense += [(qrow, line), (-qrow, line)]                                  # G1
        mars = e["mars"] * R.a0 / C.B_MARS; sat = e["sat"] * R.a0 / C.B_SAT
        dense += [(mars, 1.0), (-mars, 1.0), (sat, 1.0), (-sat, 1.0)]           # G3 monopole
        tm = (2 / 3) * C.R_MARS * C.PARK / C.B_MARS; ts = (2 / 3) * C.R_SAT * C.PARK / C.B_SAT
        dense += [(tm * qrow, 1.0), (-tm * qrow, 1.0), (ts * qrow, 1.0), (-ts * qrow, 1.0)]   # G3 tide
    nvar = n + (1 if question == "A" else 0)
    A_ub = np.zeros((len(rows) + len(dense) + (2 if question == "A" else 0), nvar)); b_ub = np.zeros(A_ub.shape[0])
    for i, (r, b) in enumerate(zip(rows, rhs)):
        A_ub[i, :n] = r; b_ub[i] = b
    k = len(rows)
    for r, b in dense:
        A_ub[k, :n] = r; b_ub[k] = b; k += 1
    A_eq = np.array(A_eq); b_eq = np.array(b_eq)
    if question == "A":
        A_ub[k, :n] = qrow; A_ub[k, n] = -1; k += 1
        A_ub[k, :n] = -qrow; A_ub[k, n] = -1; k += 1
        A_eq = np.hstack([A_eq, np.zeros((1, 1))])
        lb = np.append(lb, 0.0); ub = np.append(ub, 1e4)
        c = np.zeros(nvar); c[n] = 1.0; sense = 1
    else:
        c = -e["p"].copy(); sense = -1
    return dict(c=c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, lb=lb, ub=ub, nvar=nvar, sense=sense, ye=ye, n=n,
                qrow=qrow, prow=e.get("p"))


HOPT = {"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}


def col_scale(L):
    """sigma_j = 1 / max(1, |coefficient of node j in any dense row|) (DEPARTURES D2)."""
    n = L["n"]; m = np.abs(L["A_ub"][:, :n]).max(axis=0)
    sig = np.ones(L["nvar"]); sig[:n] = 1.0 / np.maximum(1.0, m)
    return sig


def verify(L, x):
    """project onto exact monotonicity (running minimum) and re-evaluate every row and the objective (D2)."""
    n = L["n"]; v = np.minimum.accumulate(np.maximum(x[:n], 0.0))
    xx = x.copy(); xx[:n] = v
    if L["sense"] == 1:                      # Question A: s = |Q2| / Park exactly
        xx[n] = abs(float(L["qrow"] @ v))
    viol_ub = float(np.max(L["A_ub"] @ xx - L["b_ub"])) if L["A_ub"].shape[0] else 0.0
    viol_eq = float(np.max(np.abs(L["A_eq"] @ xx - L["b_eq"])))
    viol_bd = float(max(np.max(L["lb"] - xx), np.max(xx - L["ub"])))
    worst = max(viol_ub, viol_eq / max(1.0, abs(float(L["b_eq"][0]))), viol_bd)
    obj = float(L["sense"] * (L["c"] @ xx))
    return xx, obj, worst, worst <= 1e-6


def solve(L):
    sig = col_scale(L)
    r = linprog(L["c"] * sig, A_ub=L["A_ub"] * sig[None, :], b_ub=L["b_ub"], A_eq=L["A_eq"] * sig[None, :], b_eq=L["b_eq"],
                bounds=list(zip(L["lb"] / sig, L["ub"] / sig)), method="highs", options=HOPT)
    out = dict(status=int(r.status), message=r.message)
    if r.status == 0:
        x = r.x * sig
        xx, obj, worst, ok = verify(L, x)
        out.update(fun=float(r.fun), x=xx, x_raw=x, obj=obj, obj_raw=float(L["sense"] * r.fun), worst=worst, verified=ok,
                   duals=dict(ineq=r.ineqlin.marginals, eq=r.eqlin.marginals))
        if not ok:
            out["status"] = 99          # NOT VERIFIED: treated as no feasible kernel at this y_e, counted separately
    return out


# ------------------------------------------------------------------ y_e grids
def ye_band_interval(et, t):
    f = lambda y, s: y * nu_rar(y) * 10 ** (s * t) - et
    return brentq(lambda y: f(y, 1), 1e-6, et), brentq(lambda y: f(y, -1), 1e-6, 1e3)


def scan(R, cls, question, t=None, npts=None, g1_mult=1.0, fix_rar=False, refine=True):
    et = R.eta
    if question == "B":
        n0 = npts or 49
        grid = list(np.geomspace(et * 1e-3, et, n0))
    else:
        lo, hi = ye_band_interval(et, t)
        grid = list(np.geomspace(lo, hi, npts or 41))
    best = None; feas = 0; rec = []
    def run(ye):
        nonlocal best, feas
        L = build(R, ye, cls, question, t=t, g1_mult=g1_mult, fix_rar=fix_rar)
        if L is None:
            rec.append((ye, None)); return
        s = solve(L)
        if s["status"] == 99:
            NV.append((R.foot, cls, question, t, ye, s["worst"]))
        rec.append((ye, s["obj"] if s["status"] == 0 else None))
        if s["status"] == 0:
            feas += 1
            better = (best is None) or (s["obj"] < best[1]["obj"] if question == "A" else s["obj"] > best[1]["obj"])
            if better:
                best = (L, s)
    for ye in grid:
        run(ye)
    if refine and question == "B" and best is not None:
        i = int(np.argmin([abs(math.log(g / best[0]["ye"])) for g in grid]))
        a = grid[max(i - 1, 0)]; b = grid[min(i + 1, len(grid) - 1)]
        for ye in np.geomspace(a, b, (npts and 2 * 17 - 1) or 17):
            run(ye)
    R.save()
    return best, feas, rec


# ------------------------------------------------------------------ words
def word_boost(g, foot):
    if g < C.TP6[foot]:
        return "BELOW TP6"
    if g < C.BANDFLOOR[foot]:
        return "BETWEEN TP6 AND THE BAND"
    return "REACHES THE BAND"


def main():
    t0 = time.time()
    cal = json.load(open(os.path.join(HERE, "klp1_calibration.json")))
    K1 = cal["K1_pass"]
    P("KLP1 linear programmes. Scope: single-kernel QUMOND, no screen, no second field, discretised; AQUAL by spot check only.")
    P(f"calibration: K1 {'PASS' if K1 else 'FAIL'}, K2 pooled over footings {'PASS' if cal['K2_pass'] else 'FAIL'} (read per footing, D1)")
    res = dict(A={}, B={}, C={}, tstar={}, K3={}, twins={}, weights={}, headline_lp={})
    SAVE = {}
    for foot in C.FOOT:
        mp = cal["K2"][foot]; alpha, beta = mp["alpha"], mp["beta"]
        K2 = bool(mp["ok"])          # K2 read per footing (DEPARTURES.md D1)
        P(f"\n[{foot}] K2 on this footing: {'PASS' if K2 else 'FAIL'} (B and C words {'given' if K2 else 'NO WORD'})")
        gmap = lambda p: alpha + beta * p
        R = Resp(foot); R2 = Resp(foot, per_dex=32)
        # ---- where the weights sit (at nu_RAR's y_e)
        yr = C.yNe_of(C.NM1["nu_RAR"], R.eta); e = R.get(yr, True)
        def wq(w):
            w = np.abs(w); c = np.cumsum(w) / w.sum(); return [float(R.G.l10[np.searchsorted(c, q)]) for q in (0.16, 0.5, 0.84)]
        vR = R.G.nodes_of(C.NM1["nu_RAR"])
        res["weights"][foot] = dict(ye_rar=yr, sun_q_log10y_16_50_84=wq(e["q"]), sun_q_times_nuRAR=wq(e["q"] * vR),
                                    wb_proxy_log10y_16_50_84=wq(e["p"]), wb_proxy_times_nuRAR=wq(e["p"] * vR))
        P(f"\n[{foot}] weights at nu_RAR's y_e = {yr:.4f}: Sun |q_j| log10 y 16/50/84 % {wq(e['q'])}, |q_j v_j(RAR)| {wq(e['q'] * vR)}; "
          f"binary proxy p_j {wq(e['p'])}, p_j v_j(RAR) {wq(e['p'] * vR)}")
        for cls in CLASSES:
            # ---- Question A
            for t in TLIST:
                best, feas, rec = scan(R, cls, "A", t=t)
                bd, _, _ = scan(R2, cls, "A", t=t, npts=81)
                q = best[1]["obj"] if best else None; qd = bd[1]["obj"] if bd else None
                w = "NO WORD" if not K1 else ("A KERNEL IN THE BAND PASSES G1" if (q is not None and q <= 1.0) else "NO KERNEL IN THE BAND PASSES G1")
                k3 = None if (q is None or qd is None) else (abs(qd - q) / q if q > 1e-3 else abs(qd - q) / 1.0)
                res["A"][f"{foot}_{cls}_{t}"] = dict(minQ2_overPark=q, ye=best[0]["ye"] if best else None, feasible_ye=feas, word=w,
                                                      doubled=qd, K3_rel=k3, x=best[1]["x"].tolist() if best else None)
                res["K3"][f"A_{foot}_{cls}_{t}"] = k3
                P(f"  A {cls} t {t:.2f}: min |Q2| = {q:.4f} x Park at y_e {best[0]['ye']:.4f} ({feas} feasible y_e); doubled grids {qd:.4f} (K3 {k3:.4f}) -> {w}")
                if t == 0.05:
                    SAVE[f"A_{foot}_{cls}"] = (best[0], best[1])
            # ---- t*: bisection on [0, 0.5]
            lo, hi = 0.0, 0.5
            bh, _, _ = scan(R, cls, "A", t=hi)
            if bh is None or bh[1]["obj"] > 1.0:
                ts = None
            else:
                for _ in range(10):
                    mid = 0.5 * (lo + hi)
                    bm, _, _ = scan(R, cls, "A", t=mid)
                    if bm is not None and bm[1]["obj"] <= 1.0:
                        hi = mid
                    else:
                        lo = mid
                ts = hi
            res["tstar"][f"{foot}_{cls}"] = ts
            P(f"  t* {cls}: {('%.4f dex (bisection to 0.0005)' % ts) if ts is not None else 'none on [0, 0.5]'}")
            # ---- Question B
            best, feas, rec = scan(R, cls, "B")
            bd, _, _ = scan(R2, cls, "B", npts=97)
            if best is None:
                res["B"][f"{foot}_{cls}"] = dict(word="INFEASIBLE" if K1 else "NO WORD", feasible_ye=0)
                P(f"  B {cls}: INFEASIBLE")
            else:
                p = best[1]["obj"]; pdd = bd[1]["obj"] if bd else None; g = gmap(p)
                w = "NO WORD" if not (K1 and K2) else word_boost(g, foot)
                k3 = abs(pdd - p) / abs(p) if (pdd is not None and p != 0) else None
                res["B"][f"{foot}_{cls}"] = dict(maxP=p, gamma_mapped=g, ye=best[0]["ye"], feasible_ye=feas, doubled=pdd,
                                                 gamma_doubled=gmap(pdd) if pdd is not None else None, K3_rel=k3, word=w,
                                                 Q2_overPark=float(best[0]["qrow"] @ best[1]["x"][:R.G.n]), x=best[1]["x"].tolist(),
                                                 ye_on_edge=bool(abs(math.log(best[0]['ye'] / (R.eta * 1e-3))) < 1e-9 or abs(math.log(best[0]['ye'] / R.eta)) < 1e-9))
                res["K3"][f"B_{foot}_{cls}"] = k3
                prof = sorted((ye, o) for ye, o in rec)
                res["B"][f"{foot}_{cls}"]["profile"] = prof
                for ye, o in prof[::6]:
                    P(f"      profile: y_e {ye:.5f} (nu(y_e) {R.eta / ye:.3f}) max P {o if o is None else round(o, 5)}")
                SAVE[f"B_{foot}_{cls}"] = (best[0], best[1])
                P(f"  B {cls}: max P = {p:.5f} -> gamma_v (map) {g:.4f} at y_e {best[0]['ye']:.4f} ({feas} feasible y_e), Q2 {res['B'][f'{foot}_{cls}']['Q2_overPark']:+.3f} x Park; doubled {pdd:.5f} (K3 {k3:.4f}) -> {w}")
            # ---- Question C
            for t in TLIST:
                best, feas, rec = scan(R, cls, "C", t=t)
                bd, _, _ = scan(R2, cls, "C", t=t, npts=81)
                if best is None:
                    w = "INFEASIBLE" if K1 else "NO WORD"
                    res["C"][f"{foot}_{cls}_{t}"] = dict(word=w, feasible_ye=0, doubled_feasible=bd is not None)
                    P(f"  C {cls} t {t:.2f}: {w} (no y_e feasible; doubled grids {'feasible' if bd else 'infeasible'})")
                else:
                    p = best[1]["obj"]; pdd = bd[1]["obj"] if bd else None; g = gmap(p)
                    w = "NO WORD" if not (K1 and K2) else word_boost(g, foot)
                    k3 = abs(pdd - p) / abs(p) if (pdd is not None and p != 0) else None
                    res["C"][f"{foot}_{cls}_{t}"] = dict(maxP=p, gamma_mapped=g, ye=best[0]["ye"], feasible_ye=feas, doubled=pdd, K3_rel=k3,
                                                         word=w, x=best[1]["x"].tolist())
                    res["K3"][f"C_{foot}_{cls}_{t}"] = k3
                    if t == 0.05:
                        SAVE[f"C_{foot}_{cls}"] = (best[0], best[1])
                    P(f"  C {cls} t {t:.2f}: max P = {p:.5f} -> gamma_v (map) {g:.4f} at y_e {best[0]['ye']:.4f}; doubled {pdd} (K3 {k3}) -> {w}")
            # ---- twins (a), (b) on Question B
            ta, _, _ = scan(R, cls, "B", fix_rar=True)
            tb, _, _ = scan(R, cls, "B", g1_mult=100.0)
            pb = res["B"][f"{foot}_{cls}"].get("maxP")
            res["twins"][f"{foot}_{cls}"] = dict(a_infeasible=ta is None, b_rises=(tb is not None and pb is not None and tb[1]["obj"] > pb * (1 + 1e-6)),
                                                 b_value=tb[1]["obj"] if tb else None)
            P(f"  twins {cls}: (a) nu_RAR fixed -> {'INFEASIBLE (as required)' if ta is None else 'FEASIBLE (TWIN FAILS)'}; "
              f"(b) G1 line x 100 -> max P {tb[1]['obj'] if tb else None} ({'rises' if res['twins'][f'{foot}_{cls}']['b_rises'] else 'DOES NOT RISE'})")
        R.save(); R2.save()
    res["not_verified"] = [list(map(lambda z: z if not isinstance(z, float) else float(z), r)) for r in NV]
    P(f"\nprogrammes NOT VERIFIED after projection (D2): {len(NV)}" + (f"; worst {max(r[-1] for r in NV):.3g}" if NV else ""))
    # ---- K3 summary
    vals = [v for v in res["K3"].values() if v is not None]
    res["K3_pass"] = bool(all(v < 0.02 for v in vals))
    P(f"\nK3 {'PASS' if res['K3_pass'] else 'FAIL'}: max change {max(vals):.4f} over {len(vals)} optima")
    # ---- save headline programmes for the certificates and audit
    pickle.dump({k: (L, dict(x=s["x"], obj=s["obj"], fun=s["fun"], duals=s["duals"], worst=s["worst"])) for k, (L, s) in SAVE.items()},
                open(os.path.join(HERE, "cache", "headline_lps.pkl"), "wb"))
    P(f"wall {time.time() - t0:.0f} s")
    json.dump(res, open(os.path.join(HERE, "klp1_lp.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "klp1_lp.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
