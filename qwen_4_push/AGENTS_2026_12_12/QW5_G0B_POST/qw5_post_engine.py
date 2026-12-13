#!/usr/bin/env python3
"""QW5_G0B_POST / qw5_post_engine.py

One 2400-shell S-cos run at a time: the frozen device
`fable52_push/FLD1_fold_reach/fld1_shells.py` executed with
`closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/csd1_shells.py`'s own text
insertions (passage counter, S-cos perturbation, the 72-column accounting) plus the
arm hooks frozen in FROZEN_CRITERIA.md section 1 (S1 rank enclosed charge, S2 wall
off / rank wall, S3 QW5 pressure channel). Nothing on disk in the read-only folders
is changed; every insertion asserts it fires exactly once.

    python3 qw5_post_engine.py <arm> <footing> <logMb>
        arm in B (frozen null) | MS (multi-stream, wall off) |
                 MSW (rank charge, wall kept) | P (frozen + pressure 1x) | P10 (10x)

Writes `_scratch/run_<arm>_<footing>_M<logMb>.json` and prints one summary line.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import math
import os
import sys
import time

import numpy as np

sys.dont_write_bytecode = True

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
DEV = os.path.join(REPO, "fable52_push", "FLD1_fold_reach", "fld1_shells.py")
RUNS = os.path.join(REPO, "closure_2026_11_14", "CSD1_charge_delivery_at_the_caustic", "runs")
SCRATCH = os.path.join(HERE, "_scratch")

TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
               "pooled; adopts nothing; changes no gate word.")

ARMS = {"B": 0, "MS": 1, "MSW": 2, "P": 3, "P10": 3, "MSC": 4}
# QW5_FORMATION_CONT T2(ii): c_s2_crit (local units) x a0 r_M -> physical c_s^2.
CS2_CRIT = {"canonical": 6.494e-07, "alt": 6.043e-07}
A0RM = {"canonical": 2.6434e10, "alt": 2.9064e10}   # m^2 s^-2, QW5 report section 3
PRESS_MULT = {"P": 1.0, "P10": 10.0}
WS = (0.05, 0.10, 0.20)
ZSNAP = (0.0, 0.5, 1.0, 2.2, 3.0, 4.4)
GRID = np.logspace(-2, 1, 61)
POST_WALLCAP = 2700.0
POST_STEPCAP = 4_000_000
POST_RMIN = 1e-3
POST_FRAC = 0.8


def stored_run(footing, lM):
    tag = f"csd1_{footing}_M{lM:g}_N2400_A11.3"
    p = os.path.join(RUNS, tag + ".json")
    if not os.path.exists(p):
        # no read-only surface at this mass: the extension columns are switched off
        return dict(series_cols=["t_since_start_gyr", "R_3_kpc"], series=[[0.0, 0.0], [1.0, 0.0]])
    return json.load(open(p))


def mph(R, Mb, a0, L, G, EPS):
    """The device's own phantom mass of the softened point baryon (csd1_shells.mph)."""
    gN = G * Mb * R / (R * R + EPS * EPS) ** 1.5
    return R * R * (L.law_g(gN, a0) - gN) / G


def build(arm, footing, lM, ton=None):
    code = open(DEV).read()

    def ins(x, y):
        n = code.count(x)
        assert n == 1, f"insertion anchor count {n} != 1: {x!r}"
        return code.replace(x, y)

    # ---- insertion 1: counters, boxes, arm state (declared before the first acc call)
    code = ins("    DMDbox = [None]\n",
               "    DMDbox = [None]\n"
               "    _tf = [None]\n"
               "    _STOP = [None]\n"
               "    _n_out = [0]\n"
               "    _n_in = [0]\n"
               "    _q_out = [0.0]\n"
               "    _q_in = [0.0]\n"
               "    _TON = [POST_TON]\n"
               "    _FULLR = [None]\n"
               "    _side = [None]\n"
               "    POST_FNS.update(side=_side, nout=_n_out, nin=_n_in, qout=_q_out, qin=_q_in)\n")
    code = ins("    crossed = np.zeros(N, bool)\n",
               "    crossed = np.zeros(N, bool)\n"
               "    nhit = np.zeros(N, int)\n")

    # ---- insertion 2: wall-hit counter (CSD1's own)
    code = ins("            rn[hit] = 2 * rw[hit] - rn[hit]; vh[hit] = np.abs(vh[hit])\n",
               "            rn[hit] = 2 * rw[hit] - rn[hit]; vh[hit] = np.abs(vh[hit]); nhit[hit] += 1\n")

    # ---- insertion 3: S-cos initial perturbation (CSD1's own, A = 11.3)
    code = ins("        r = X / (1 + zi) * (1 + r_perturb); v = cos.H_of_a(1 / (1 + zi)) * r\n",
               "        r = X / (1 + zi) * (1 + r_perturb); v = cos.H_of_a(1 / (1 + zi)) * r\n"
               "        if CSD_A > 0:\n"
               "            _d = np.minimum(CSD_A * Mb / MX, 0.3); r = r * (1 - _d / 3); v = cos.H_of_a(1 / (1 + zi)) * r * (1 - _d / 3)\n")

    # ---- insertion 4: arm helpers in the run() closure (S1/S3) and the prescribed surface
    code = ins("    U = lambda y: a0 * y / (a0 - np.abs(y))\n",
               "    U = lambda y: a0 * y / (a0 - np.abs(y))\n"
               "    ARM = POST_ARM\n"
               "    _rt, _rR = POST_REXT\n"
               "    _rti = ti + np.asarray(_rt, float) / L.TU\n"
               "    _rRv = np.asarray(_rR, float)\n"
               "    def rext(tt):\n"
               "        return float(np.interp(tt, _rti, _rRv))\n"
               "    POST_FNS['rext'] = rext\n"
               "    def qtot(ra, dist=None):\n"
               "        src = _FULLR[0] if dist is None else dist\n"
               "        o = np.argsort(src); rs = src[o]; cum = np.cumsum(dM[o])\n"
               "        i = np.searchsorted(rs, ra, side='right') - 1\n"
               "        ii = np.clip(i, 0, len(src) - 1)\n"
               "        return np.where(i >= 0, cum[ii], 0.0)\n"
               "    def qtot_cic(ra):\n"
               "        src = _FULLR[0]\n"
               "        lo = max(float(np.min(src)), 1e-4); hi = float(np.max(src))\n"
               "        if not np.isfinite(lo) or not np.isfinite(hi) or hi <= lo:\n"
               "            return np.zeros(len(ra))\n"
               "        xg = np.logspace(math.log10(lo), math.log10(hi), 1201)\n"
               "        dep = np.zeros(len(xg))\n"
               "        j = np.searchsorted(xg, src, side='right') - 1\n"
               "        j = np.clip(j, 0, len(xg) - 2)\n"
               "        fr = (src - xg[j]) / (xg[j + 1] - xg[j])\n"
               "        np.add.at(dep, j, dM * (1.0 - fr)); np.add.at(dep, j + 1, dM * fr)\n"
               "        return np.interp(ra, xg, np.cumsum(dep))\n"
               "    def pforce(ra, cs2):\n"
               "        o = np.argsort(ra); rs = ra[o]\n"
               "        d = np.diff(rs)\n"
               "        if np.any(d <= 0.0):\n"
               "            return np.zeros(len(ra))\n"
               "        rho = 1.0 / (rs[1:] ** 3 - rs[:-1] ** 3)\n"
               "        xh = 0.5 * (rs[:-1] + rs[1:])\n"
               "        den = rho[1:] + rho[:-1]\n"
               "        ratio = np.where(den > 0, (rho[1:] - rho[:-1]) / np.where(den > 0, den, 1.0), 0.0)\n"
               "        dxh = np.maximum(xh[1:] - xh[:-1], 1e-300)\n"
               "        ap = np.zeros(len(rs))\n"
               "        ap[1:-1] = -2.0 * cs2 * ratio / dxh\n"
               "        ap[0] = -2.0 * cs2 / max(d[0], 1e-300)\n"
               "        ap[-1] = +2.0 * cs2 / max(d[-1], 1e-300)\n"
               "        out = np.empty_like(ap); out[o] = ap\n"
               "        return out\n")

    # ---- insertion 5: loop guards (wall cap / step cap / r_min / non-finite)
    code = ins("    while t < tend:\n",
               "    while t < tend:\n"
               "        if nsteps >= POST_STEPCAP or time.time() - T0 > POST_WALLCAP:\n"
               "            _STOP[0] = 'STEPCAP' if nsteps >= POST_STEPCAP else 'WALLCAP'; break\n"
               "        if not np.all(np.isfinite(r)) or float(np.min(r)) < POST_RMIN:\n"
               "            _STOP[0] = 'NONFINITE_OR_RMIN'; break\n")

    # ---- insertion 6: S1 in acc (enclosed charge) -- both force terms
    code = ins("        MXs = MX if idx is None else MX[idx]\n",
               "        MXs = MX if idx is None else MX[idx]\n"
               "        if idx is None:\n"
               "            _FULLR[0] = r\n"
               "        if ARM in (1, 2):\n"
               "            MXs = qtot(r)\n"
               "        elif ARM == 4:\n"
               "            MXs = qtot_cic(r)\n")

    # ---- insertion 7: S1 in the law term (idx=None path) and S3 pressure in acc
    code = ins("        if law == 'on':\n"
               "            if idx is None:\n"
               "                mp = mpi(t, r)\n",
               "        if law == 'on':\n"
               "            if idx is None:\n"
               "                mp = mpi(t, r) if ARM not in (1, 2, 4) else (qtot(r) if ARM in (1, 2) else qtot_cic(r)) - (4 * math.pi / 3) * nbar(t) * r ** 3\n")
    code = ins("            g = g + U(y)\n        return g\n",
               "            g = g + U(y)\n"
               "        if ARM == 3 and idx is None and _TON[0] is not None and t >= _TON[0]:\n"
               "            g = g + pforce(r, POST_CS2)\n"
               "        return g\n")

    # ---- insertion 8: S2 wall (rank charge for ARM 1/2)
    code = ins("        m = np.maximum(MX - (4 * math.pi / 3) * nbar(t) * r ** 3, 0.0)\n",
               "        m = np.maximum((qtot(r, r) if ARM in (1, 2) else MX) - (4 * math.pi / 3) * nbar(t) * r ** 3, 0.0)\n")

    # ---- insertion 9: S2 reflection off for ARM 1 (multi-stream pass-through)
    code = ins("        hit = rn < rw\n",
               "        hit = (rn < rw) if ARM not in (1, 4) else np.zeros(N, bool)\n"
               "        if ARM in (1, 4):\n"
               "            neg = rn < 0.0\n"
               "            if neg.any():\n"
               "                rn[neg] = -rn[neg]; vh[neg] = -vh[neg]\n")

    # ---- insertion 10: first label inversion time (pressure switch-on) + CSD1 columns
    code = ins("        inv = np.where(np.diff(r) <= 0)[0]\n        if len(inv):\n",
               "        inv = np.where(np.diff(r) <= 0)[0]\n"
               "        if len(inv) and _tf[0] is None:\n"
               "            _tf[0] = t\n"
               "        if len(inv):\n")
    code = ins("                       float(crossed.mean())])\n",
               "                       float(crossed.mean())] + [float(r[nhit >= k].max()) if (nhit >= k).any() else 0.0 for k in (1, 2, 3)]\n"
               "                       + CSD_EXTRA(t, cos, r, v, X, dM, crossed, nhit, nbar(t), Mb, a0, rf, rta))\n")

    # ---- insertion 11: meta out of the closure
    code = ins("    return {'reads_end': reads_end",
               "    POST_META.update(tf=_tf[0], ton=_TON[0], stop=_STOP[0], nout=_n_out[0], nin=_n_in[0],\n"
               "                     qout=_q_out[0], qin=_q_in[0], qtotal=float(MX[-1]),\n"
               "                     rmin=float(np.min(r)), rmax=float(np.max(r)), steps2=int(nsteps))\n"
               "    return {'reads_end': reads_end")

    # ---------------------------------------------------------------- accounting block
    SNAP = {}
    POST_FNS = {}

    def csd_extra(t, cos, r, v, X, dM_, crossed, nhit_, nbar_, Mb, a0, rf, rta):
        z = 1 / cos.a_of_t(t) - 1
        rcount = r
        o = np.argsort(rcount); rs = rcount[o]; cum = np.cumsum(dM_[o])
        cum_unc = np.cumsum((dM_ * ~crossed)[o])

        def Q(R):
            if R <= 0:
                return 0.0, 0.0
            i = np.searchsorted(rs, R, side="left")
            return (float(cum[i - 1]) if i > 0 else 0.0), (float(cum_unc[i - 1]) if i > 0 else 0.0)

        Rk = [float(r[nhit_ >= k].max()) if (nhit_ >= k).any() else 0.0 for k in (1, 2, 3)] + [0.5 * rf]
        out = []
        for R in Rk:
            if R <= 0:
                out += [0.0] * (5 + 3 * len(WS)); continue
            q, qu = Q(R)
            C = float(mph(R, Mb, a0, L, G, EPS))
            Cp = float((mph(R * (1 + 1e-5), Mb, a0, L, G, EPS) - mph(R * (1 - 1e-5), Mb, a0, L, G, EPS)) / (2e-5 * R))
            Nin = Cp / (4 * math.pi * R * R)
            row = [q / C, (q - (4 * math.pi / 3) * nbar_ * R ** 3) / C, qu / C, C, Nin]
            for w in WS:
                m = (r >= R) & (r < (1 + w) * R); vol = (4 * math.pi / 3) * R ** 3 * ((1 + w) ** 3 - 1)
                mi = (r >= (1 - w) * R) & (r < R); voli = (4 * math.pi / 3) * R ** 3 * (1 - (1 - w) ** 3)
                Mo = float(dM_[m].sum())
                row += [Mo / vol, float((dM_[m] * v[m]).sum() / Mo) if Mo > 0 else float("nan"), float(dM_[mi].sum()) / voli]
            out += row
        sel = (rs >= 1.0) & (rs <= max(rta, 1.0))
        if sel.any():
            rr = rs[sel]; D = cum[sel] / np.array([mph(x, Mb, a0, L, G, EPS) for x in rr])
            ge = np.where(D >= 1)[0]; lt = np.where(D < 1)[0]
            req = float(rr[ge].max()) if len(ge) else 0.0; rlt = float(rr[lt].min()) if len(lt) else 0.0
            dmax = float(D.max()); rdmax = float(rr[int(np.argmax(D))])
        else:
            req = rlt = dmax = rdmax = float("nan")
        out += [req, rlt, dmax, rdmax]
        out += [Q(R)[0] / float(mph(R, Mb, a0, L, G, EPS)) for R in (10.0, 30.0, 100.0, 300.0)]
        for zs in ZSNAP:
            if zs not in SNAP and z <= zs and rf > 0:
                RG = GRID * rf; qq = np.array([Q(x)[0] for x in RG])
                SNAP[zs] = dict(z=float(z), R_fold=float(rf), r_over_Rfold=GRID.tolist(),
                                D=(qq / np.array([mph(x, Mb, a0, L, G, EPS) for x in RG])).tolist())
        # ---- this lane: the prescribed record surface R_3^frozen(t)
        R = POST_FNS["rext"](t)
        sd = POST_FNS["side"]
        if R > 0:
            q, qu = Q(R)
            C = float(mph(R, Mb, a0, L, G, EPS))
            Cp = float((mph(R * (1 + 1e-5), Mb, a0, L, G, EPS) - mph(R * (1 - 1e-5), Mb, a0, L, G, EPS)) / (2e-5 * R))
            Nin = Cp / (4 * math.pi * R * R)
            ext = [R, q / C, C, Nin]
            for w in WS:
                m = (r >= R) & (r < (1 + w) * R); vol = (4 * math.pi / 3) * R ** 3 * ((1 + w) ** 3 - 1)
                mi = (r >= (1 - w) * R) & (r < R); voli = (4 * math.pi / 3) * R ** 3 * (1 - (1 - w) ** 3)
                Mo = float(dM_[m].sum())
                ext += [Mo / vol, float((dM_[m] * v[m]).sum() / Mo) if Mo > 0 else float("nan"),
                        float(dM_[mi].sum()) / voli]
            side = r < R
            if sd[0] is None:
                sd[0] = side
            else:
                xi = (~sd[0]) & side          # outside -> inside: inward
                xo = sd[0] & (~side)          # inside -> outside: outward
                POST_FNS["nout"][0] += int(np.sum(xo))
                POST_FNS["nin"][0] += int(np.sum(xi))
                POST_FNS["qout"][0] += float(dM_[xo].sum())
                POST_FNS["qin"][0] += float(dM_[xi].sum())
                sd[0] = side
            ext += [float(q), float(POST_FNS["nout"][0]), float(POST_FNS["nin"][0]),
                    float(POST_FNS["qout"][0]), float(POST_FNS["qin"][0])]
        else:
            ext = [0.0, 0.0, 0.0, 0.0] + [0.0] * (3 * len(WS)) + [0.0, float(POST_FNS["nout"][0]),
                                                                  float(POST_FNS["nin"][0]),
                                                                  float(POST_FNS["qout"][0]),
                                                                  float(POST_FNS["qin"][0])]
        out += ext
        return out

    NS = {"__file__": DEV, "__name__": "fld1_shells_qw5post"}
    NS["CSD_EXTRA"] = csd_extra
    NS["CSD_A"] = 11.3
    NS["POST_FNS"] = POST_FNS
    NS["POST_ARM"] = ARMS[arm]
    NS["POST_CS2"] = PRESS_MULT.get(arm, 1.0) * CS2_CRIT[footing] * A0RM[footing] / 1e6   # (km/s)^2
    NS["POST_FRAC"] = POST_FRAC
    NS["POST_TON"] = ton
    NS["POST_WALLCAP"] = POST_WALLCAP
    NS["POST_STEPCAP"] = POST_STEPCAP
    NS["POST_RMIN"] = POST_RMIN
    NS["POST_META"] = {}
    st = stored_run(footing, lM)
    c = st["series_cols"]
    S = np.array(st["series"], float)
    NS["POST_REXT"] = (S[:, c.index("t_since_start_gyr")].copy(), S[:, c.index("R_3_kpc")].copy())

    exec(compile(code, DEV, "exec"), NS)
    L = NS["L"]; EPS = NS["EPS"]; G = L.G
    res = NS["run"](footing, lM, mode="hubble", law="on", N=2400, grid="scaled")

    COLS = ["t_since_start_gyr", "z", "R_fold_kpc", "R_ta_kpc", "fraction_crossed",
            "R_1_kpc", "R_2_kpc", "R_3_kpc"]
    for nm in ("k1", "k2", "k3", "half"):
        COLS += [f"D_{nm}", f"Dexc_{nm}", f"Dunc_{nm}", f"Claw_{nm}", f"Nin_{nm}"]
        for w in WS:
            COLS += [f"Nout_w{w:g}_{nm}", f"vout_w{w:g}_{nm}", f"Nflowin_w{w:g}_{nm}"]
    COLS += ["R_eq_kpc", "R_first_short_kpc", "D_max_1kpc_to_Rta", "r_at_D_max_kpc"]
    COLS += ["read_10", "read_30", "read_100", "read_300"]
    EXT = ["Rext_kpc", "Dext", "Cext", "Ninext"]
    for w in WS:
        EXT += [f"Nout_w{w:g}_ext", f"vout_w{w:g}_ext", f"Nflowin_w{w:g}_ext"]
    EXT += ["Qext", "nout_ext", "nin_ext", "qout_ext", "qin_ext"]
    Sarr = np.array(res["series"])
    assert Sarr.shape[1] == len(COLS) + len(EXT), (Sarr.shape, len(COLS) + len(EXT))
    meta = dict(NS["POST_META"])
    out = dict(lane="QW5_G0B_POST", arm=arm, arm_code=ARMS[arm], footing=footing, logMb=lM,
               cs2_km2s2=NS["POST_CS2"], frac=POST_FRAC,
               series_cols=COLS + EXT, series=res["series"],
               snapshots={f"{k:g}": v for k, v in SNAP.items()},
               reads_end=res["reads_end"], R_fold_end_kpc=res["R_fold_end_kpc"],
               R_ta_end_kpc=res["R_ta_end_kpc"],
               charge_turned_around_over_Mb=res["charge_turned_around_over_Mb"],
               steps=res["steps"], wall_s=res["wall_s"], meta=meta,
               note="Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; changes no gate word.")
    os.makedirs(SCRATCH, exist_ok=True)
    name = os.path.join(SCRATCH, f"run_{arm}_{footing}_M{lM:g}.json")
    json.dump(out, open(name, "w"))
    i3 = COLS + EXT
    print(f"{arm:3s} {footing:9s} logM {lM:5.2f}: steps {res['steps']}, wall {res['wall_s']:.0f}s, "
          f"stop {meta.get('stop')}, tf {meta.get('tf')}, R_3(end) {res['series'][-1][i3.index('R_3_kpc')]:.1f} kpc, "
          f"D_3(end) {res['series'][-1][i3.index('D_k3')]:.5f}, D_ext(end) {res['series'][-1][i3.index('Dext')]:.5f}, "
          f"turned {res['charge_turned_around_over_Mb']:.2f} M_b, rmin {meta.get('rmin'):.4f} kpc")
    print(TERMINATION)


if __name__ == "__main__":
    arm, footing, lM = sys.argv[1], sys.argv[2], float(sys.argv[3])
    ton = float(sys.argv[4]) if len(sys.argv) > 4 else None
    t0 = time.time()
    build(arm, footing, lM, ton)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
