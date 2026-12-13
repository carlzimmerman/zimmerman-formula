#!/usr/bin/env python3
"""QW5_G0B_SURFACE / qw5_surf_engine.py

One 2400-shell S-cos run at a time: the frozen device
`fable52_push/FLD1_fold_reach/fld1_shells.py` (0d9227c7d5) executed with CSD1's own text
insertions (`csd1_shells.py`, c7b3195af1: passage counter, S-cos perturbation, the
accounting call) plus the arm hooks frozen in FROZEN_CRITERIA.md section 1:
  ARM=B  : the frozen null device (all substitutions off; control C1).
  ARM=MS : S1 position-only rank enclosed charge in force and wall radius; S2 reflection
           disabled (r<0 mirrored to -r, v -> -v); the QW5 multi-stream continuation.
The lane's fold recorder (FROZEN_CRITERIA.md section 2) runs in the output block and in
the step loop; it changes no state of the integration.

    python3 qw5_surf_engine.py <arm B|MS> <footing> <logMb>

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

import qw5_surf_lib as lib

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
DEV = os.path.join(REPO, "fable52_push", "FLD1_fold_reach", "fld1_shells.py")
RUNS = os.path.join(REPO, "closure_2026_11_14", "CSD1_charge_delivery_at_the_caustic", "runs")
SCRATCH = os.path.join(HERE, "_scratch")
TERMINATION = lib.TERMINATION

ARMS = {"B": 0, "MS": 1}
WS = lib.WS
N_OUT = 2400
POST_WALLCAP = 2700.0
POST_STEPCAP = 4_000_000
POST_RMIN = 1e-3


def stored_run(footing, lM):
    tag = f"csd1_{footing}_M{lM:g}_N2400_A11.3"
    p = os.path.join(RUNS, tag + ".json")
    if not os.path.exists(p):
        # no read-only R_3 surface at this mass (QW5_G0B_POST D5): comparison column off
        return dict(series_cols=["t_since_start_gyr", "R_3_kpc"], series=[[0.0, 0.0], [1.0, 0.0]])
    return json.load(open(p))


def build(arm, footing, lM, out_tag=""):
    code = open(DEV).read()

    def ins(x, y):
        n = code.count(x)
        assert n == 1, f"insertion anchor count {n} != 1: {x!r}"
        return code.replace(x, y)

    # ---- 1: boxes, arm state, fold tracker state (declared before the first acc call)
    code = ins("    DMDbox = [None]\n",
               "    DMDbox = [None]\n"
               "    _tf = [None]\n"
               "    _STOP = [None]\n"
               "    _FULLR = [None]\n"
               "    _side = [None]\n"
               "    _n_out = [0]\n"
               "    _n_in = [0]\n"
               "    _q_out = [0.0]\n"
               "    _q_in = [0.0]\n"
               "    POST_FNS.update(side=_side, nout=_n_out, nin=_n_in, qout=_q_out, qin=_q_in)\n")
    code = ins("    crossed = np.zeros(N, bool)\n",
               "    crossed = np.zeros(N, bool)\n"
               "    nhit = np.zeros(N, int)\n")
    # ---- 2: CSD1's wall-hit counter (identical text; in MS no hit fires)
    code = ins("            rn[hit] = 2 * rw[hit] - rn[hit]; vh[hit] = np.abs(vh[hit])\n",
               "            rn[hit] = 2 * rw[hit] - rn[hit]; vh[hit] = np.abs(vh[hit]); nhit[hit] += 1\n")
    # ---- 3: S-cos initial perturbation (CSD1's own, A = 11.3)
    code = ins("        r = X / (1 + zi) * (1 + r_perturb); v = cos.H_of_a(1 / (1 + zi)) * r\n",
               "        r = X / (1 + zi) * (1 + r_perturb); v = cos.H_of_a(1 / (1 + zi)) * r\n"
               "        if CSD_A > 0:\n"
               "            _d = np.minimum(CSD_A * Mb / MX, 0.3); r = r * (1 - _d / 3); v = cos.H_of_a(1 / (1 + zi)) * r * (1 - _d / 3)\n")
    # ---- 4: S1 rank charge, the step-level fold-zero detector, the IC monotonicity witness
    code = ins("    U = lambda y: a0 * y / (a0 - np.abs(y))\n",
               "    U = lambda y: a0 * y / (a0 - np.abs(y))\n"
               "    ARM = POST_ARM\n"
               "    DXg = np.diff(X)\n"
               "    POST_META['Jmin_IC'] = float(np.min(np.diff(r0copy) / DXg))\n"
               "    JM = [None, None, None]\n"
               "    def jm(tt, rr):\n"
               "        Jc = np.diff(rr) / DXg\n"
               "        cur = float(np.min(Jc)); im = int(np.argmin(Jc))\n"
               "        if JM[0] is None:\n"
               "            JM[0], JM[1], JM[2] = cur, float(tt), im\n"
               "            return\n"
               "        if _tf[0] is None and JM[0] > 0.0 and cur <= 0.0:\n"
               "            w = JM[0] / (JM[0] - cur) if (JM[0] - cur) != 0 else 0.0\n"
               "            _tf[0] = dict(t0=JM[1], t1=float(tt), J0=JM[0], J1=cur, i0=int(JM[2]), i1=im,\n"
               "                          tstar=JM[1] + w * (float(tt) - JM[1]), w=w)\n"
               "        JM[0], JM[1], JM[2] = cur, float(tt), im\n"
               "    def qtot(ra, dist=None):\n"
               "        src = _FULLR[0] if dist is None else dist\n"
               "        o = np.argsort(src); rs = src[o]; cum = np.cumsum(dM[o])\n"
               "        i = np.searchsorted(rs, ra, side='right') - 1\n"
               "        ii = np.clip(i, 0, len(src) - 1)\n"
               "        return np.where(i >= 0, cum[ii], 0.0)\n")
    # ---- 5: loop guards (wall cap / step cap / r_min / non-finite)
    code = ins("    while t < tend:\n",
               "    while t < tend:\n"
               "        if nsteps >= POST_STEPCAP or time.time() - T0 > POST_WALLCAP:\n"
               "            _STOP[0] = 'STEPCAP' if nsteps >= POST_STEPCAP else 'WALLCAP'; break\n"
               "        if not np.all(np.isfinite(r)) or float(np.min(r)) < POST_RMIN:\n"
               "            _STOP[0] = 'NONFINITE_OR_RMIN'; break\n")
    # ---- 6: S1 in acc
    code = ins("        MXs = MX if idx is None else MX[idx]\n",
               "        MXs = MX if idx is None else MX[idx]\n"
               "        if idx is None:\n"
               "            _FULLR[0] = r\n"
               "        if ARM == 1:\n"
               "            MXs = qtot(r)\n")
    # ---- 7: S1 in the law term
    code = ins("        if law == 'on':\n"
               "            if idx is None:\n"
               "                mp = mpi(t, r)\n",
               "        if law == 'on':\n"
               "            if idx is None:\n"
               "                mp = mpi(t, r) if ARM != 1 else qtot(r) - (4 * math.pi / 3) * nbar(t) * r ** 3\n")
    # ---- 8: S2 wall fed with the rank charge (in MS it is never hit)
    code = ins("        m = np.maximum(MX - (4 * math.pi / 3) * nbar(t) * r ** 3, 0.0)\n",
               "        m = np.maximum((qtot(r) if ARM == 1 else MX) - (4 * math.pi / 3) * nbar(t) * r ** 3, 0.0)\n")
    # ---- 9: S2 reflection off in MS, central passage kept
    code = ins("        hit = rn < rw\n",
               "        hit = (rn < rw) if ARM != 1 else np.zeros(N, bool)\n"
               "        if ARM == 1:\n"
               "            neg = rn < 0.0\n"
               "            if neg.any():\n"
               "                rn[neg] = -rn[neg]; vh[neg] = -vh[neg]\n")
    # ---- 10: step-level fold tracker call, first-inversion time, CSD1 + lane columns
    code = ins("        inv = np.where(np.diff(r) <= 0)[0]\n        if len(inv):\n",
               "        jm(t, r)\n"
               "        inv = np.where(np.diff(r) <= 0)[0]\n"
               "        if len(inv) and _tf[0] is None:\n"
               "            _tf[0] = t\n"
               "        if len(inv):\n")
    code = ins("                       float(crossed.mean())])\n",
               "                       float(crossed.mean())] + [float(r[nhit >= k].max()) if (nhit >= k).any() else 0.0 for k in (1, 2, 3)]\n"
               "                       + CSD_EXTRA(t, cos, r, v, X, dM, crossed, nhit, nbar(t), Mb, a0, rf, rta))\n")
    # ---- 11: meta out of the closure
    code = ins("    return {'reads_end': reads_end",
               "    _tj = _tf[0] if isinstance(_tf[0], dict) else None\n"
               "    POST_META.update(tf=(_tj['tstar'] if _tj else _tf[0]), tf_gyr=((_tj['tstar'] if _tj else _tf[0]) - ti) * L.TU if _tf[0] else None,\n"
               "                     tf_bracket=_tj, stop=_STOP[0], nout=_n_out[0], nin=_n_in[0],\n"
               "                     qout=_q_out[0], qin=_q_in[0], qtotal=float(MX[-1]), halfz_mass=float(dM.sum()),\n"
               "                     rmin=float(np.min(r)), rmax=float(np.max(r)), steps2=int(nsteps), ti=float(ti), TU=float(L.TU))\n"
               "    return {'reads_end': reads_end")

    SNAP = {}
    POST_FNS = {}
    ZSNAP = (0.0, 0.5, 1.0, 2.2, 3.0, 4.4)
    GRID = np.logspace(-2, 1, 61)

    def csd_extra(t, cos, r, v, X, dM_, crossed, nhit_, nbar_, Mb, a0, rf, rta):
        # ---------------- CSD1's own 72-column accounting (csd1_shells.csd_extra, verbatim
        # logic; mutate='' so rcount = r). Reproduced so the null arm is comparable
        # column-for-column with the stored runs.
        z = 1.0 / cos.a_of_t(t) - 1.0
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
            C = float(lib.mph(R, Mb, a0))
            Cp = float((lib.mph(R * (1 + 1e-5), Mb, a0) - lib.mph(R * (1 - 1e-5), Mb, a0)) / (2e-5 * R))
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
            rr = rs[sel]; D = cum[sel] / np.array([lib.mph(x, Mb, a0) for x in rr])
            ge = np.where(D >= 1)[0]; lt = np.where(D < 1)[0]
            req = float(rr[ge].max()) if len(ge) else 0.0; rlt = float(rr[lt].min()) if len(lt) else 0.0
            dmax = float(D.max()); rdmax = float(rr[int(np.argmax(D))])
        else:
            req = rlt = dmax = rdmax = float("nan")
        out += [req, rlt, dmax, rdmax]
        out += [Q(R)[0] / float(lib.mph(R, Mb, a0)) for R in (10.0, 30.0, 100.0, 300.0)]
        for zs in ZSNAP:
            if zs not in SNAP and z <= zs and rf > 0:
                RG = GRID * rf; qq = np.array([Q(x)[0] for x in RG])
                SNAP[zs] = dict(z=float(z), R_fold=float(rf), r_over_Rfold=GRID.tolist(),
                                D=(qq / np.array([lib.mph(x, Mb, a0) for x in RG])).tolist())
        # ---------------- QW5_G0B_SURFACE columns (FROZEN_CRITERIA sections 2-3)
        st = lib.surface_of(r, X, rta)
        Rf = st["Rf"]
        out += [float(rta), float(Rf), float(st["Rfin"]), int(st["n_rta"]), int(st["n_all"]),
                int(st["i_fold"]), float(st["Jmin"])]
        if Rf > 0:
            Qf = lib.q_of(rs, cum, Rf, strict=False)
            Qs = lib.q_of(rs, cum, Rf, strict=True)
            C = float(lib.mph(Rf, Mb, a0))
            Cp = float((lib.mph(Rf * (1 + 1e-5), Mb, a0) - lib.mph(Rf * (1 - 1e-5), Mb, a0)) / (2e-5 * Rf))
            Nin = Cp / (4.0 * math.pi * Rf * Rf)
            out += [float(Qf), float(C), float(Qf / C), float(Qs), float(Nin)]
            for w in WS:
                Nout, vout, Nfin = lib.band_of(r, v, dM_, Rf, w)
                out += [float(Nout), float(vout)]
        else:
            out += [0.0] * (5 + 2 * len(WS))
        # record R_3 comparison (read-only; 0 where no stored surface exists)
        R3 = POST_FNS["rext"](t)
        if R3 > 0:
            Q3 = lib.q_of(rs, cum, R3, strict=True)
            C3 = float(lib.mph(R3, Mb, a0))
            N3, v3, _ = lib.band_of(r, v, dM_, R3, 0.05)
            out += [float(R3), float(Q3 / C3), float(C3), float(N3), float(v3)]
        else:
            out += [0.0, 0.0, 0.0, 0.0, 0.0]
        # exact count ledger at the moving surface (side = r <= Rf, consistent with Qf)
        side = (r <= Rf) if Rf > 0 else None
        if side is not None:
            if POST_FNS["side"][0] is None:
                POST_FNS["side"][0] = side
            else:
                prev = POST_FNS["side"][0]
                xi = (~prev) & side      # entered
                xo = prev & (~side)      # left
                POST_FNS["nout"][0] += int(np.sum(xo))
                POST_FNS["nin"][0] += int(np.sum(xi))
                POST_FNS["qout"][0] += float(dM_[xo].sum())
                POST_FNS["qin"][0] += float(dM_[xi].sum())
                POST_FNS["side"][0] = side
        out += [float(POST_FNS["nout"][0]), float(POST_FNS["nin"][0]),
                float(POST_FNS["qout"][0]), float(POST_FNS["qin"][0])]
        out += [float(lib.req_of(rs, cum, Mb, a0, rta))]
        out += [float(lib.q_of(rs, cum, R, strict=True) / lib.mph(R, Mb, a0)) for R in (10.0, 30.0, 100.0, 300.0)]
        return out

    NS = {"__file__": DEV, "__name__": "fld1_shells_qw5surf"}
    NS["CSD_EXTRA"] = csd_extra
    NS["CSD_A"] = 11.3
    NS["POST_FNS"] = POST_FNS
    NS["POST_ARM"] = ARMS[arm]
    NS["POST_META"] = {}
    NS["POST_WALLCAP"] = POST_WALLCAP
    NS["POST_STEPCAP"] = POST_STEPCAP
    NS["POST_RMIN"] = POST_RMIN
    st = stored_run(footing, lM)
    c = st["series_cols"]
    S = np.array(st["series"], float)
    NS["POST_REXT"] = (S[:, c.index("t_since_start_gyr")].copy(), S[:, c.index("R_3_kpc")].copy())
    _rt, _rR = NS["POST_REXT"]

    def _rext(tt):
        return float(np.interp(tt, _rt, _rR))
    POST_FNS["rext"] = _rext

    # IC snapshot for the monotonicity witness (r0copy is read at the S1 anchor)
    exec(compile(code, DEV, "exec"), NS)
    # r0copy must exist before run(); insert it through the namespace as a global
    NS["r0copy"] = (NS["POST_REXT"][0] * 0.0).copy()  # placeholder replaced below
    L0 = NS["L"]
    KD1 = NS["KD1"]; cos0 = L0.Cosmo(KD1["footings"][footing]["setting"]["h"],
                                     KD1["footings"][footing]["setting"]["omega_d"],
                                     KD1["footings"][footing]["setting"]["omega_b"])
    Mb0 = 10 ** lM
    if True:
        XM0 = (Mb0 / ((4 * math.pi / 3) * cos0.nbar0)) ** (1 / 3)
        X0 = np.logspace(math.log10(0.03 * XM0), math.log10(15 * XM0), N_OUT)
        MX0 = (4 * math.pi / 3) * cos0.nbar0 * X0 ** 3
        MXvers = MX0
        _d0 = np.minimum(11.3 * Mb0 / MX0, 0.3)
        r0 = X0 / 11.0 * (1 - _d0 / 3)
        NS["r0copy"] = r0
    res = NS["run"](footing, lM, mode="hubble", law="on", N=N_OUT, grid="scaled")

    COLS = ["t_since_start_gyr", "z", "R_fold_kpc", "R_ta_kpc", "fraction_crossed",
            "R_1_kpc", "R_2_kpc", "R_3_kpc"]
    for nm in ("k1", "k2", "k3", "half"):
        COLS += [f"D_{nm}", f"Dexc_{nm}", f"Dunc_{nm}", f"Claw_{nm}", f"Nin_{nm}"]
        for w in WS:
            COLS += [f"Nout_w{w:g}_{nm}", f"vout_w{w:g}_{nm}", f"Nflowin_w{w:g}_{nm}"]
    COLS += ["R_eq_kpc", "R_first_short_kpc", "D_max_1kpc_to_Rta", "r_at_D_max_kpc"]
    COLS += ["read_10", "read_30", "read_100", "read_300"]
    assert len(COLS) == 72, len(COLS)
    EXT = ["Rta_use_kpc", "Rf_kpc", "Rfin_kpc", "nfold_rta", "nfold_all", "ifold", "Jmin_f",
           "Qf", "Cf", "Df", "Qf_strict", "Nin_f"]
    for w in WS:
        EXT += [f"Nout_w{w:g}", f"vout_w{w:g}"]
    EXT += ["Rext_kpc", "Dext", "Cext", "Nout_ext", "vout_ext",
            "nout_f", "nin_f", "qout_f", "qin_f", "Req_f",
            "read_10_f", "read_30_f", "read_100_f", "read_300_f"]
    Sarr = np.array(res["series"])
    assert Sarr.shape[1] == len(COLS) + len(EXT), (Sarr.shape, len(COLS) + len(EXT))
    meta = dict(NS["POST_META"])
    out = dict(lane="QW5_G0B_SURFACE", arm=arm, arm_code=ARMS[arm], footing=footing, logMb=lM,
               series_cols=COLS + EXT, series=res["series"], meta=meta,
               R_fold_end_kpc=res["R_fold_end_kpc"], R_ta_end_kpc=res["R_ta_end_kpc"],
               charge_turned_around_over_Mb=res["charge_turned_around_over_Mb"],
               steps=res["steps"], wall_s=res["wall_s"],
               note="Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; changes no gate word.")
    os.makedirs(SCRATCH, exist_ok=True)
    name = out_tag or f"run_{arm}_{footing}_M{lM:g}"
    json.dump(out, open(os.path.join(SCRATCH, name + ".json"), "w"))
    i3 = COLS + EXT
    last = res["series"][-1]
    print(f"{arm:3s} {footing:9s} logM {lM:5.2f}: steps {res['steps']}, wall {res['wall_s']:.0f}s, "
          f"stop {meta.get('stop')}, tf_gyr {meta.get('tf_gyr')}, "
          f"Rf(end) {last[i3.index('Rf_kpc')]:.2f} kpc, Df(end) {last[i3.index('Df')]:.5f}, "
          f"nfold(end) {last[i3.index('nfold_rta')]:.0f}, rmin {meta.get('rmin'):.4f}")
    print(f"     tf bracket: {meta.get('tf_bracket')}")
    print(TERMINATION)


if __name__ == "__main__":
    arm, footing, lM = sys.argv[1], sys.argv[2], float(sys.argv[3])
    t0 = time.time()
    build(arm, footing, lM)
    print(f"     wall total {time.time() - t0:.0f}s")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
