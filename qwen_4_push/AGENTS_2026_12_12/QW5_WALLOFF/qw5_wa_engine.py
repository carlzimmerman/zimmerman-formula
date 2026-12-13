#!/usr/bin/env python3
"""QW5_WALLOFF / qw5_wa_engine.py

One 2400-shell S-cos run at a time: the frozen device
`fable52_push/FLD1_fold_reach/fld1_shells.py` executed with
`closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/csd1_shells.py`'s own text
insertions (passage counter, S-cos perturbation, the 72-column accounting) plus the
arm hooks frozen in FROZEN_CRITERIA.md sections 4-5. Nothing on disk in the read-only
folders is changed; every insertion asserts it fires exactly once.

    python3 qw5_wa_engine.py <arm> <footing> <logMb> [ton]
        arm in B  (frozen null)      | MS (multi-stream, wall off)  |
                MSD (MS + trace)     | EB (exact barrier r_t)       |
                EBQ (hard exclusion r_Q) | EBK (1.01 r_t)          |
                EBC (clip removed, no reflection) | EBF (device wall restored)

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

# ARM codes: 0 frozen null, 1 MS (S1 rank, wall off), 2 EBF (S1 rank, device wall),
# 4 CIC variant (kept for content), 5 EB, 6 EBQ, 7 EBK, 8 EBC, 9 MSD (MS + trace).
ARMS = {"B": 0, "MS": 1, "MSD": 9, "EBF": 2, "EB": 5, "EBQ": 6, "EBK": 7, "EBC": 8, "MSC": 4}
S1ARMS = (1, 2, 4, 5, 6, 7, 8, 9)      # position-only enclosed charge (S1)
BARRIER = (5, 6, 7)                    # the derived barrier reflection
CLIPOFF = (5, 6, 7, 8)                 # no np.clip in the force's y
ZBK = 1.01                             # EBK's turning-point buffer (frozen)
WS = (0.05, 0.10, 0.20)
ZSNAP = (0.0, 0.5, 1.0, 2.2, 3.0, 4.4)
GRID = np.logspace(-2, 1, 61)
POST_WALLCAP = float(os.environ.get("WA_WALLCAP", "2700.0"))   # resource guard, not physics; WA_WALLCAP declared in DEPARTURES D3
POST_STEPCAP = int(os.environ.get("WA_STEPCAP", "4000000"))
POST_RMIN = float(os.environ.get("WA_RMIN", "1e-3"))   # the frozen device's 1e-3 guard; WA_RMIN is a declared bracket (DEPARTURES D2)


def stored_run(footing, lM):
    tag = f"csd1_{footing}_M{lM:g}_N2400_A11.3"
    p = os.path.join(RUNS, tag + ".json")
    if not os.path.exists(p):
        return dict(series_cols=["t_since_start_gyr", "R_3_kpc"], series=[[0.0, 0.0], [1.0, 0.0]])
    return json.load(open(p))


def mph(R, Mb, a0, L, G, EPS):
    """The device's own phantom mass of the softened point baryon (csd1_shells.mph)."""
    gN = G * Mb * R / (R * R + EPS * EPS) ** 1.5
    return R * R * (L.law_g(gN, a0) - gN) / G


def _turn_rt(lam):
    """r_t/r_Q from lam = E r_Q/(G m) > 0: solve g(x) = artanh(x) - x - lam = 0 for
    x = r_Q/r_t in (0,1). g is strictly increasing (g' = x^2/(1-x^2) > 0), g(0+) = -lam,
    g(1-) = +inf, so the root is unique (FROZEN_CRITERIA D3). Bisection to double
    precision; a scalar loop for the small selected sets (only the shells near their
    own r_Q), the vectorised path otherwise."""
    lam = np.maximum(np.asarray(lam, float).ravel(), 1e-300)
    if lam.size <= 64:
        out = np.empty_like(lam)
        for k in range(lam.size):
            l = float(lam[k])
            lo, hi = 0.0, 1.0 - 1e-16
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                if math.atanh(mid) - mid < l:
                    lo = mid
                else:
                    hi = mid
            out[k] = 0.5 * (lo + hi)
    else:
        lo = np.zeros_like(lam)
        hi = np.full_like(lam, 1.0 - 1e-16)
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            g = np.arctanh(np.minimum(mid, 1.0 - 1e-16)) - mid - lam
            neg = g < 0.0
            lo = np.where(neg, mid, lo)
            hi = np.where(neg, hi, mid)
        out = 0.5 * (lo + hi)
    return 1.0 / np.maximum(out, 1e-300)


def prepare(arm, footing, lM, ton=None):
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
               "    _FULLR = [None]\n"
               "    _side = [None]\n"
               "    _trace = []\n"
               "    _REFL = [np.zeros(N, bool)]\n"
               "    _VTGT = [np.zeros(N)]\n"
               "    _nev = {'turn': 0, 'rq': 0, 'centre': 0, 'clip': 0}\n"
               "    _EJ = []\n"
               "    _EJMAX = [0.0]\n"
               "    _EJN = [0]\n"
               "    _nmin = [10.0]\n"
               "    POST_FNS.update(side=_side, nout=_n_out, nin=_n_in, qout=_q_out, qin=_q_in,\n"
               "                    trace=_trace, ev=_nev, nmin=_nmin, refl=_REFL, vtgt=_VTGT, ej=_EJ)\n")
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
               "            _d = np.minimum(CSD_A * Mb / MX, 0.3); r = r * (1 - _d / 3); v = cos.H_of_a(1 / (1 + zi)) * r * (1 - _d / 3)\n"
               "        POST_FNS['ic'] = (ti, np.array(r, float), np.array(v, float))\n")

    # ---- insertion 4: arm helpers in the run() closure (S1 and the prescribed surface)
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
               "    def mpos(ra):\n"
               "        return qtot(ra) - (4 * math.pi / 3) * nbar(t) * ra ** 3\n")

    # ---- insertion 5: initial force array (control C4) and loop guards
    code = ins("    t = ti; A = acc(t, r)\n",
               "    t = ti; A = acc(t, r)\n"
               "    POST_FNS['A0'] = np.array(A, float)\n"
               "    if POST_FNS.get('dry'):\n"
               "        return {'reads_end': {}, 'R_fold_end_kpc': 0.0, 'R_ta_end_kpc': 0.0,\n"
               "                'charge_turned_around_over_Mb': 0.0, 'series': [], 'steps': 0, 'wall_s': 0.0}\n")
    code = ins("    while t < tend:\n",
               "    dt = 0.0\n"
               "    _PR = [0]\n"
               "    while t < tend:\n"
               "        if nsteps - _PR[0] >= 50000 and os.environ.get('WA_PROGRESS'):\n"
               "            _PR[0] = nsteps\n"
               "            print('PROG nsteps=%d t=%.6f dt=%.3e rmin=%.3e rmax=%.3e hits=%d' % (nsteps, t, dt, float(np.min(r)), float(np.max(r)), _nev['turn']), flush=True)\n"
               "        if nsteps >= POST_STEPCAP or time.time() - T0 > POST_WALLCAP:\n"
               "            _STOP[0] = 'STEPCAP' if nsteps >= POST_STEPCAP else 'WALLCAP'; break\n"
               "        if not np.all(np.isfinite(r)) or float(np.min(r)) < POST_RMIN:\n"
               "            _STOP[0] = 'NONFINITE_OR_RMIN'; break\n")

    # ---- insertion 6: S1 in acc (enclosed charge) -- both force terms
    code = ins("        MXs = MX if idx is None else MX[idx]\n",
               "        MXs = MX if idx is None else MX[idx]\n"
               "        if idx is None:\n"
               "            _FULLR[0] = r\n"
               "        if ARM in %r:\n"
               "            MXs = qtot_cic(r) if ARM == 4 else qtot(r)\n" % (S1ARMS,))

    # ---- insertion 7: S1 in the law term (idx=None path) and the clip-off hook
    code = ins("        if law == 'on':\n"
               "            if idx is None:\n"
               "                mp = mpi(t, r)\n",
               "        if law == 'on':\n"
               "            if idx is None:\n"
               "                mp = (qtot_cic(r) if ARM == 4 else qtot(r)) - (4 * math.pi / 3) * nbar(t) * r ** 3 if ARM in %r else mpi(t, r)\n" % (S1ARMS,))
    code = ins("            y = np.clip(L.G * mp / r ** 2, -0.999999 * a0, 0.999999 * a0)\n",
               "            y = L.G * mp / r ** 2 if ARM in %r else np.clip(L.G * mp / r ** 2, -0.999999 * a0, 0.999999 * a0)\n" % (CLIPOFF,))

    # ---- insertion 8: the barrier reflection (EB / EBQ / EBK), frozen section 4
    # The barrier block touches only the shells selected by `rn < 3 r_Q`; the arrays that
    # used to be built over all N are built over that subset (identical arithmetic).
    code = ins("        rn = r + dt * vh\n",
               "        rn = r + dt * vh\n"
               "        if ARM in %r:\n"
               "            _q = qtot(r)\n"
               "            _m = _q - (4 * math.pi / 3) * nbar(t) * r ** 3\n"
               "            _pos = _m > 0.0\n"
               "            _rQ = np.where(_pos, np.sqrt(L.G * np.maximum(_m, 0.0) / a0), 0.0)\n"
               "            if ARM == 6:\n"
               "                _i6 = np.where(_pos & (rn < _rQ))[0]\n"
               "                if len(_i6):\n"
               "                    rn[_i6] = 2.0 * _rQ[_i6] - rn[_i6]\n"
               "                    vh[_i6] = np.abs(vh[_i6])\n"
               "                    POST_FNS['ev']['rq'] += int(len(_i6))\n"
               "            else:\n"
               "                _sel = np.where(_pos & (rn < 3.0 * _rQ))[0]\n"
               "                if len(_sel):\n"
               "                    _mm = _m[_sel]; _rq = _rQ[_sel]; _rr = r[_sel]\n"
               "                    _ratio = np.minimum(_rq / np.maximum(_rr, 1e-300), 1.0 - 1e-16)\n"
               "                    _V = -L.G * _mm / _rr + (L.G * _mm / _rq) * np.arctanh(_ratio)\n"
               "                    _E = 0.5 * v[_sel] * v[_sel] + _V\n"
               "                    _lam = _E * _rq / (L.G * _mm)\n"
               "                    _rts = _turn_rt(_lam) * _rq\n"
               "                    _ok = np.isfinite(_rts) & (_rts > 0.0) & (_rts < 1e3 * _rq)\n"
               "                    if ARM == 7:\n"
               "                        _rts = %r * _rts\n"
               "                    _rte = np.maximum(_rts, 1.001 * _rq)\n"
               "                    _x = np.minimum(_rq / np.maximum(_rte, 1e-300), 1.0 - 1e-16)\n"
               "                    _Vte = -L.G * _mm / _rte + (L.G * _mm / _rq) * np.arctanh(_x)\n"
               "                    _vte = np.sqrt(np.maximum(2.0 * (_E - _Vte), 0.0))\n"
               "                    _hit = _ok & (rn[_sel] < _rte)\n"
               "                    if _hit.any():\n"
               "                        _j = _sel[_hit]\n"
               "                        rn[_j] = _rte[_hit]; vh[_j] = _vte[_hit]\n"
               "                        _REFL[0] = np.zeros(N, bool); _REFL[0][_j] = True\n"
               "                        _VTGT[0] = np.zeros(N); _VTGT[0][_j] = _vte[_hit]\n"
               "                        POST_FNS['ev']['turn'] += int(_hit.sum())\n"
               "                        for _k in range(len(_j)):\n"
               "                            _Eb = float(_E[_hit][_k])\n"
               "                            _Ea = float(0.5 * _vte[_hit][_k] ** 2 + _Vte[_hit][_k])\n"
               "                            _rej = abs(_Ea - _Eb) / max(abs(_Eb), 1e-300)\n"
               "                            _EJN[0] += 1\n"
               "                            if _rej > _EJMAX[0]: _EJMAX[0] = _rej\n"
               "                            if len(_EJ) < 200000:\n"
               "                                _EJ.append([float(t), int(_j[_k]), float(_mm[_hit][_k]), float(_rr[_hit][_k]),\n"
               "                                            float(_rte[_hit][_k]), _Eb, _Ea, _rej])\n"
               "            if bool(np.any(np.abs(L.G * _m / np.maximum(r, 1e-300) ** 2) >= 0.999999 * a0)):\n"
               "                POST_FNS['ev']['clip'] += 1\n" % (BARRIER, ZBK))

    code = ins("        v = vh + 0.5 * dt * A\n",
               "        v = vh + 0.5 * dt * A\n"
               "        if ARM in (5, 7) and _REFL[0].any():\n"
               "            v[_REFL[0]] = _VTGT[0][_REFL[0]]\n"
               "            _REFL[0] = np.zeros(N, bool)\n")

    # ---- insertion 9: the wall hook (device wall only for 0/2; barrier/off otherwise)
    code = ins("        hit = rn < rw\n",
               "        hit = (rn < rw) if ARM not in (1, 4, 5, 6, 7, 8, 9) else np.zeros(N, bool)\n"
               "        if ARM in (1, 4, 5, 6, 7, 8, 9):\n"
               "            neg = rn < 0.0\n"
               "            if neg.any():\n"
               "                rn[neg] = -rn[neg]; vh[neg] = -vh[neg]\n"
               "                POST_FNS['ev']['centre'] += int(neg.sum())\n")

    # ---- insertion 9b: the device wall's energy book (D6 / twin T4), after ECORR
    code = ins("            v[idx] = np.sqrt(np.maximum(v_old[idx] ** 2 - 2 * dV, 0.0))\n",
               "            v[idx] = np.sqrt(np.maximum(v_old[idx] ** 2 - 2 * dV, 0.0))\n"
               "            if ARM in (0, 2):\n"
               "                _mlab = MX[idx] - (4 * math.pi / 3) * nbar(t) * r[idx] ** 3\n"
               "                _rQ2 = np.sqrt(np.maximum(L.G * _mlab, 0.0) / a0)\n"
               "                for _k in range(len(idx)):\n"
               "                    _j = int(idx[_k]); _mq = float(_mlab[_k]); _rq = float(_rQ2[_k])\n"
               "                    if _mq > 0.0 and float(r_old[_j]) > _rq and float(r[_j]) > _rq and len(_EJ) < 400000:\n"
               "                        _xa = min(_rq / float(r_old[_j]), 1.0 - 1e-16)\n"
               "                        _xb = min(_rq / float(r[_j]), 1.0 - 1e-16)\n"
               "                        _Eb = 0.5 * float(v_old[_j]) ** 2 - L.G * _mq / float(r_old[_j]) + (L.G * _mq / _rq) * math.atanh(_xa)\n"
               "                        _Ea = 0.5 * float(v[_j]) ** 2 - L.G * _mq / float(r[_j]) + (L.G * _mq / _rq) * math.atanh(_xb)\n"
               "                        _rej = abs(_Ea - _Eb) / max(abs(_Eb), 1e-300)\n"
               "                        _EJN[0] += 1\n"
               "                        if _rej > _EJMAX[0]: _EJMAX[0] = _rej\n"
               "                        if len(_EJ) < 200000:\n"
               "                            _EJ.append([float(t - dt), _j, _mq, float(r_old[_j]), float(r[_j]),\n"
               "                                        _Eb, _Ea, _rej])\n")

    # ---- insertion 10: the MSD trace, recorded at the top of each loop (the stop state)
    code = ins("        if not np.all(np.isfinite(r)) or float(np.min(r)) < POST_RMIN:\n",
               "        if ARM == 9:\n"
               "            _qm = qtot(r) - (4 * math.pi / 3) * nbar(t) * r ** 3\n"
               "            _i = int(np.argmin(r))\n"
               "            _yi = L.G * _qm[_i] / max(r[_i], 1e-300) ** 2\n"
               "            _rr = max(float(np.min(r)), 1e-300)\n"
               "            _rQi = math.sqrt(L.G * abs(_qm[_i]) / a0) if _qm[_i] != 0.0 else 0.0\n"
               "            if abs(_yi) >= 0.999999 * a0:\n"
               "                POST_FNS['ev']['clip'] += 1\n"
               "                if 'clip_first' not in POST_FNS['ev']:\n"
               "                    POST_FNS['ev']['clip_first'] = [float(t), float(_rr), int(_i), float(_qm[_i]), float(_yi), float(_rQi), float(_yi / a0)]\n"
               "            _trace.append([float(t), float(dt), float(_rr), int(_i), float(_qm[_i]), float(_yi),\n"
               "                           float(a0 * _yi / (a0 - abs(_yi))) if abs(_yi) < a0 else float('nan'),\n"
               "                           float(L.G * _qm[_i] / _rr ** 2), float(_rQi), float(np.min(r)),\n"
               "                           float(np.max(r)), int(ARM == 9 and bool(np.any(r < 0.0)))])\n"
               "            if len(_trace) > 400:\n"
               "                _trace.pop(0)\n"
               "        if not np.all(np.isfinite(r)) or float(np.min(r)) < POST_RMIN:\n")

    # ---- insertion 11: first label inversion time + CSD1 columns
    code = ins("        inv = np.where(np.diff(r) <= 0)[0]\n        if len(inv):\n",
               "        inv = np.where(np.diff(r) <= 0)[0]\n"
               "        if len(inv) and _tf[0] is None:\n"
               "            _tf[0] = t\n"
               "        if len(inv):\n")
    code = ins("                       float(crossed.mean())])\n",
               "                       float(crossed.mean())] + [float(r[nhit >= k].max()) if (nhit >= k).any() else 0.0 for k in (1, 2, 3)]\n"
               "                       + CSD_EXTRA(t, cos, r, v, X, dM, crossed, nhit, nbar(t), Mb, a0, rf, rta))\n")

    # ---- insertion 12: meta out of the closure
    code = ins("    return {'reads_end': reads_end",
               "    POST_META.update(tf=_tf[0], stop=_STOP[0], nout=_n_out[0], nin=_n_in[0],\n"
               "                     qout=_q_out[0], qin=_q_in[0], qtotal=float(MX[-1]),\n"
               "                     rmin=float(np.min(r)), rmax=float(np.max(r)), steps2=int(nsteps),\n"
               "                     ev=dict(_nev), trace=list(_trace),\n"
               "                     ej=(lambda a: dict(n=_EJN[0],\n"
               "                                       max=_EJMAX[0],\n"
               "                                       median=(float(np.median([x[7] for x in a])) if a else 0.0),\n"
               "                                       mean=(float(np.mean([x[7] for x in a])) if a else 0.0),\n"
               "                                       sample=a[:8]))(_EJ))\n"
               "    return {'reads_end': reads_end")

    # ---------------------------------------------------------------- accounting block
    SNAP = {}
    POST_FNS = {}

    def csd_extra(t, cos, r, v, X, dM_, crossed, nhit_, nbar_, Mb, a0, rf, rta):
        z = 1 / cos.a_of_t(t) - 1
        o = np.argsort(r); rs = r[o]; cum = np.cumsum(dM_[o])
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
                xi = (~sd[0]) & side
                xo = sd[0] & (~side)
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

    NS = {"__file__": DEV, "__name__": "fld1_shells_qw5wa"}
    NS["CSD_EXTRA"] = csd_extra
    NS["CSD_A"] = 11.3
    NS["POST_FNS"] = POST_FNS
    NS["POST_ARM"] = ARMS[arm]
    NS["POST_REXT"] = (np.array([0.0, 1.0]), np.array([0.0, 0.0]))
    NS["POST_TON"] = ton
    NS["POST_WALLCAP"] = POST_WALLCAP
    NS["POST_STEPCAP"] = POST_STEPCAP
    NS["POST_RMIN"] = POST_RMIN
    NS["POST_META"] = {}
    st = stored_run(footing, lM)
    c = st["series_cols"]
    S = np.array(st["series"], float)
    NS["POST_REXT"] = (S[:, c.index("t_since_start_gyr")].copy(), S[:, c.index("R_3_kpc")].copy())
    NS["_turn_rt"] = _turn_rt
    NS["_CODE"] = code

    exec(compile(code, DEV, "exec"), NS)
    L = NS["L"]; G = L.G; EPS = NS["EPS"]   # csd_extra's closure cells (used by NS['run'])
    return NS, SNAP


def build(arm, footing, lM, ton=None):
    NS, SNAP = prepare(arm, footing, lM, ton)
    L = NS["L"]; EPS = NS["EPS"]; G = L.G
    res = NS["run"](footing, lM, mode="hubble", law="on", N=2400, grid="scaled", ECORR=(ARMS[arm] in (0, 2)))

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
    out = dict(lane="QW5_WALLOFF", arm=arm, arm_code=ARMS[arm], footing=footing, logMb=lM,
               frac=None, series_cols=COLS + EXT, series=res["series"],
               snapshots={f"{k:g}": v for k, v in SNAP.items()},
               reads_end=res["reads_end"], R_fold_end_kpc=res["R_fold_end_kpc"],
               R_ta_end_kpc=res["R_ta_end_kpc"],
               charge_turned_around_over_Mb=res["charge_turned_around_over_Mb"],
               steps=res["steps"], wall_s=res["wall_s"], meta=meta,
               note="Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; changes no gate word.")
    os.makedirs(SCRATCH, exist_ok=True)
    name = os.path.join(SCRATCH, f"run_{arm}_{footing}_M{lM:g}.json")
    json.dump(out, open(name, "w"), default=str)
    i3 = COLS + EXT
    print(f"{arm:3s} {footing:9s} logM {lM:5.2f}: steps {res['steps']}, wall {res['wall_s']:.0f}s, "
          f"stop {meta.get('stop')}, tf {meta.get('tf')}, R_3(end) {res['series'][-1][i3.index('R_3_kpc')]:.1f} kpc, "
          f"D_3(end) {res['series'][-1][i3.index('D_k3')]:.5f}, D_ext(end) {res['series'][-1][i3.index('Dext')]:.5f}, "
          f"turned {res['charge_turned_around_over_Mb']:.2f} M_b, rmin {meta.get('rmin'):.6f} kpc, ev {meta.get('ev')}")
    print(TERMINATION)


if __name__ == "__main__":
    arm, footing, lM = sys.argv[1], sys.argv[2], float(sys.argv[3])
    ton = float(sys.argv[4]) if len(sys.argv) > 4 else None
    t0 = time.time()
    build(arm, footing, lM, ton)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
