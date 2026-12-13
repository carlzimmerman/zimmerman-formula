#!/usr/bin/env python3
"""QW5_WALLOFF2 / qw5_wa2_engine.py

One 2400-shell S-cos run at a time: the frozen device
`fable52_push/FLD1_fold_reach/fld1_shells.py` executed with the CSD1 text
insertions (passage counter, S-cos perturbation, the 72-column accounting) plus
the arm hooks frozen in FROZEN_CRITERIA.md sections 2-3.

    python3 qw5_wa2_engine.py <arm> <footing> <logMb>

        arm in B   (frozen null)            | MS  (multi-stream, wall off)
                FB (full-force barrier)     | FD  (full force, no reflection)
                FBK (1.01 r_t bracket)      | FBX (device 1.2 r_Q wall + full-force book)
                MSD (MS + trace)

Writes `_scratch/run_<arm>_<footing>_M<logMb>.json` and prints one summary line
plus the per-shell turning-radius table (F5).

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

# ARM codes: 0 frozen null, 1 MS (S1 rank, wall off), 9 MSD, 10 FB, 11 FD, 12 FBK, 13 FBX.
ARMS = {"B": 0, "MS": 1, "MSD": 9, "FB": 10, "FBD": 10, "FD": 11, "FBK": 12, "FBX": 13}
S1ARMS = (1, 9, 10, 11, 12, 13)        # position-only enclosed charge (S1)
BARRIER = (10, 12)                     # the full-force barrier reflection (FB, FBK)
CLIPOFF = (10, 11, 12, 13)             # no np.clip in the force's y
WALLOFF = (1, 9, 10, 11, 12)           # no device wall
ZBK = 1.01                             # FBK's turning-point buffer (frozen)
WS = (0.05, 0.10, 0.20)
ZSNAP = (0.0, 0.5, 1.0, 2.2, 3.0, 4.4)
GRID = np.logspace(-2, 1, 61)
POST_WALLCAP = float(os.environ.get("WA_WALLCAP", "7200.0"))
POST_STEPCAP = int(os.environ.get("WA_STEPCAP", "20000000"))
POST_RMIN = float(os.environ.get("WA_RMIN", "1e-3"))   # inherited guard; relaxed for the barrier arms
TURN_SNAP = int(os.environ.get("WA_TURNSNAP", "400"))
NG_HIT = int(os.environ.get("WA_NGRID", "16"))         # root grid points per reflection
NB_HIT = int(os.environ.get("WA_NBIS", "40"))          # bisection halvings per reflection


def _drift_of(EJ):
    """The inter-reflection first-integral drift, per shell, consecutive reflections."""
    by = {}
    for x in EJ:
        by.setdefault(x[1], []).append(x)
    d = []
    for _s, l in by.items():
        for a, b in zip(l[:-1], l[1:]):
            if abs(a[5]) > 1e-300:
                d.append(abs(b[5] - a[5]) / abs(a[5]))
    return dict(n=len(d), median=(float(np.median(d)) if d else 0.0), max=(float(np.max(d)) if d else 0.0))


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


# ---------------------------------------------------------------------------
# F1b/F1d: the frozen-coefficient full-force potential and the outermost root
# ---------------------------------------------------------------------------
def vfull(x, G, a0, M1, Qc, m, rQ, kbg, EPS):
    """Phi(x) of FROZEN_CRITERIA F1b (m > 0 branch), vectorised over x."""
    x = np.maximum(np.asarray(x, float), 1e-300)
    ratio = np.minimum(rQ / x, 1.0 - 1e-16)
    return (-G * M1 / np.sqrt(x * x + EPS * EPS) - G * Qc / x - 0.5 * kbg * x * x
            - G * m / x + (G * m / rQ) * np.arctanh(ratio))


def _vfull1(x, G, a0, M1, Qc, m, rQ, kbg, EPS):
    """Scalar Phi(x) (F1b) for the small-candidate path."""
    ratio = rQ / x
    if ratio >= 1.0:
        ratio = 1.0 - 1e-16
    return (-G * M1 / math.sqrt(x * x + EPS * EPS) - G * Qc / x - 0.5 * kbg * x * x
            - G * m / x + (G * m / rQ) * math.atanh(ratio))


def _dfull1(x, G, a0, M1, Qc, m, rQ, kbg, EPS):
    """Scalar dPhi/dx = -F_full(x) (F1a/F1b) for the small-candidate path."""
    d = x * x - rQ * rQ
    if d <= 0.0:
        d = rQ * rQ * 1e-14
    return (G * M1 * x / (x * x + EPS * EPS) ** 1.5 + G * Qc / (x * x) - kbg * x
            + G * m / (x * x) - G * m / d)


def _turn_one(E, Qc, m, rQ, M1, kbg, xc, G, a0, EPS, xg=None, ngrid=12, nnew=40):
    """The outermost root of Phi(x) = E on (r_Q, xc] for ONE shell (scalar).

    With a cached guess `xg` the bracket is searched locally (5 points around it);
    without one, on a 12-point geometric grid.  The bracket is closed by safeguarded
    Newton with bisection fallback.  The outermost crossing is the one whose left
    end has Phi > E.
    """
    def f(x):
        return _vfull1(x, G, a0, M1, Qc, m, rQ, kbg, EPS) - E

    lo0 = rQ * (1.0 + 1e-9)
    if xc <= lo0:
        return lo0
    pts = None
    if xg is not None and np.isfinite(xg) and lo0 < 1.02 * xg and xg < 1.02 * xc:
        pts = [max(lo0, xg / 1.6), max(lo0, xg / 1.25), max(lo0, min(xc, xg)),
               min(xc, xg * 1.25), min(xc, xg * 1.6)]
        pts = sorted(set([lo0] + [p for p in pts if lo0 < p < xc] + [xc]))
        a = b = None
        for i in range(len(pts) - 1, 0, -1):
            if f(pts[i - 1]) > 0.0:
                a, b = pts[i - 1], pts[i]
                break
        if a is None or not (f(a) > 0.0 >= f(b)):
            pts = None
    if pts is None:
        rat = (xc / lo0) ** (1.0 / (ngrid - 1.0))
        xs = [lo0 * rat ** k for k in range(ngrid)]
        xs[-1] = xc
        a = b = None
        for i in range(ngrid - 1, 0, -1):
            if f(xs[i - 1]) > 0.0:
                a, b = xs[i - 1], xs[i]
                break
        if a is None:
            return lo0
    for _ in range(nnew):
        fb = f(b)
        fp = _dfull1(b, G, a0, M1, Qc, m, rQ, kbg, EPS)
        xn = b - fb / fp if fp != 0.0 else 0.5 * (a + b)
        if not (a < xn < b):
            xn = 0.5 * (a + b)
        if f(xn) > 0.0:
            a = xn
        else:
            b = xn
        if b - a <= 1e-15 * b:
            break
    for _ in range(20):
        if b - a <= 1e-15 * b:
            break
        xn = 0.5 * (a + b)
        if f(xn) > 0.0:
            a = xn
        else:
            b = xn
    return 0.5 * (a + b)


def turn_full(E, Qc, m, rQ, M1, kbg, xc, G, a0, EPS, ngrid=NG_HIT, nbis=NB_HIT, xguess=None):
    """The outermost root of Phi(x) = E on (r_Q, xc] (FROZEN_CRITERIA F1d).

    A geometric grid (includes xc) picks the outermost below-E point; the crossing
    bracket (x_{j-1}, x_j] is then closed by safeguarded Newton with bisection
    fallback.  A scalar loop handles small candidate sets (the common case); the
    vectorised grid+bisection path handles larger ones.
    """
    E = np.atleast_1d(np.asarray(E, float))
    Qc = np.atleast_1d(np.asarray(Qc, float))
    m = np.atleast_1d(np.asarray(m, float))
    rQ = np.atleast_1d(np.asarray(rQ, float))
    M1 = float(np.atleast_1d(M1)[0])
    kbg = float(np.atleast_1d(kbg)[0])
    xc = np.atleast_1d(np.asarray(xc, float))
    H = len(E)
    if H <= 8:
        out = np.empty(H)
        for k in range(H):
            xg = None if xguess is None else float(np.atleast_1d(xguess)[k])
            out[k] = _turn_one(float(E[k]), float(Qc[k]), float(m[k]), float(rQ[k]),
                               M1, kbg, float(xc[k]), G, a0, EPS, xg=xg)
        return out
    lo0 = np.maximum(rQ * (1.0 + 1e-9), 1e-300)
    frac = np.arange(ngrid) / (ngrid - 1.0)
    xs = lo0[:, None] * (xc[:, None] / lo0[:, None]) ** frac[None, :]
    Ph = vfull(xs, G, a0, M1, Qc[:, None], m[:, None], rQ[:, None], kbg, EPS)
    above = Ph > E[:, None]
    has = above.any(axis=1)
    j = np.where(has, ngrid - 1 - np.argmax(above[:, ::-1], axis=1), 0)
    j = np.minimum(j, ngrid - 2)
    ar = np.arange(H)
    lo = np.where(has, xs[ar, j], lo0)
    hi = np.where(has, xs[ar, j + 1], lo0)
    for _ in range(nbis):
        mid = 0.5 * (lo + hi)
        above = vfull(mid, G, a0, M1, Qc, m, rQ, kbg, EPS) > E
        lo = np.where(above, mid, lo)
        hi = np.where(above, hi, mid)
    return 0.5 * (lo + hi)


def efull(x, v, G, a0, M1, Qc, m, rQ, kbg, EPS):
    """The frozen-coefficient full first integral E = v^2/2 + Phi(x)."""
    return 0.5 * np.asarray(v, float) ** 2 + vfull(x, G, a0, M1, Qc, m, rQ, kbg, EPS)


def prepare(arm, footing, lM, ton=None):
    code = open(DEV).read()

    def ins(x, y):
        n = code.count(x)
        assert n == 1, f"insertion anchor count {n} != 1: {x!r}"
        return code.replace(x, y)

    # ---- insertion 1: counters, boxes, arm state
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
               "    _PJ = [np.empty(0, int)]\n"
               "    _RT = [np.full(N, np.nan)]\n"
               "    _WAS = [np.zeros(N, bool)]\n"
               "    _nev = {'turn': 0, 'floor': 0, 'centre': 0, 'clip': 0, 'rehit': 0, 'multi': 0, 'cand': 0}\n"
               "    _EJ = []\n"
               "    _EJMAX = [0.0]\n"
               "    _EJN = [0]\n"
               "    _EDR = []\n"
               "    _nmin = [10.0]\n"
               "    _TSNAP = []\n"
               "    POST_FNS.update(side=_side, nout=_n_out, nin=_n_in, qout=_q_out, qin=_q_in,\n"
               "                    trace=_trace, ev=_nev, nmin=_nmin, refl=_REFL, vtgt=_VTGT,\n"
               "                    ej=_EJ, turns=_TSNAP)\n")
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

    # ---- insertion 4: arm helpers in the run() closure
    code = ins("    U = lambda y: a0 * y / (a0 - np.abs(y))\n",
               "    U = lambda y: a0 * y / (a0 - np.abs(y))\n"
               "    ARM = POST_ARM\n"
               "    _rt, _rR = POST_REXT\n"
               "    _rti = ti + np.asarray(_rt, float) / L.TU\n"
               "    _rRv = np.asarray(_rR, float)\n"
               "    def rext(tt):\n"
               "        return float(np.interp(tt, _rti, _rRv))\n"
               "    POST_FNS['rext'] = rext\n"
               "    _QC = [None, None, None]\n"
               "    def qtot(ra):\n"
               "        src = _FULLR[0]\n"
               "        if _QC[0] is not src:\n"
               "            _o = np.argsort(src); _QC[0] = src; _QC[1] = src[_o]; _QC[2] = np.cumsum(dM[_o])\n"
               "        rs = _QC[1]; cum = _QC[2]\n"
               "        i = np.searchsorted(rs, ra, side='right') - 1\n"
               "        ii = np.clip(i, 0, len(src) - 1)\n"
               "        return np.where(i >= 0, cum[ii], 0.0)\n"
               "    def wtot(tt):\n"
               "        return Mb * float(L.smoothstep((tt - ti) / (ramp_gyr / L.TU)))\n"
               "    def kbgw(tt):\n"
               "        aa = cos.a_of_t(tt)\n"
               "        return -(4 * math.pi / 3) * L.G * cos.rhob0 * aa ** -3 + cos.OL * cos.H0 ** 2\n"
               "    def fields(tt, rr):\n"
               "        _q = qtot(rr)\n"
               "        _m = _q - (4 * math.pi / 3) * nbar(tt) * rr ** 3\n"
               "        _rQ = np.where(_m > 0.0, np.sqrt(L.G * np.maximum(_m, 0.0) / a0), 0.0)\n"
               "        return _q, _m, _rQ, wtot(tt), kbgw(tt)\n"
               "    def snap_turns(tt, rr, vv):\n"
               "        _q, _m, _rQ, _M1, _kb = fields(tt, rr)\n"
               "        _pos = _m > 0.0\n"
               "        if not _pos.any():\n"
               "            return []\n"
               "        _i = np.where(_pos)[0]\n"
               "        _E = efull(rr[_i], vv[_i], L.G, a0, _M1, _q[_i], _m[_i], _rQ[_i], _kb, EPS)\n"
               "        _rt = turn_full(_E, _q[_i], _m[_i], _rQ[_i], _M1, _kb, rr[_i], L.G, a0, EPS)\n"
               "        _fl = (_rt <= 1.001 * _rQ[_i] * (1 + 1e-12))\n"
               "        _rows = []\n"
               "        for _k in range(len(_i)):\n"
               "            _rows.append([int(_i[_k]), float(_m[_i][_k]), float(_rQ[_i][_k]), float(_rt[_k]),\n"
               "                          float(_rt[_k] / _rQ[_i][_k]), float(_E[_k]), float(rr[_i][_k]),\n"
               "                          float(vv[_i][_k]), int(bool(_fl[_k]))])\n"
               "        _rows.sort(key=lambda z: z[6])\n"
               "        return _rows[:TURN_SNAP]\n"
               "    POST_FNS['snap_turns'] = snap_turns\n"
               "    POST_FNS['fields'] = fields\n")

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
               "        if nsteps - _PR[0] >= 100000 and os.environ.get('WA_PROGRESS'):\n"
               "            _PR[0] = nsteps\n"
               "            print('PROG nsteps=%d t=%.6f dt=%.3e rmin=%.3e rmax=%.3e hits=%d rehit=%d floor=%d' % (nsteps, t, dt, float(np.min(r)), float(np.max(r)), _nev['turn'], _nev['rehit'], _nev['floor']), flush=True)\n"
               "        if nsteps >= POST_STEPCAP or time.time() - T0 > POST_WALLCAP:\n"
               "            _STOP[0] = 'STEPCAP' if nsteps >= POST_STEPCAP else 'WALLCAP'; break\n"
               "        if not np.all(np.isfinite(r)) or float(np.min(r)) < POST_RMIN:\n"
               "            _STOP[0] = 'NONFINITE_OR_RMIN'\n"
               "            _ii = np.argsort(np.where(np.isfinite(r), r, 1e300))[:6]\n"
               "            print('STOPDBG t=%.6f dt=%.2e minr=%.3e nan=%d' % (t, dt, float(np.min(r)), int(np.sum(~np.isfinite(r)))), flush=True)\n"
               "            _qq, _mmm, _rqq, _M1d, _kbd = fields(t, np.where(np.isfinite(r), r, 1.0))\n"
               "            for _k in _ii:\n"
               "                print('STOPDBG shell %d r=%.4e v=%.4e m=%.4e rQ=%.4e q=%.4e phi=%.5e' % (int(_k), float(r[_k]), float(v[_k]), float(_mmm[_k]), float(_rqq[_k]), float(_qq[_k]), float(vfull(np.array([abs(float(r[_k]))]), L.G, a0, _M1d, np.array([_qq[_k]]), np.array([_mmm[_k]]), np.array([_rqq[_k]]), _kbd, EPS)[0]) if _mmm[_k] > 0 else float('nan')), flush=True)\n"
               "            break\n"
               "        if os.environ.get('WA_DBG') and float(np.min(r)) < 1e-5:\n"
               "            _ii = np.argsort(r)[:4]\n"
               "            print('DBG t=%.6f dt=%.2e minr=%.3e' % (t, dt, float(np.min(r))), flush=True)\n"
               "            _qq, _mmm, _rqq, _M1d, _kbd = fields(t, r)\n"
               "            for _k in _ii:\n"
               "                print('DBG shell %d r=%.4e v=%.4e m=%.4e rQ=%.4e r/rQ=%.5f v/E=%.4e' % (int(_k), float(r[_k]), float(v[_k]), float(_mmm[_k]), float(_rqq[_k]), float(r[_k] / max(_rqq[_k], 1e-300)), float(efull(np.array([r[_k]]), np.array([v[_k]]), L.G, a0, _M1d, np.array([_qq[_k]]), np.array([_mmm[_k]]), np.array([_rqq[_k]]), _kbd, EPS)[0]) if _mmm[_k] > 0 else float('nan')), flush=True)\n")

    # ---- insertion 6: S1 in acc (enclosed charge)
    code = ins("        MXs = MX if idx is None else MX[idx]\n",
               "        MXs = MX if idx is None else MX[idx]\n"
               "        if idx is None:\n"
               "            _FULLR[0] = r\n"
               "        if ARM in %r:\n"
               "            MXs = qtot(r)\n" % (S1ARMS,))

    # ---- insertion 7: S1 in the law term and the clip-off hook
    code = ins("        if law == 'on':\n"
               "            if idx is None:\n"
               "                mp = mpi(t, r)\n",
               "        if law == 'on':\n"
               "            if idx is None:\n"
               "                mp = qtot(r) - (4 * math.pi / 3) * nbar(t) * r ** 3 if ARM in %r else mpi(t, r)\n" % (S1ARMS,))
    code = ins("            y = np.clip(L.G * mp / r ** 2, -0.999999 * a0, 0.999999 * a0)\n",
               "            y = L.G * mp / r ** 2 if ARM in %r else np.clip(L.G * mp / r ** 2, -0.999999 * a0, 0.999999 * a0)\n" % (CLIPOFF,))

    # ---- insertion 8: the full-force barrier reflection (FB / FBK), frozen section 2
    BLOCK8 = r'''
        if ARM in __BAR__:
            _prevj = _PJ[0]; _PJ[0] = np.empty(0, int)
            _nv = v < 0.0
            _flp = _nv & (~_WAS[0])
            if _flp.any():
                _RT[0][_flp] = np.nan
            _WAS[0] = _nv
            _cand = np.empty(0, int)
            if _nv.any():
                _ii = np.where(_nv)[0]
                _ri = _RT[0][_ii]
                _cand = _ii[np.isnan(_ri) | ((_ri > 0.0) & (rn[_ii] < 1.02 * _ri))]
                _nev['cand'] += int(len(_cand))
            if len(_cand):
                _q, _m, _rQ, _M1, _kb = fields(t, r)
                _mg = _m[_cand]
                _RT[0][_cand[_mg <= 0.0]] = -1.0
                _cand = _cand[_mg > 0.0]
            if len(_cand):
                _mm = _m[_cand]; _rq = _rQ[_cand]; _rr = r[_cand]; _vc = v[_cand]; _qc = _q[_cand]
                _E = efull(_rr, _vc, L.G, a0, _M1, _qc, _mm, _rq, _kb, EPS)
                _rlo = _rq * (1.0 + 1e-9)
                _rts = turn_full(_E, _qc, _mm, _rq, _M1, _kb, np.maximum(_rr, _rlo), L.G, a0, EPS, xguess=_RT[0][_cand])
                _rts = np.where(np.isfinite(_rts) & (_rts > _rq), _rts, _rlo)
                if ARM == 12:
                    _rts = __ZBK__ * _rts
                _RT[0][_cand] = _rts
                _hitb = rn[_cand] < _rts
                if _hitb.any():
                    _j = _cand[_hitb]
                    _Ee = _E[_hitb]; _mm2 = _mm[_hitb]; _rq2 = _rq[_hitb]
                    _rr2 = _rr[_hitb]; _qc2 = _qc[_hitb]
                    _rte = np.maximum(_rts[_hitb], 1.001 * _rq2)
                    _flo = (_rte <= 1.001 * _rq2 * (1.0 + 1e-12))
                    _Ete = efull(_rte, np.zeros(len(_rte)), L.G, a0, _M1, _qc2, _mm2, _rq2, _kb, EPS)
                    _vte = np.sqrt(np.maximum(2.0 * (_Ee - _Ete), 0.0))
                    # F1d: the root count on a 16-point check grid on [r_te, r_c]
                    _gg = np.linspace(0.0, 1.0, 16)
                    _xg = _rte[:, None] * (np.maximum(_rr2, _rte)[:, None] / _rte[:, None]) ** _gg[None, :]
                    _pg = vfull(_xg, L.G, a0, _M1, _qc2[:, None], _mm2[:, None], _rq2[:, None], _kb, EPS) - _Ee[:, None]
                    _rc = np.sum((_pg[:, 1:] * _pg[:, :-1]) < 0.0, axis=1)
                    rn[_j] = _rte; vh[_j] = _vte
                    if len(_prevj):
                        _nev['rehit'] += int(np.intersect1d(_j, _prevj, assume_unique=True).size)
                    _PJ[0] = _j
                    _REFL[0][:] = False; _REFL[0][_j] = True
                    _VTGT[0][:] = 0.0; _VTGT[0][_j] = _vte
                    _RT[0][_j] = _rte
                    _nev['turn'] += int(len(_j))
                    _nev['floor'] += int(_flo.sum())
                    _nev['multi'] += int(np.sum(_rc > 1))
                    for _k in range(len(_j)):
                        _Eb = float(_Ee[_k]); _Ea = float(_Ete[_k] + 0.5 * _vte[_k] ** 2)
                        _rej = abs(_Ea - _Eb) / max(abs(_Eb), 1e-300)
                        _EJN[0] += 1
                        if _rej > _EJMAX[0]: _EJMAX[0] = _rej
                        if len(_EJ) < 400000:
                            _EJ.append([float(t), int(_j[_k]), float(_mm2[_k]), float(_rr2[_k]),
                                        float(_rte[_k]), _Eb, _Ea, _rej, int(bool(_flo[_k])), int(_rc[_k])])
'''
    BLOCK8 = BLOCK8.replace("__BAR__", repr(BARRIER)).replace("__ZBK__", repr(ZBK))
    code = ins("        rn = r + dt * vh\n", "        rn = r + dt * vh\n" + BLOCK8)
    code = ins("        v = vh + 0.5 * dt * A\n",
               "        v = vh + 0.5 * dt * A\n"
               "        if ARM in %r and _REFL[0].any():\n"
               "            v[_REFL[0]] = _VTGT[0][_REFL[0]]\n"
               "            _REFL[0] = np.zeros(N, bool)\n" % (BARRIER,))

    # ---- insertion 9: the wall hook (device wall only for 0 and 13)
    code = ins("        hit = rn < rw\n",
               "        hit = (rn < rw) if ARM not in %r else np.zeros(N, bool)\n"
               "        if ARM in %r:\n"
               "            neg = rn < 0.0\n"
               "            if neg.any():\n"
               "                rn[neg] = -rn[neg]; vh[neg] = -vh[neg]\n"
               "                POST_FNS['ev']['centre'] += int(neg.sum())\n" % (WALLOFF, WALLOFF))

    # ---- insertion 9b: the full-force energy book at the DEVICE wall (twin T1)
    code = ins("            v[idx] = np.sqrt(np.maximum(v_old[idx] ** 2 - 2 * dV, 0.0))\n",
               "            v[idx] = np.sqrt(np.maximum(v_old[idx] ** 2 - 2 * dV, 0.0))\n"
               "            if ARM == 13:\n"
               "                _q, _m, _rQ, _M1, _kb = fields(t, r)\n"
               "                _ml = _m[idx]; _rql = _rQ[idx]\n"
               "                for _k in range(len(idx)):\n"
               "                    _jj = int(idx[_k]); _mq = float(_ml[_k])\n"
               "                    if _mq > 0.0 and float(r_old[_jj]) > float(_rql[_k]):\n"
               "                        _Eb = float(efull(np.array([r_old[_jj]]), np.array([v_old[_jj]]), L.G, a0, _M1, _q[_jj], _mq, float(_rql[_k]), _kb, EPS)[0])\n"
               "                        _Ea = float(efull(np.array([r[_jj]]), np.array([v[_jj]]), L.G, a0, _M1, _q[_jj], _mq, float(_rql[_k]), _kb, EPS)[0])\n"
               "                        _rej = abs(_Ea - _Eb) / max(abs(_Eb), 1e-300)\n"
               "                        _EJN[0] += 1\n"
               "                        if _rej > _EJMAX[0]: _EJMAX[0] = _rej\n"
               "                        if len(_EJ) < 200000:\n"
               "                            _EJ.append([float(t - dt), _jj, _mq, float(r_old[_jj]), float(r[_jj]),\n"
               "                                        _Eb, _Ea, _rej, 0, float(_Eb / max(L.G * _mq / float(_rql[_k]), 1e-300))])\n")

    # ---- insertion 10: the MSD trace
    code = ins("        if not np.all(np.isfinite(r)) or float(np.min(r)) < POST_RMIN:\n",
               "        if ARM == 9:\n"
               "            _qm = qtot(r) - (4 * math.pi / 3) * nbar(t) * r ** 3\n"
               "            _i = int(np.argmin(r))\n"
               "            _yi = L.G * _qm[_i] / max(r[_i], 1e-300) ** 2\n"
               "            _rr = max(float(np.min(r)), 1e-300)\n"
               "            _rQi = math.sqrt(L.G * abs(_qm[_i]) / a0) if _qm[_i] != 0.0 else 0.0\n"
               "            if abs(_yi) >= 0.999999 * a0:\n"
               "                POST_FNS['ev']['clip'] += 1\n"
               "            _trace.append([float(t), float(dt), float(_rr), int(_i), float(_qm[_i]), float(_yi),\n"
               "                           float(a0 * _yi / (a0 - abs(_yi))) if abs(_yi) < a0 else float('nan'),\n"
               "                           float(L.G * _qm[_i] / _rr ** 2), float(_rQi), float(np.min(r)),\n"
               "                           float(np.max(r)), int(bool(np.any(r < 0.0)))])\n"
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
               "    if ARM in %r:\n" % (BARRIER,)
               + "        try:\n"
               "            _rows = POST_FNS['snap_turns'](t, r, v)\n"
               "        except Exception:\n"
               "            _rows = []\n"
               "        if _rows:\n"
               "            _TSNAP.append(dict(z=float(1 / cos.a_of_t(t) - 1), t=float(t), thr=-1.0, rows=_rows))\n"
               "    POST_META.update(tf=_tf[0], stop=_STOP[0], nout=_n_out[0], nin=_n_in[0],\n"
               "                     qout=_q_out[0], qin=_q_in[0], qtotal=float(MX[-1]),\n"
               "                     rmin=float(np.min(r)), rmax=float(np.max(r)), steps2=int(nsteps),\n"
               "                     ev=dict(_nev), trace=list(_trace), turns=list(_TSNAP),\n"
               "                     drift=_drift_of(_EJ),\n"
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
        # F5: per-shell turning-radius snapshots (first reflected frame, z = 2.2/0.3/0.0)
        want = (len(POST_FNS["turns"]) == 0 and POST_FNS["ev"]["turn"] > 0)
        thr = 9.9 if want else None
        for zs in (2.2, 0.3, 0.0):
            if all(d.get("thr") != zs for d in POST_FNS["turns"]) and z <= zs and rf > 0 and POST_FNS["ev"]["turn"] > 0:
                want = True
                thr = zs
        if want and len(POST_FNS["turns"]) < 5:
            try:
                rows = POST_FNS["snap_turns"](t, r, v)
            except Exception:
                rows = []
            if rows:
                POST_FNS["turns"].append(dict(z=float(z), t=float(t), thr=(9.9 if thr is None else float(thr)), rows=rows))
        return out

    NS = {"__file__": DEV, "__name__": "fld1_shells_qw5wa2"}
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
    NS["POST_TURN_SNAP"] = TURN_SNAP
    NS["TURN_SNAP"] = TURN_SNAP
    NS["_turn_full"] = turn_full
    NS["_vfull"] = vfull
    NS["_efull"] = efull
    NS["turn_full"] = turn_full
    NS["vfull"] = vfull
    NS["efull"] = efull
    NS["_drift_of"] = _drift_of
    st = stored_run(footing, lM)
    c = st["series_cols"]
    S = np.array(st["series"], float)
    NS["POST_REXT"] = (S[:, c.index("t_since_start_gyr")].copy(), S[:, c.index("R_3_kpc")].copy())
    NS["_CODE"] = code

    exec(compile(code, DEV, "exec"), NS)
    L = NS["L"]; G = L.G; EPS = NS["EPS"]
    return NS, SNAP


def build(arm, footing, lM, ton=None):
    NS, SNAP = prepare(arm, footing, lM, ton)
    L = NS["L"]; EPS = NS["EPS"]; G = L.G
    res = NS["run"](footing, lM, mode="hubble", law="on", N=2400, grid="scaled",
                    ECORR=(ARMS[arm] in (0, 13)))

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
    out = dict(lane="QW5_WALLOFF2", arm=arm, arm_code=ARMS[arm], footing=footing, logMb=lM,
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
    # F5: the per-shell turning-radius table (the first reflected snapshot)
    tt = meta.get("turns") or []
    if tt:
        r0 = tt[0]
        print(f"F5 turning radii at z = {r0['z']:.3f} (t = {r0['t']:.6f} TU), {len(r0['rows'])} shells "
              f"(shell m_Msun r_Q r_t r_t/r_Q E v r floor):")
        for row in r0["rows"][:40]:
            print("TURN %6d %12.4e %10.5e %10.5e %8.4f %12.5e %10.5e %10.5e %d" % tuple(row))
        rr = np.array([x[3] / x[2] for x in r0["rows"]], float)
        rr = rr[np.isfinite(rr)]
        if len(rr):
            print(f"F5 r_t/r_Q over the {len(rr)} listed shells: min {rr.min():.5f}, median "
                  f"{np.median(rr):.5f}, max {rr.max():.5f}; floor shells {sum(x[8] for x in r0['rows'])}")
    print(TERMINATION)


if __name__ == "__main__":
    arm, footing, lM = sys.argv[1], sys.argv[2], float(sys.argv[3])
    ton = float(sys.argv[4]) if len(sys.argv) > 4 else None
    t0 = time.time()
    build(arm, footing, lM, ton)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
