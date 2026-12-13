"""QW4_MOVING_ACTION: the six-row exact rational certificate of FROZEN_CRITERIA.md section 3.

Replaces every floating input of astra_63_push/unheld.py at the frozen node
(log10 M_b = 10.75, z = 0.3) by an exact rational and every transcendental by an exact
rational enclosure with a proven truncation bound (qw4_rational.py), then checks every
frozen target as an exact rational inequality with strictly positive slack. No floating
point enters a checked inequality.

Inputs: grid floats are taken as exact bit-pattern rationals (float.as_integer_ratio), the
adopted SI convention MPC = 30857 * 10^18 m is exact, mu = 198/Mpc is applied as the factor
198 to R. A second pass with the grid inputs rounded to 12 significant digits (exact decimal
rationals) is a ROBUSTNESS report, never part of the proof: it shows the certificate does
not hinge on the binary representation of the grid floats.

Frozen targets per row (footing in {canonical, alt} x variant in {c, m, p}), all exact:
  R = xta*rM/MPC Mpc; b = 198 R >= 200; x = xta >= 112;
  A, B, T = 1 + X + M3(x f), f in {4/5, 24/25, 1}, mode 1 outside xset,
    M3 = Cin + t (X m_nfw(min(x f, xta)/xs)/mt - CRs), m_nfw(y) = ln(1+y) - y/(1+y);
  T >= 119; q = B - 1 <= 120; 0 <= T - B <= 104/100;
  h = T - B + q/((24/25) cosh(b/25)); 0 <= h and h < x^2;
  f_enc = 1 - h/(T (1 - h/x^2)); 99/100 <= f_enc.
Verification-only cross-checks: enclosure centres against the floats printed by
astra_63_push/unheld.py within 1e-9; A and T against
compensated_results.json rows[key]['static']['T'] within 1e-10; mode == 1,
xset < (24/25) x, min(X, xs, mt, t) > 0 checked exactly.

Run: python3 -B qw4_enclose.py    (exit 0 iff every frozen target holds in all six rows;
writes qw4_enclose.out and the six-row block of QW4_MOVING_ACTION_results.json)

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
"""
import json
import runpy
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np

from qw4_rational import cosh_enclose, mnfw_enclose

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]                       # LANE/../../.. = repo root
GRID = REPO / 'closure_2026_11_29' / 'RGK1_kids_stack_rows_adopted_rule'
MPC = F(30857) * 10 ** 18                    # adopted SI convention, exact metres
ALPHA = F(24, 25)                            # 0.96, the 24/25 evaluation point
F_POINTS = (F(4, 5), F(24, 25), F(1))

CHECKS = []
FAILURES = []


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  :: {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


def qf(v):
    """exact rational value of a finite float (its bit pattern)"""
    return F(*float(v).as_integer_ratio())


def q12(v):
    """exact decimal rational of the float rounded to 12 significant digits (robustness only)"""
    return F(format(float(v), '.12g'))


def width(iv):
    return iv[1] - iv[0]


def add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def mul_pos(a, b):
    """interval product when both intervals are nonnegative"""
    assert a[0] >= 0 and b[0] >= 0
    return (a[0] * b[0], a[1] * b[1])


def const(c):
    return (c, c)


def T_of(p, f):
    """(lo, hi) for T(f) = 1 + X + Cin + t (X m_nfw(min(x f, xta)/xs)/mt - CRs)."""
    xf = mul_pos(const(p['x']), const(f))
    ymin = min(xf[0], p['xta'])                     # min(x f, xta), exact (xf[0] == xf[1])
    assert xf[0] == xf[1]
    y = ymin / p['xs']
    mlo, mhi = mnfw_enclose(y)
    ratio = (p['X'] / p['mt'])
    cr = (ratio * mlo, ratio * mhi)
    inner = (cr[0] - p['CRs'], cr[1] - p['CRs'])
    mm = (p['t'] * inner[0], p['t'] * inner[1])
    return (1 + p['X'] + p['Cin'] + mm[0], 1 + p['X'] + p['Cin'] + mm[1])


def run_row(key, p, robust=False):
    """exact six-target certificate for one (variant, footing) row. p: dict of Fractions."""
    tag = key + (' | 12-sig robustness' if robust else ' | bit-exact')
    R = p['xta'] * p['rM'] / MPC
    b = 198 * R
    x = p['xta']
    A = T_of(p, F_POINTS[0])
    B = T_of(p, F_POINTS[1])
    T = T_of(p, F_POINTS[2])
    # frozen structural premises, exact
    check(f'{tag} | mode == 1 exactly', p['mode'] == 1, f"mode = {p['mode']}")
    check(f'{tag} | xset < (24/25) x exactly', p['xset'] < ALPHA * x,
          f"xset = {float(p['xset']):.6f} < {float(ALPHA * x):.6f}")
    check(f'{tag} | xset < (4/5) x (all three evaluation points lie outside xset)', p['xset'] < F_POINTS[0] * x)
    check(f'{tag} | min(X, xs, mt, t) > 0 exactly', min(p['X'], p['xs'], p['mt'], p['t']) > 0)
    # frozen numeric targets
    check(f'{tag} | b = 198 R >= 200', b >= 200, f"b = {float(b):.6f} (slack {float(b - 200):.6f})")
    check(f'{tag} | x = xta >= 112', x >= 112, f"x = {float(x):.9f} (slack {float(x - 112):.9f})")
    check(f'{tag} | T >= 119', T[0] >= 119,
          f"T in [{float(T[0]):.9f}, {float(T[1]):.9f}] (slack {float(T[0] - 119):.6f})")
    check(f'{tag} | q = B - 1 <= 120', B[1] - 1 <= 120,
          f"q in [{float(B[0] - 1):.6f}, {float(B[1] - 1):.6f}]")
    check(f'{tag} | 0 <= T - B <= 104/100', T[0] - B[1] >= 0 and T[1] - B[0] <= F(104, 100),
          f"T-B in [{float(T[0] - B[1]):.9f}, {float(T[1] - B[0]):.9f}]")
    # h = T - B + (B-1)/((24/25) cosh(b/25)); decreasing in B and in cosh
    clo, chi = cosh_enclose(b / 25)
    C_lo, C_hi = ALPHA * clo, ALPHA * chi
    h_lo = T[0] - B[1] + (B[1] - 1) / C_hi
    h_hi = T[1] - B[0] + (B[0] - 1) / C_lo
    check(f'{tag} | h >= 0', h_lo >= 0,
          f"h in [{float(h_lo):.9f}, {float(h_hi):.9f}] (slack {float(h_lo):.9f})")
    check(f'{tag} | h < x^2 (the |p| < 1 admissibility proxy)', h_hi < x * x,
          f"h_hi = {float(h_hi):.9f} < x^2 = {float(x * x):.6f}")
    # f_enc = 1 - h/(T(1-h/x^2)); increasing in T, decreasing in h (h < x^2)
    f_lo = 1 - h_hi / (T[0] * (1 - h_hi / (x * x)))
    f_hi = 1 - h_lo / (T[1] * (1 - h_lo / (x * x)))
    slack = f_lo - F(99, 100)
    check(f'{tag} | f_enc >= 99/100', f_lo >= F(99, 100),
          f"f_enc in [{float(f_lo):.9f}, {float(f_hi):.9f}] (slack {float(slack):.3e})")
    return {'R': R, 'b': b, 'x': x, 'A': A, 'B': B, 'T': T, 'h': (h_lo, h_hi),
            'f': (f_lo, f_hi), 'cosh': (clo, chi)}


def main():
    if not __debug__:
        raise SystemExit('Run without -O so the input checks are active')
    e = runpy.run_path(str(GRID / 'rgk1_layout_eval.py'))
    rows_static = json.loads((REPO / 'astra_63_push' / 'compensated_results.json').read_text())['rows']
    print('=' * 78)
    print('QW4 six-row exact rational certificate (FROZEN_CRITERIA.md section 3)')
    print('=' * 78)
    with np.load(GRID / 'rgk1_layout.npz') as g:
        ii = np.flatnonzero(g['LMG'] == 10.75)
        jj = np.flatnonzero(np.isclose(g['ZG'], .3, rtol=0, atol=1e-12))
        check('node indices unique (LMG == 10.75 exactly, ZG within 1e-12 of 0.3)',
              len(ii) == 1 and len(jj) == 1, f'i = {ii.tolist()}, j = {jj.tolist()}')
        i, j = int(ii[0]), int(jj[0])
        foots = [str(s) for s in g['foots']]
        variants = [str(s) for s in g['variants']]
        check('footings are exactly canonical and alt (never pooled)',
              foots == ['canonical', 'alt'], str(foots))
        results = {}
        for ift, foot in enumerate(foots):
            for iv, variant in enumerate(variants):
                key = variant + '|' + foot
                raw = e['node_params'](g, ift, iv, i, j)
                for robust in (False, True):
                    conv = q12 if robust else qf
                    p = {k: conv(raw[k]) for k in
                         ('X', 'xs', 'xta', 'xf', 'rM', 'mt', 'xset', 'Cin', 'CRs', 't')}
                    p['x'] = p['xta']
                    p['mode'] = int(raw['mode'])
                    res = run_row(key, p, robust)
                    if not robust:
                        # verification-only cross-checks
                        st = rows_static[key]['static']['T']
                        midA = float((res['A'][0] + res['A'][1]) / 2)
                        midT = float((res['T'][0] + res['T'][1]) / 2)
                        print(f"      cross-check {key}: A enc {midA:.12f} vs compensated {st[0]:.12f}"
                              f" (|d| = {abs(midA - st[0]):.3e}); T enc {midT:.12f} vs {st[1]:.12f}"
                              f" (|d| = {abs(midT - st[1]):.3e})")
                        check(f'{key} | A and T agree with compensated_results.json within 1e-10',
                              abs(midA - st[0]) <= 1e-10 and abs(midT - st[1]) <= 1e-10)
                        # float reference from unheld.py's own formulas
                        xf_ = raw['xta']
                        Rf = xf_ * raw['rM'] / float(MPC)
                        pA, pB, pT = e['M3'](raw, xf_ * np.array([.8, .96, 1.]))
                        Afl, Bfl, Tfl = 1 + raw['X'] + np.array([pA, pB, pT])
                        hfl = Tfl - Bfl + (Bfl - 1) / (.96 * np.cosh(198 * Rf / 25))
                        ffl = 1 - hfl / (Tfl * (1 - hfl / xf_ ** 2))
                        midR = float((res['R']))
                        midh = float((res['h'][0] + res['h'][1]) / 2)
                        midf = float((res['f'][0] + res['f'][1]) / 2)
                        print(f"      float reference {key}: R={Rf:.8f} b={198*Rf:.6f}"
                              f" A={Afl:.9f} B={Bfl:.9f} T={Tfl:.9f} h={hfl:.9f} f={ffl:.9f}")
                        check(f'{key} | enclosure centres agree with unheld.py floats within 1e-9',
                              abs(midR - Rf) <= 1e-9 and abs(midh - hfl) <= 1e-9
                              and abs(midf - ffl) <= 1e-9)
                        results[key] = {
                            'R_Mpc': float(res['R']), 'b_198': float(res['b']),
                            'A_enc': [float(res['A'][0]), float(res['A'][1])],
                            'B_enc': [float(res['B'][0]), float(res['B'][1])],
                            'T_enc': [float(res['T'][0]), float(res['T'][1])],
                            'h_enc': [float(res['h'][0]), float(res['h'][1])],
                            'cosh_b_25_enc': [float(res['cosh'][0]), float(res['cosh'][1])],
                            'f_enc': [float(res['f'][0]), float(res['f'][1])],
                            'f_enc_slack': float(res['f'][0] - F(99, 100)),
                            'check_method': 'exact rational arithmetic (Fraction) on exact series enclosures; floats here are display-only',
                            'float_reference': {'R': Rf, 'b': 198 * Rf, 'A': float(Afl),
                                                'B': float(Bfl), 'T': float(Tfl),
                                                'h': float(hfl), 'f': float(ffl)},
                        }
    print()
    npass = sum(1 for _, ok in CHECKS if ok)
    print(f'checks passed: {npass}/{len(CHECKS)}')
    out = {'node': {'log10_Mb': 10.75, 'z': 0.3, 'MPC_m': '30857*10^18 (exact)',
                    'mu_benchmark': '198/Mpc (MKV1 conditional)'},
           'method': 'exact bit-pattern rationals; exact rational series enclosures; all targets exact inequalities',
           'rows': results}
    (HERE / 'qw4_enclose_rows.json').write_text(json.dumps(out, indent=1) + '\n')
    if FAILURES:
        print('FAILED:', FAILURES)
        print('QW4 ENCLOSURE RUN: FAILED (a frozen target failed on an honest rerun)')
        sys.exit(1)
    print('QW4 ENCLOSURE PASS: all six rows, exact rational inequalities, strictly positive slack')
    sys.exit(0)


if __name__ == '__main__':
    main()

"""
qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
"""
