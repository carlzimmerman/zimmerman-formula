#!/usr/bin/env python3
"""QW7_CERT_V2_AUDIT — the balance diagnostic (D9 of DEPARTURES). qwen_4_push wave 2026-12-12.
Information only; adopts nothing; changes no gate word.
kappa = 1/2, the 5.41 share and L* FITTED; footings never pooled.

Reads the record member's own inner-carrier coefficients and eta from
QW5_CARRIER_STATIONARY_results.json (no number is typed in by hand), evaluates

    B(u)      = (2 C'(u)/u - C''(u)) / eta^2                     (the draft's `Bsym`)
    p(u)      = B/(u^2 + |B|)                                    (the carrier-first inversion)
    balance   = B(u) - (1 + C(u) + u^2 p(u))                      (`MemberBalance`, pointwise)
    id3 LHS   = p/(1 - |p|) = B/u^2                              (identity 3, left side)
    id3 RHS   = (1 + Q(u))/u^2,  Q = C + u^2 p                    (identity 3, right side)

on the frozen grid u = 0.5, 1, 2, 5, 10, 15, 20, 22 and writes qw7cva_balance_check.out.
A zero balance means the draft's single equation is a data-side check; O(1) means it is not.
"""
import json, math, os

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, '..', '..', '..'))
SRC = os.path.join(REPO, 'qwen_4_push', 'AGENTS_2026_12_12', 'QW5_CARRIER_STATIONARY',
                   'QW5_CARRIER_STATIONARY_results.json')
GRID = [0.5, 1.0, 2.0, 5.0, 10.0, 15.0, 20.0, 22.0]

HEAD = ('# QW7_CERT_V2_AUDIT — the balance diagnostic (D2: is `MemberBalance` a data-side check?)\n'
        '# source: qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_STATIONARY/QW5_CARRIER_STATIONARY_results.json\n'
        '# member: cells[<variant|footing>]; coefficients c0..c7 of C(u) = sum c_k u^k on the inner branch;\n'
        '# eta from the same cell. B(u) = (2C_u/u - C_uu)/eta^2 ; p = B/(u^2+|B|) ; Q = C + u^2 p.\n'
        '# balance residual = B - (1 + C + u^2 p)  (pointwise `MemberBalance`); identity 3 asks it = 0.\n'
        '# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
TERMLINE = ('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
            'adopts nothing; changes no gate word.')

d = json.load(open(SRC))
lines = [HEAD]


def evaluate(cell):
    co = cell['c']
    eta = float(cell['eta'])
    if not any(co):
        return None

    def C(u):
        return sum(a * u ** k for k, a in enumerate(co))

    def Cp(u):
        return sum(k * a * u ** (k - 1) for k, a in enumerate(co) if k >= 1)

    def Cpp(u):
        return sum(k * (k - 1) * a * u ** (k - 2) for k, a in enumerate(co) if k >= 2)

    rows = []
    for u in GRID:
        B = (2 * Cp(u) / u - Cpp(u)) / eta ** 2
        p = B / (u * u + abs(B))
        Q = C(u) + u * u * p
        bal = B - (1 + C(u) + u * u * p)
        lhs = p / (1 - abs(p))
        rhs = (1 + Q) / (u * u)
        rows.append((u, C(u), B, p, bal, lhs, rhs, (lhs - rhs) / rhs if rhs else float('nan')))
    return eta, rows


for key in ['c|canonical', 'm|canonical', 'p|canonical', 'c|alt', 'm|alt', 'p|alt']:
    cell = d['cells'][key]
    ev = evaluate(cell)
    lines.append('')
    lines.append('## cell %s  (eta = %.9f, Q(u_m) = %.6f, footing a0 = %.4e)'
                 % (key, cell['eta'], cell['Q_um'], cell['a0']))
    if ev is None:
        lines.append('# no inner coefficients in this cell (not evaluated)')
        continue
    eta, rows = ev
    lines.append('# u        C(u)          B(u)          p(u)          balance residual   id3 LHS       id3 RHS       (LHS-RHS)/RHS')
    worst = 0.0
    for u, Cv, B, p, bal, lhs, rhs, rel in rows:
        worst = max(worst, abs(bal))
        lines.append('  %-6.1f  %12.6f  %12.6e  %12.6e  %16.6e  %12.6e  %12.6e  %12.3e'
                     % (u, Cv, B, p, bal, lhs, rhs, rel))
    lines.append('  max |balance residual| over the grid: %.6e (a data-side check would need <= 1e-09)' % worst)

open(os.path.join(LANE, 'qw7cva_balance_check.out'), 'w').write('\n'.join(lines) + '\n' + TERMLINE + '\n')
print('\n'.join(lines[-6:]))
print('wrote', os.path.join(LANE, 'qw7cva_balance_check.out'))
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
