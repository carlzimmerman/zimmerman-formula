#!/usr/bin/env python3
"""Control C1 · F2K34 reconstruction (MUST PASS; exit 0).

The committed read-only QW5_Q2NEG construction reproduces its stored witness table on all six cells
(thresholds as frozen: 1e-9 abs/rel, 1e-12 rel on the C anchors; booleans equal).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5lq_common as L  # noqa: E402

ok = True
for key in L.KEYS:
    v, f = key.split('|')
    cell, basis, mem = L.make_member(v, f, -0.02)
    b = L.Q2.battery(cell, mem)
    st = L.WIT[key]
    rows = [('q2_fit', abs(b['q2_fit'] - st['q2_fit']), 1e-9),
            ('q3_fit', abs(b['q3_fit'] / st['q3_fit'] - 1), 1e-9),
            ('Q_u1', abs(b['Q_u1'] / st['Q_u1'] - 1), 1e-9),
            ('Q_um', abs(b['Q_um'] / st['Q_um'] - 1), 1e-9),
            ('rho0', abs(b['rho0'] / st['rho0'] - 1), 1e-9),
            ('c3', abs(b['c3'] / st['c3'] - 1), 1e-9),
            ('energy', abs(b['energy'] / st['energy'] - 1), 1e-9),
            ('C_08', abs(b['C_08'] / st['C_08'] - 1), 1e-12),
            ('C_x', abs(b['C_x'] / st['C_x'] - 1), 1e-12),
            ('ratio', abs(b['ratio'] / st['ratio'] - 1), 1e-12)]
    bools = all(bool(b[z]) == bool(st[z]) and bool(b[z]) for z in ('Z2', 'Z3', 'Z4', 'Z5', 'Z6', 'Z8', 'Z7'))
    k_ok = all(x <= t for _, x, t in rows) and bools
    ok &= k_ok
    print('C1 %-12s worst %.2e  booleans %s  -> %s'
          % (key, max(x for _, x, _ in rows), 'OK' if bools else 'DIFF', 'PASS' if k_ok else 'FAIL'))
print('C1 %s' % ('PASS 6/6' if ok else 'FAIL'))
sys.exit(0 if ok else 2)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
