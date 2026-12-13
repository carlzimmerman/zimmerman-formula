#!/usr/bin/env python3
"""CONTROL K2 (must PASS): the K3 donor stock is exactly zero in the record's own layout.

Evaluates the RGK1 M3 profile (commit 2b49fa87e9) at 3.5 x_ta and 1.0 x_ta; both edges sit
in the constant branch beyond x_ta, so the debit shell holds no cold charge.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
import qw5dn_common as K

ok = True
for f in K.FOOTS:
    st = K.shell_stock(f)
    dev = abs(st['stock'])
    ok &= dev <= 1e-12 * max(abs(st['M3_3p5']), 1.0)
    print('CONTROL K2 %-9s x_ta %.6f r_M, x_set %.6f r_M; M3(3.5x) %.12f, M3(1.0x) %.12f, stock %.3e M_b'
          % (f, st['x_ta'], st['x_set'], st['M3_3p5'], st['M3_1p0'], st['stock']))
print('CONTROL K2: %s' % ('PASS' if ok else 'FAIL'))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
