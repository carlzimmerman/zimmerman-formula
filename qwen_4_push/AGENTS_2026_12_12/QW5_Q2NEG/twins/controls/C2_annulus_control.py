#!/usr/bin/env python3
"""CONTROL C2 (must PASS): Z0 — the re-solved annulus reproduces the stored QW5_CARRIER_NONHELD numbers.

Exit 0 only if C(0.8 x_ta), C(x_ta) match the stored values to relative <= 1e-6 and C(3.5 x_ta) = 0
to 1e-9 max(1, Cmax), on the canonical-c cell.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5q2_common as qc  # noqa: E402

cell = qc.Cell('c', 'canonical')
st = qc.STORED['annulus'][cell.key]
rel08 = abs(float(cell.sol.sol(0.8 * cell.x)[0]) - st['C_08']) / abs(st['C_08'])
relx = abs(float(cell.sol.sol(cell.x)[0]) - st['C_x']) / abs(st['C_x'])
cdon = float(cell.sol.sol(cell.U)[0])
cmax = float(np.max(cell.sol.y[0]))
ok = bool(rel08 <= 1e-6 and relx <= 1e-6 and abs(cdon) <= 1e-9 * max(1.0, cmax))
print('C2 annulus: C(0.8x)=%.9f vs %.9f (rel %.1e) ; C(x)=%.9f vs %.9f (rel %.1e) ; C(3.5x)=%+.2e'
      % (float(cell.sol.sol(0.8 * cell.x)[0]), st['C_08'], rel08,
         float(cell.sol.sol(cell.x)[0]), st['C_x'], relx, cdon))
print('C2 annulus control: %s' % ('PASS' if ok else 'FAIL'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
