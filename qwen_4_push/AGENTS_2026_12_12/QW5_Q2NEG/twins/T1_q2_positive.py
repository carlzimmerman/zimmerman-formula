#!/usr/bin/env python3
"""TWIN T1 (must FAIL on content): the sign of (K2) flipped.

Builds the witness construction (F2K34, quintic B-spline, minimum bending over (K1)-(K5)) with
c4 = -eta^2 q2/(4(1-|q2|)) evaluated at q2 = +0.02 while the lane's target is q2 = -0.02.  The
frozen Z1a sign clause (Q_u(0+) = 2 q2 < 0) must FIRE and reject the member.  Exit 1 when caught;
exit 0 means the frozen criteria could not separate the sign of the central charge density.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5q2_common as qc  # noqa: E402

TARGET = -0.02              # the lane's claimed target
MUTANT = +0.02              # the mutation: (K2) evaluated with the opposite sign
cell = qc.Cell('c', 'canonical')
basis = qc.Basis('spline', cell, qc.KNOTS['K34'], grid=cell.grid_inner)
m = qc.linear_member(cell, basis, MUTANT, 'F2K34')
t = qc.battery(cell, m, full=False)
print('T1 target %+.3f ; mutant q2 used in (K2) = %+.3f ; c4_target = %+.6e'
      % (TARGET, MUTANT, qc.c4_of(MUTANT, cell.eta)))
print('T1 measured: Z1a=%s (fit %s Q0 %s sign %s) ; 2 q2 = %+.3e ; q2_exact = %+.6f'
      % ('PASS' if t['Z1a'] else 'FAIL', 'PASS' if t['Z1a_fit'] else 'FAIL',
         'PASS' if t['Z1a_Q0'] else 'FAIL', 'PASS' if t['Z1a_sign'] else 'FAIL',
         2.0 * m.q2, t['q2_exact']))
print('T1 firing gate: the frozen Z1a sign clause requires Q_u(0+) = 2 q2 < 0; the mutation gives'
      ' 2 q2 = %+.3e > 0 -> Z1a REJECTS the member.' % (2.0 * m.q2))
print('T1 q2-positive twin: %s' % ('FAILED AS REQUIRED' if not t['Z1a'] else 'PASSED (criteria wrong?)'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(1 if not t['Z1a'] else 0)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
