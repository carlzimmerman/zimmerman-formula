#!/usr/bin/env python3
"""QW5_P_ELIM twin generator. qwen_4_push wave 2026-12-12. Information only; adopts nothing.

Reads the lane module QW5_P_ELIM.lean and writes, into twins/ and twins/controls/:

  QW5_TWIN_T1_Sign        ELPB's W' term sign flipped (the polarization-sign test)  -> must FAIL
  QW5_TWIN_T2_WArg        ELPB's W evaluated on the potential slot (reading R-A)   -> must FAIL
  QW5_TWIN_T3_Measure     ELPB's spherical 2/r term dropped (planar divergence)     -> must FAIL
  QW5_TWIN_T5_Constant    hforce_of_constraint with the chart constant K = a0^2    -> must FAIL
                          removed (the claim is then false by the factor K/a0^2)
  controls: a byte copy of the module for each twin                                -> must COMPILE

Every mutation is an exact string replacement; the script refuses to write a twin whose
mutation did not apply. The space twin T4 (the boundary term of the Green identity) is the
sympy twin --mutate-boundary of qw5_pe_sympy.py, because this lane's Lean layer states the
closed forms, not the variational Green identity as a theorem (see REPORT / DEPARTURES).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
"""
import os
import hashlib

LANE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(LANE, 'QW5_P_ELIM.lean')
TW = os.path.join(LANE, 'twins')
CT = os.path.join(TW, 'controls')
os.makedirs(CT, exist_ok=True)

base = open(SRC, encoding='utf-8').read()

MUTS = {
    'QW5_TWIN_T1_Sign': (
        '  (K / a0) * deriv (fun x : ℝ => x ^ 2 * deriv W (K * deriv P x / a0)) r\n'
        '    + deriv (fun x : ℝ => 2 * x * S x) r - deriv (deriv (fun x : ℝ => x ^ 2 * S x)) r',
        '  -((K / a0) * deriv (fun x : ℝ => x ^ 2 * deriv W (K * deriv P x / a0)) r)\n'
        '    + deriv (fun x : ℝ => 2 * x * S x) r - deriv (deriv (fun x : ℝ => x ^ 2 * S x)) r',
        'ELPB W\' term sign flipped',
    ),
    'QW5_TWIN_T2_WArg': (
        '  (K / a0) * deriv (fun x : ℝ => x ^ 2 * deriv W (K * deriv P x / a0)) r\n'
        '    + deriv (fun x : ℝ => 2 * x * S x) r - deriv (deriv (fun x : ℝ => x ^ 2 * S x)) r',
        '  (K / a0) * deriv (fun x : ℝ => x ^ 2 * deriv W (P x)) r\n'
        '    + deriv (fun x : ℝ => 2 * x * S x) r - deriv (deriv (fun x : ℝ => x ^ 2 * S x)) r',
        'W evaluated on the potential slot (reading R-A) in ELPB',
    ),
    'QW5_TWIN_T3_Measure': (
        '    + deriv (fun x : ℝ => 2 * x * S x) r - deriv (deriv (fun x : ℝ => x ^ 2 * S x)) r',
        '    - deriv (deriv (fun x : ℝ => x ^ 2 * S x)) r',
        'the spherical 2/r term dropped from the assembled EL',
    ),
    'QW5_TWIN_T5_Constant': (
        '  rw [h1, hconstraint s hs]\n  subst hK\n  field_simp',
        '  rw [h1, hconstraint s hs]\n  field_simp',
        'the chart constant K = a0^2 removed from hforce_of_constraint',
    ),
}

written = []
for name, (old, new, what) in MUTS.items():
    if base.count(old) != 1:
        raise SystemExit('mutation target not unique for %s: %d occurrences' % (name, base.count(old)))
    txt = base.replace(old, new)
    if txt == base:
        raise SystemExit('mutation did not apply for ' + name)
    hdr = ('-- TWIN %s: %s.\n-- This file is a copy of QW5_P_ELIM.lean with exactly one mutation; it must FAIL to\n'
           '-- compile, with the error inside this file (the mutated claim is false or unprovable).\n'
           % (name, what))
    # the header must sit before the first command; put it after the imports block
    marker = 'import Mathlib.Tactic\n'
    txt = txt.replace(marker, marker + '\n' + hdr, 1)
    open(os.path.join(TW, name + '.lean'), 'w', encoding='utf-8').write(txt)
    open(os.path.join(CT, name.replace('TWIN_', 'Control_') + '.lean'), 'w', encoding='utf-8').write(base)
    written.append((name, what, hashlib.sha256(txt.encode()).hexdigest()[:12]))

for n, what, h in written:
    print('%s  %s  sha256 %s' % (n, what, h))
print('controls: %d byte copies of QW5_P_ELIM.lean (sha256 %s)'
      % (len(written), hashlib.sha256(base.encode()).hexdigest()[:12]))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
      'adopts nothing; changes no gate word.')
