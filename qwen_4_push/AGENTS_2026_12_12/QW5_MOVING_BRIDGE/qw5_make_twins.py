#!/usr/bin/env python3
"""QW5_MOVING_BRIDGE twin generator. qwen_4_push wave 2026-12-12.
Information only; adopts nothing; changes no gate word.

usage: python3 qw5_make_twins.py

Generates, from QW5_Premises.lean (byte-anchored), three twin sources in twins/ and their
controls in twins/controls/. Each twin mutates ONE frozen object and must FAIL to compile with
an error inside the twin file; each control is the same file with the mutation undone (a byte
copy of QW5_Premises.lean) and must COMPILE.

  T1 Sign    : the H3 conclusion's denominator (1 - |p s|) -> (1 + |p s|)
               (polarisation sign reversed, the frozen mutation of QW4/QW5)
  T2 Planar  : the spherical term " + 2 * deriv C s / (1 - s)" removed from the H3 conclusion
               (dropped 2/r spherical factor, the frozen mutation)
  T3 Flux    : a nonzero inner flux constant J is added to the H3 conclusion
               (the center-flux constant is RETAINED, never silently dropped; with J retained
               the comparison inequality is not supplied unless J <= 0)

The mutation sites are located by exact-string substitution with an asserted count, so a change
in the record source that moves the site is a hard error here, never a silent no-op.
"""
import os, hashlib, sys

LANE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(LANE, 'QW5_Premises.lean')
raw = open(SRC, encoding='utf-8').read()
sha = hashlib.sha256(raw.encode()).hexdigest()

H3_CONC = ('    deriv (deriv C) s + 2 * deriv C s / (1 - s) = -b ^ 2 * (Q s - C s) / (1 - |p s|) := by')
assert raw.count(H3_CONC) == 1, 'h3_sform conclusion site not found exactly once'

T1 = raw.replace(H3_CONC, H3_CONC.replace('(1 - |p s|)', '(1 + |p s|)'))
T2 = raw.replace(H3_CONC,
                 '    deriv (deriv C) s = -b ^ 2 * (Q s - C s) / (1 - |p s|) := by')
H3_BINDERS = 'theorem h3_sform {K G a0 M R mu b x : ℝ} {C Q p rho rho\' : ℝ → ℝ} {s : ℝ}'
assert raw.count(H3_BINDERS) == 1, 'h3_sform binder site not found exactly once'
T3 = raw.replace(H3_BINDERS,
                 'theorem h3_sform {K G a0 M R mu b x J : ℝ} {C Q p rho rho\' : ℝ → ℝ} {s : ℝ}')
T3 = T3.replace(H3_CONC,
                '    deriv (deriv C) s + 2 * deriv C s / (1 - s) = -b ^ 2 * (Q s - C s) / (1 - |p s|) + J := by')

os.makedirs(os.path.join(LANE, 'twins', 'controls'), exist_ok=True)
for name, txt in (('Sign', T1), ('Planar', T2), ('Flux', T3)):
    assert txt != raw, 'twin %s did not change the source' % name
    open(os.path.join(LANE, 'twins', 'QW5_TWIN_%s.lean' % name), 'w').write(txt)
for i, name in enumerate(('Sign', 'Planar', 'Flux')):
    open(os.path.join(LANE, 'twins', 'controls', 'QW5_Control%d_%s.lean' % (i + 1, name)), 'w').write(raw)

print('twins generated from QW5_Premises.lean sha256 %s' % sha)
for name in ('Sign', 'Planar', 'Flux'):
    print('twins/QW5_TWIN_%s.lean' % name)
print('controls: three byte copies of QW5_Premises.lean (mutation undone)')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
