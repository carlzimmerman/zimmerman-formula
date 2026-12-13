#!/usr/bin/env python3
"""QW7_CERT_V2_AUDIT splice: build the lane's REPAIRED control copy of the pinned draft.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

Audit object: MasterGravityCertV2.lean, sha256 9191407acb12674e3bde35f2dda7e8a6d1ad04eb7d120a474799841323446fef
(the working-tree version of 2026-12-12 23:15; it superseded an earlier 9503-byte version during this
audit window -- both fail to build, see DEPARTURES).

The repair is the MINIMUM needed for the file to elaborate, and it touches NO statement:
  R1  `residual_zero`, `inv_lt_one`, `inv_ratio` are `QW5CarrierStationary.*`; the draft calls them
      unqualified with no `open`. The repair qualifies the three calls (no `open`, no new name).
  R2  the proof body of `stationaryMember_pointwise` only: `hQC`'s `ring` cannot see through `B` and
      `|B|` (it ran before the `set` was folded in), `hY` used `div_eq_iff` as a term rewrite (it is
      an iff), and `hbal'` was referenced but never introduced. Statement unchanged.
  R3  `universe u` added (the `certified` application of the draft could not infer its universe in
      the `And` at the V2 conclusion; QW6's module declares it).
Everything else -- every def, `certifiedV2`'s signature and proof, the trailing axiom prints -- is
byte-identical. Output: MasterGravityCertV2_repaired.lean, a CONTROL (C2), never the draft.
"""
import hashlib, os

LANE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(LANE, 'MasterGravityCertV2.lean')
DST = os.path.join(LANE, 'MasterGravityCertV2_repaired.lean')

EXPECT = '9191407acb12674e3bde35f2dda7e8a6d1ad04eb7d120a474799841323446fef'
src = open(SRC, encoding='utf-8').read()
got = hashlib.sha256(src.encode()).hexdigest()
if got != EXPECT:
    raise SystemExit('draft hash changed: %s (expected %s)' % (got, EXPECT))

NEW_PROOF = '''  have hu0 : u ≠ 0 := ne_of_gt (lt_of_lt_of_le hu1 hu.1)
  have hu2ne : u ^ 2 ≠ 0 := ne_of_gt (by positivity : (0:ℝ) < u ^ 2)
  set B := Bsym Cm eta u with hBdef
  have hB : B = (2 * deriv Cm u / u - deriv (deriv Cm) u) / eta ^ 2 := rfl
  have hden0 : u ^ 2 + |B| ≠ 0 := ne_of_gt (by positivity)
  -- the charge difference is u^2 * p with p = B/(u^2 + |B|)  (B is the `set` local def)
  have hQC : MemberCharge Cm eta u - Cm u = u ^ 2 * (B / (u ^ 2 + |B|)) := by
    simp only [MemberCharge]
    rw [← hBdef]
    ring
  have hpu : (MemberCharge Cm eta u - Cm u) / u ^ 2 = B / (u ^ 2 + |B|) := by
    rw [hQC]
    field_simp [hu2ne, hden0]
  have habs : |B / (u ^ 2 + |B|)| = |B| / (u ^ 2 + |B|) := by
    rw [abs_div, abs_of_pos (by positivity : (0:ℝ) < u ^ 2 + |B|)]
  refine ⟨?_, ?_, ?_⟩
  · -- identity 1: the carrier equation, from QW5CarrierStationary.residual_zero
    have hres := QW5CarrierStationary.residual_zero (u := u) (eta := eta) (c1 := deriv Cm u)
      (c2 := deriv (deriv Cm) u) (B := B) hu0 he hB
    rw [hpu, hQC, habs]
    linarith
  · -- identity 2: the cap, from QW5CarrierStationary.inv_lt_one
    rw [hpu]
    exact QW5CarrierStationary.inv_lt_one hu0
  · -- identity 3: the static force balance, from inv_ratio and MemberBalance
    have hY : (B / (u ^ 2 + |B|)) / (1 - |B| / (u ^ 2 + |B|)) = B / u ^ 2 := by
      have h := QW5CarrierStationary.inv_ratio (u := u) (B := B) hu0
      rw [eq_div_iff hu2ne]
      linarith
    have h1 : MemberCharge Cm eta u = Cm u + u ^ 2 * B / (u ^ 2 + |B|) := by
      linarith [hQC]
    have hbal' := hbal u hu
    rw [hpu, habs, hY]
    field_simp [hu2ne]
    linarith [h1, hbal']
'''

# ---- R2: replace only the pointwise proof body ----
i = src.index('theorem stationaryMember_pointwise')
j = src.index(':= by', i) + len(':= by')
k = src.index('\n\n/-- **(D2) The reduction.**')
out = src[:j] + '\n' + NEW_PROOF + src[k:]

# ---- R1: the record citations -- already qualified in the new proof above ----
# (the old proof body, which carried the three unqualified calls, is the region replaced by R2)
import re as _re
_code = _re.sub(r'/-.*?-/', '', out, flags=_re.S)
_code = _re.sub(r'--[^\n]*', '', _code)
for _bare in ['residual_zero (u := u)', 'inv_lt_one hu0', 'inv_ratio (u := u)']:
    _bad = [l for l in _code.splitlines()
            if _bare in l and 'QW5CarrierStationary.' + _bare not in l]
    if _bad:
        raise SystemExit('unqualified record citation remains: %r' % _bad)

# ---- R3: universe u (the `certified` application could not infer it inside `And`) ----
marker = 'namespace TheoryOfGravity\n'
assert marker in out
out = out.replace(marker, marker + '\nuniverse u\n', 1)

# ---- label the copy in its own header (documentation only) ----
m2 = '`TheoryOfGravity.certifiedV2` extends `TheoryOfGravity.certified`'
label = ('REPAIRED CONTROL COPY (lane QW7_CERT_V2_AUDIT). This is NOT the draft: it is the pinned draft\n'
         'with the minimum changes that make it elaborate (three qualified record citations, the\n'
         '`stationaryMember_pointwise` proof body, and a `universe u`). No definition, no theorem\n'
         'statement, `certifiedV2` and no trailing `#print axioms` line is touched. It is control C2;\n'
         'it adopts nothing.\n\n')
assert m2 in out
out = out.replace(m2, label + m2, 1)

open(DST, 'w', encoding='utf-8').write(out)
print('draft sha256   ', got)
print('repaired sha256', hashlib.sha256(out.encode()).hexdigest())
print('bytes', len(out))
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
