# QW5_P_ELIM — DEPARTURES

Lane QW5_P_ELIM, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Criteria commit 242558cd2b.

Every departure below is a statement of the work versus the frozen criteria, with the effect on
the frozen thresholds named. No threshold was loosened; no check was dropped.

## D1. FROZEN_CRITERIA.md I2 printed the sign of the closed form the other way; the work fixed it

Frozen (criteria section 2, I2): `EL_P = -D_r[ Phi_P ], Phi_P := r^2 ( lam W'(pi) - S_r )`.
The exact assembly of the record's P sector gives `EL_P = +D_r[ Phi_P ]` (the partials are
`-2 r S` and `-r^2 S`, so `EL_P = D_r(2rS) + lam D_r(r^2 W') - D_r^2(r^2 S) = lam D_r(r^2 W')
- D_r(r^2 S_r) = D_r[ r^2 ( lam W' - S_r ) ]`; verified in `qw5_pe_sympy.out` I2 with residual
exactly 0, and in Lean `ELPB_flux`). The frozen *question*, the residual-zero *threshold*, the
identification and the force law are unchanged; only the printed sign of the frozen identity was
wrong, and the corrected identity is what is proved. Consequence checked explicitly: the
corrected sign gives the record's force law with the record's sign, `S_r = +lam W' > 0` for
`p > 0`, which the wrong sign would have contradicted. Recorded here rather than edited into the
frozen file.

## D2. The Green identity I3 is certified symbolically, not as a Lean theorem

Frozen (criteria section 2, I3): the exact Green identity with every boundary term.
`qw5_pe_sympy.py` proves it exactly (I3a R-A, I3b R-B, residuals 0, `qw5pe_sympy.out`) for an
arbitrary C^2 variation `dP`. It is NOT a Lean theorem: the Lean module states the assembled EL,
its closed forms, the flux/force-law/signed-law chain, the bridge tie and the witnesses, but does
not formalize the variational first-variation functional (the same boundary that QW4 drew: its
B1/B7/B8 are symbolic identities with Lean analogues only where the object is a plain
derivative). The space twin of the frozen list (T4, the `-r^2 S dP_r` boundary term) is therefore
the sympy twin `--mutate-boundary` (exit 1, failing I3b exactly), not a Lean twin. Everything
else in the frozen twin list (T1, T2, T3, T5) is a Lean twin.

## D3. Frozen wording "each of I1-I7 is a sympy identity and a Lean theorem" is narrower in Lean

The Lean layer covers I1 (`ELPA_closed`), I2 (`ELPB_flux`), I5 (`forceLaw_of_elP`), I4
(`enclosed_polarization_eq_flux`, `signed_law_of_flux`), I7 (`hforce_of_constraint`), I6
(`ELPA_residual`, `residual_const_w`), plus the two witnesses (`witness_const`,
`witness_forceLaw`). It does not cover the s-chart transcription I2s (symbolic only, the same
identity in the record's `s` variable) nor I3 (D2). All seven are exact symbolic identities with
residual exactly 0; six of the seven are Lean theorems.

## D4. W's domain is a strengthening in Lean

The record's W is used on `|p| < 1` (H2b). The Lean theorems hypothesize `W` differentiable
everywhere (`∀ x, HasDerivAt W (deriv W x) x`), i.e. a total smooth W rather than the record's
domain-restricted one. This is a strengthening of the hypothesis, not a weakening of the
conclusion; the identification's scope stays `|p| < 1` as frozen. `|p| < 1` itself is not used in
the Lean statements (it enters only through the record's W being the function
`p/(1-|p|)` there).

## D5. THEORY.md's F[C,Q] paragraph carries a sign discrepancy; reported, not repaired

THEORY.md ("How to generate a candidate..."): `F[C,Q] = ∫[(∂C)^2/(2 eta^2 x^2) + x^2 W((Q-C)/x^2)]dx`
with `W'(p) = p/(1-|p|)` is said to have "the Euler equation ... exactly the radial equation
above". Its EL in `C` is `C_xx - 2 C_x/x = +eta^2 x^2 W'(p)`, while the printed radial equation is
`C_rr - 2 C_r/r = -mu^2 (Q-C)/(1-|p|) = -mu^2 x^2 W'(p)`; with `eta = mu r_M > 0` the two differ
by an overall sign. This lane takes T1-T4 verbatim as frozen, does not repair and does not
exploit that paragraph, and reports the discrepancy for the record's owner. (It does not touch
this lane's result: the signed law is derived from the charge current, and the force law from
EL_P, neither from F.)

## D6. Twin/control counts

Frozen list: five Lean twins (T1-T5). Delivered: four Lean twins (T1 sign, T2 W-argument,
T3 measure, T5 constant) each failing on content with the error inside the twin file, plus the
sympy twin `--mutate-boundary` for T4 (D2). Controls: four byte copies of the module, all
compiling. A twin that compiled would be a FINDING; none did.

## D7. One build-invocation artefact

The first full build of this lane (before the twins were regenerated with line-comment headers)
reported the twins failing on a doc-comment placement rather than on content. That run's captures
were not used: the twins were regenerated and the whole build was rerun from an empty folder into
a second empty folder outside the repository, and every capture in this lane is from that second
run. `qw5pe_build.out` is the run of record.

## D8. Reading R-A is refuted, not merely set aside

The lane's own criteria asked for the outcome words "P-ELIMINATION PROVED (scope) / PROVED MODULO
one named step (exact) / OPEN (exact step)" and a REFUTED category for a reading failing on
content. R-A (QW4's literal W slot) fails on content: it contradicts the record's force law in
sign and forces an exponential profile (I6). It is reported as REFUTED with its exact residual
and witness, not repaired by changing the record's density.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
