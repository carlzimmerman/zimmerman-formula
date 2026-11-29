# PAY2 result: the support field beyond the halo's edge is forced

kappa = 1/2 FITTED; not theory closed. Adopts nothing. A theory lane, not a data test; it changes no label,
scorecard word, count or row list. Untracked (commit freeze); nothing committed or pushed. Cold dark energy is a
gravitating field component, never a particle.

Owner, 2026-11-20: "swing it bro" (on settling PAY1's open caveat).

## Verdict

**GAUSS FORCED** (frozen rule, all known answers pass, both mutation arms bite, the blind twin agrees).

If the held charge is conserved, so that the support field P can be varied only at fixed charge -div P (the
reading the record already uses: Gauss neutrality and flux advection), then the radial Gauss field is the UNIQUE
minimum of the support energy, and a stationary point under every allowed variation. PAY1's field beyond the edge
is therefore not a choice. The 54 per cent of PAY1's cost that sits outside the edge (14.86 of 27.27 M_b v_f^2 at
59.5 M_b) stands.

This lane does not decide whether the charge IS conserved. The only other reading, P free beyond the edge with the
balance equation imposed there, creates charge: the law's halo continues (54.09 M_b more between the edge and
60 r_M at 5.41 M_b). That is a different amount of charge, which PAY1 already prices, not a different field for
the same charge.

## Why (the argument, checked three ways)

W(K|P|) is strictly convex in the vector P on |P| < 1 (f(w) = -w - ln(1 - w): f' = w/(1-w) > 0, f'' > 0). Its
gradient at the Gauss field is f'(w(r)) r-hat, a radial function times r-hat, which is the gradient of a bounded
potential; its integral against any decaying divergence-free perturbation vanishes. A stationary point of a
strictly convex functional on the set {div P fixed} is its unique global minimum. The P . grad Phi term of the
action does not see a divergence-free perturbation (it integrates to zero; KA4, 6e-16).

## Numbers

- Stage A (lead): 96 cases (5.41 and 59.5 M_b; dipole and quadrupole stream functions; windows inside, across and
  outside the edge; 1 to 30 per cent of |P_G|; both signs). dE > 0 in all 96; smallest +2.905e-05 eps0; dE
  quadratic (ratio 4 to 1.9e-4); linear term at most 1.8e-4 of the quadratic. Known answers: KA1 divergence
  3.3e-4, KA2 E_W at eps 0 reproduces PAY1 to 2.1e-8, KA3 scaling 1.9e-4, KA4 6.0e-16: all pass.
- Mutation arms: M1 (support energy sign reversed) gives dE < 0 in 96 of 96, NOT FORCED; M2 (a perturbation that
  is not divergence-free) fails KA1, KA3, KA4, NO VERDICT. Both bite. (The criteria expected M2 to be caught by
  the linear term; it is caught by the known answers instead, also a label change.)
- Stage B (blind twin, Opus, given only the energy functional and the profile; own method: 3-D compact bumps,
  three curl constructions, 72^3 Gauss-Legendre, 36 fields x 8 amplitudes): no perturbation lowers E; smallest
  dE +4.2e-08; first-order term below 3e-11 except two edge-straddling cases at 6e-8 and 4.9e-7 that shrink with
  the grid (quadrature error at the kink of w' at the edge). Its E_W: 4.93997299 (5.41) and 58.6422562 (59.5),
  PAY1's to 9 digits. It gave the same convexity argument independently.
- Lean `PAY2.lean`, 4 theorems: the tangent-line inequality of f (T1), its strict form (T2), the vector step
  f(|P_G + b|) >= f(|P_G|) + f'(|P_G|) b_r (T3), and equality only at b = 0 (T4). Exit 0, standard axioms; twin
  4 of 4 fail; `pay2_lean_audit.py` 11 of 11. Not certified: the integration step (radial gradient against a
  divergence-free field integrates to zero).
- Lead re-run from a copy: outputs identical apart from timing lines. Stage B's scripts re-run by the lead into
  `stage_B/`.

## What it changes

PAY1's caveat "a rule that set P differently outside the charge would change the ledger" is answered for any
rule that conserves the charge: there is no such rule with lower energy; the Gauss field is the minimum. PAY1's
frozen word (NO VERDICT) is not changed by this lane; its amended reading (ENDOTHERMIC BEYOND X_0) loses its
largest modelling caveat.

## What this lane cannot say

Whether the held charge is conserved; whether any conversion happens; non-spherical end states beyond small
perturbations of this one; anything about the integration step beyond the stated argument.

## Files

`FROZEN_CRITERIA.md`, `SEAL.md`; `pay2_field.py` with `.json`, `.out`, `run_*.txt`, and the `_MUTATE_M1/M2`
outputs; `stage_B/` (the twin's `blind.py`, `lin_conv.py`, `e2.py`, `REPORT.md`, re-run outputs); `PAY2.lean`,
`PAY2_MUTATE.lean`, `PAY2_AXIOMS.lean`, `compile*.txt`, `pay2_lean_build.py`, `pay2_lean_audit.py`.
