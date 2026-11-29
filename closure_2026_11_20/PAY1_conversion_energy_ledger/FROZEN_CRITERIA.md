# PAY1 frozen criteria: the energy ledger of the dust-to-halo conversion

kappa = 1/2 FITTED; not theory closed. Adopts nothing. A theory ledger, not a data test: it grades no data row and
changes no label, scorecard word, count or row list. Untracked lane (commit freeze until Gaia DR4); nothing committed.
Cold dark energy is a gravitating field component, never a particle. Footings canonical / alt, never pooled.
Written 2026-11-20 by the lead, before any script of this lane exists.

Owner, 2026-11-20: "now figure out the dust to halo conversion".

**Not blind.** Seen by the lead before this file was written, from a private mpmath check that is not part of the
lane: E_W, the virial-reference difference and the vacuum fraction at X_s = 0.5, 1, 2, 3, 5.41, 20.96, 59.5 (the
difference changes sign between 2 and 3 and reads about +27.3 at 59.5), a root near 2.37 and a marginal root near
0.58. Stage B below is run by a second session that is given only the force law, none of these formulas or numbers.

## 0. The question

The closure note of 2026-11-20 leaves one item open: cold, self-gravitating dust must turn into the law's standing
halo as it settles. The record frames it as a transport and a settling problem (THEORY_ASSEMBLED section 4 item 3:
"It disposes of the infall energy, or carries it as heat"). This lane asks one thing the record has not computed:
**what does the conversion cost or release in energy, and who could pay?**

## 1. The model (frozen): form B's standing state written as forces

Spherical, Newtonian, one galaxy. Units: lengths in r_M = sqrt(G M_b / a0), masses in M_b, accelerations in a0,
energies in eps0 = G M_b^2 / r_M = M_b v_f^2 with v_f^2 = a0 r_M = sqrt(G M_b a0). In these units the ledger has no
footing: a0 enters only when a number is turned into SI.

- Baryons: a point mass M_b at the centre (bracket BR-b in section 4).
- Cold charge in two states. **Free**: ordinary collisionless dust; it feels the Newtonian field of everything.
  **Held** (the standing clock, rule 4 with rule 5's counting): at rest in equilibrium; it feels the Newtonian field
  of everything, plus a support acceleration A directed outward,

      A = g_h / (1 - g_h / a0),      g_h = G M_h(<r) / r^2   (the Newtonian field of the HELD charge alone),

  defined for g_h < a0. This is equation (E2) of action (A) at gamma_L = 0 with K P = g_h, that is with the
  polarization read as the Gauss field of the held charge (the charge counted once).
- Claim to be checked, not assumed (stage A check C1): static balance of the held charge, A = g_N + g_f + g_h, is
  the law with everything not held as its source: g = law(a0, g_N + g_f). With no free charge it is rule 4, and the
  equilibrium profile of a held charge X_s M_b is rule 5's capped halo, M_h(<r) = M_b X(x) for x <= x_t,
  x_t^2 = X_s (1 + X_s), X(x) = (sqrt(1 + 4 x^2) - 1) / 2 (EQ1 section 6).

This model is the lane's own writing of form B's static content. It is not an action and it has no equation for
the change of state. Nothing here says such a change occurs.

## 2. What is computed (frozen definitions)

For a held charge X_s (in M_b) in its equilibrium profile, with w(x) = g_h / a0 (= X(x) / x^2 inside x_t and
X_s / x^2 outside):

| symbol | definition (units eps0) |
|---|---|
| E_bh | Newtonian energy of the held charge in the baryons' field: - Int_0^{x_t} X'(x) / x dx |
| E_hhN | Newtonian self-energy the same mass would have as ordinary matter: - (1/2) Int_0^inf w^2 x^2 dx |
| E_W | energy of the support: Int_0^inf [ - w - ln(1 - w) ] x^2 dx, the action's W(K\|P\|) at K P = g_h |
| U_rep | E_W + E_hhN: what replaces the Newtonian self-energy for held charge |
| E_H | energy of the held state: E_bh + E_hhN + E_W |
| mu_H | dE_H / dX_s: the energy of the last unit of held charge |

The lane must first DERIVE, from the force law of section 1 alone, that the conserved energy of held shells is
kinetic + E_bh + U_rep (stage A check C2), and confirm it by integrating the shells' motion (known answer KA4).

Three comparisons, each a number per X_s:

- **D-fix, conversion at fixed positions.** The same charge at the same places, at rest, free against held:
  D_fix = E_H - (E_bh + E_hhN) = E_W.
- **D-vir, against the same profile as virialised dust (PRIMARY).** Ordinary collisionless matter with the same
  density profile around the same point mass, in virial equilibrium (2T + W = 0, W = E_bh + E_hhN):
  E_F = (E_bh + E_hhN) / 2, and D_vir = E_H - E_F.
- **D-ta, against dust at its turnaround (a bound, reported).** The cold charge X_s M_b with the cosmic share of
  baryons (total mass (1 + 1/5.41) X_s M_b) as a uniform sphere at rest at the largest radius from which it can have
  collapsed by the epoch t: R_ta = [(8 / pi^2) G M t_ta^2]^(1/3) at t_ta = t / 2 (Einstein-de Sitter spherical
  model); cold-sector energy - (3/5) G M_c M / R_ta. Evaluated at t = 13.8 Gyr and t = 2.6 Gyr for
  log M_b = 9.4, 10.45, 10.7, 10.9 on both footings. D_ta = E_H - E_ta is a LOWER bound on the payment for a
  history-free reason: any earlier turnaround binds the dust more.

Derived numbers:
- The slope D_vir / X_s at X_s = 100, 1000 (the payment per unit of held charge far out, in v_f^2).
- X_0: the root of D_vir(X_s) = 0. X_marg: the root of mu_H(X_s) = e_circ(X_s), where e_circ is the energy per unit
  mass of a free particle on a circular orbit at the edge x_t of the same profile.
- D_vir and D_fix at X_s = 1, 5.41 (the cosmic share), 20.96 (the law's halo at FLD1's fold radius for
  log M_b 10.45, quoted in hy4_preview_push/CRUX.md), 59.5 (form B's amount to 60 r_M).
- The vacuum: at kappa = 1/2 the action's own relation gives rho_DE c^2 = 4 a0^2 / G, so the dark energy inside the
  junction is E_vac = (16 pi / 3) x_t^3 eps0. Report f_vac = D_vir / E_vac, and the local ratio
  W / (rho_DE c^2) = [ - w - ln(1 - w) ] / (16 pi) at w = 0.1, 0.5, 0.9.
- Other payers, in SI, for the four masses on both footings, at X_s = 59.5 and 20.96: (a) the baryons' own binding,
  at most 0.294 G M_b^2 / R_d for an exponential disc, with R_d from r_M / R_d = 2 and 10 (bracket); (b) supernovae
  at full coupling, 1e44 J per 100 Msun of baryons (every baryon counted as stars, an upper bound; FROM MEMORY,
  PROVISIONAL); (c) the infall itself, which is D-vir and D-ta.
- Stage S (reported, no label): for the 175 SPARC galaxies as the record's rotation-curve lanes load them (PD1's
  loader, mass-to-light 0.5 at 3.6 micron, gas x 1.33), the count with last measured radius beyond x_t(X_0) r_M and
  beyond x_t(X_marg) r_M, per footing. This says how far the law is observed outside the amount that costs nothing.

## 3. Labels (frozen)

Per X_s, on D-vir: **RELEASES** if D_vir < - 0.01, **ABSORBS** if D_vir > + 0.01, **NEUTRAL** otherwise.
Lane words (decided on D-vir, the primary comparison, with the point-mass baryons):
- **ENDOTHERMIC BEYOND X_0** if D_vir has exactly one root X_0 on (0, 100], is negative below it and positive above
  it, and X_0 < 5.41. The word carries "FRAGILE (BR-b)" if a baryon bracket moves X_0 above 5.41 or makes D_vir at
  59.5 non-positive.
- **EXOTHERMIC** if D_vir <= 0 at 59.5.
- **MIXED** in any other case, with the sign pattern stated.
- **NO VERDICT** if a known answer fails, a mutation arm does not bite, or stage B disagrees with stage A by more
  than 1e-5 relative on any number both computed.
The history bound D-ta carries no label. For each mass, epoch and footing the lane reports the root X_ta of
D_ta = 0 (the largest held charge that even the latest possible turnaround could pay for) and D_ta at 59.5.
Payers: a payer is **SUFFICIENT** if it is at least D_vir at X_s = 59.5 for all four masses on both footings,
**SHORT (x n)** with the largest shortfall otherwise.

No word of this lane is a pass or a fail of the theory. ENDOTHERMIC means only that the conversion, as form B's
static content defines its end state, needs energy from outside the cold charge and the baryons.

## 4. Brackets

- BR-b, baryons not a point: a Plummer sphere of scale b = 0.3 r_M and b = 1 r_M for the baryons' potential in E_bh
  (the held profile kept as the point-mass law's; a statement about the well's depth only).
- BR-h, the history: D-ta's two epochs.
- BR-k, kappa: f_vac scales as kappa^2; reported at 1/2 only (kappa is fitted).

## 5. Known answers (all must pass before any number is read)

- KA1 closed forms: E_bh = - asinh(2 x_t); E_hhN = - [ x_t - asinh(2 x_t) / 2 ]; both against direct quadrature
  to 1e-12.
- KA2 small-charge limit: for X_s -> 0, E_W / |E_hhN| -> 1 and U_rep / X_s^2 stays finite.
- KA3 the chemical potential: mu_H = - 1 / x_t + X_s [ ln((x_t + a) / (x_t - a)) / (2 a) - 1 / x_t ], a = sqrt(X_s),
  against a centred finite difference of E_H to 1e-8.
- KA4 dynamics: N >= 200 held shells released from rest off equilibrium (each radius scaled by 1.2), no crossing,
  integrated for at least 10 radial periods of the outer shell with the force of section 1; kinetic + E_bh + U_rep
  conserved to 1e-6 relative; with the Newtonian self-energy in place of U_rep it is NOT conserved (this is the twin).
- KA5 equilibrium: the forces vanish on every shell of the capped profile to 1e-12 (relative to g_N).
- KA6 virial: for the same profile as ordinary matter on circular orbits, 2T + W = 0 to 1e-10.

## 6. Mutation arms (each must change a label or a root and be caught)

M1 the support with the wrong sign of the nonlinear term, A = g_h / (1 + g_h / a0). M2 the law's halo read as
ordinary self-gravitating matter (U_rep replaced by E_hhN). M3 the virial reference with T = |W| in place of
|W| / 2. M4 x_t^2 = X_s^2 in place of X_s (1 + X_s).

## 7. Stages and outputs

- Stage A (builder): `pay1_ledger.py` -> `pay1_ledger.json`, `pay1_ledger.out`; `pay1_dynamics.py` (KA4);
  `pay1_payers.py` (SI table, both footings: 9.3603e-11 and 1.1312e-10 m/s^2, G 6.6743e-11, Msun 1.98892e30,
  Mpc 3.0856775814913673e22 m); `pay1_sparc.py` (stage S); a MUTATE run of the ledger.
- Stage B (blind twin, a different session): derives the energy from the force law itself and computes D-fix, D-vir,
  X_0 and mu_H its own way; it does not read this folder's scripts or this section's closed forms.
- Lean: `PAY1.lean` for the algebra and calculus used (the equivalence of the support and the law, the self-force,
  the derivatives behind KA1 and KA3, positivity of the integrand of U_rep), with a mutation twin.
- The lead re-runs every script from a copy and compares stage A with stage B.

## 8. What this lane cannot say

It cannot say that a conversion happens, by what equation, or that the standing state is counted-once charge at all.
If the label is ENDOTHERMIC it names a requirement on any conversion; it does not supply the conversion.
