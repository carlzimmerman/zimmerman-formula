# OPR4 RESULT: the four missing proofs of the planets row that this lane took on are done in Lean; the row stays OPEN

Criteria `FROZEN_CRITERIA.md` (commit c281a266fa, committed alone before any proof). Information only: adopts nothing,
moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. No number here depends on a0, so no footing enters.

## In plain words

Row S12d says what action (A) implies for the planets beyond Newton. Several of its steps were computer algebra or were
read off, not proved. Now, inside the screen (where the field P is zero):

- The action with ordinary matter in it gives its field equations by a proof, on any smooth background. Ordinary matter
  was the missing term: the record's Lean version of (A) did not contain it.
- Where the clock falls freely and stays smooth, those equations are exactly Einstein's with ordinary matter as the only
  source. **Around a body a falling clock does not stay smooth: it focuses** (BHS1 A1, A2; the only regular static clock
  around a star is the held one). So this does not settle the planets by free fall alone.
- For matter at rest, the equations are worked out exactly and then order by order. They give gamma = 1, beta = 1 and
  the other static coefficients of Einstein's theory, and no others. These are three separate theorems, joined here in
  prose: the exact static equations from the action; their orders, with density and pressure left free; and the
  coefficients, with gamma = 1 put in from the first order. No single theorem runs from the action to gamma = beta = 1.
- If the clock is held still instead, the first-order equation gains a term mu_K^2 U. That term is now in the
  post-Newtonian equations at both orders. For a point mass it is not of the standard post-Newtonian form, so it cannot
  be hidden in gamma or beta. (The proof compares the two at all distances and uses distances of about pi/mu_K; it says
  nothing by itself about planetary distances.)

The row still cannot be called proved. A clock held against a moving Sun needs a postulate that is Carl's to accept or
not. Two smaller items also remain: the moving-matter coefficients are still computer algebra, and four literature
values are still cited.

## Item table

| Checklist item | Settled by | Scope | Still open |
|---|---|---|---|
| 1. covariant variation of (A) | `fluid_variation`, `field_equations_matter`, `field_equations_screened`, `A_zero_of_Q_one`, `screened_is_einstein` (with the record's `FEQ1.total_variation`, `HIL1.hilbert_variation`) | P = 0 sector, one chart, any smooth background; `screened_is_einstein` only where Q = 1 holds throughout; ordinary matter = a fluid whose energy is one function e(n) of its density, with prescribed current | nothing the row uses; P != 0, several charts, boundary terms and the fluid's own motion are not covered |
| 1, next step: static expansion (PNX1's sympy D3) | `ricci_static`, `held_clock`, `static_held_iff`, `static_fall_iff`, `pn_00`, `pn_ij`, `A2_is_pnx1`; joined in `action_static_held`, `action_static_fall`, `ppn_static_iff` | static metric diag(-e^(2n), e^(2z)), matter at rest, Lam = 0; `pn_00` leaves density and pressure free, `ppn_static_iff` puts gamma = 1 in | the moving-matter step (PNX1's D2: alpha1, alpha2) is **still sympy** |
| 2. radial variation, nonlinear in the field | `radial_first_variation`, `radial_stationary_iff`, `km3_stationary_iff` | any C^2 Lagrangian L(r, psi, psi'), values in any normed space | nothing |
| 3. linear static system | `dens3_ibp`, `dens3_quadratic`, `quad3_stationary_iff`, `quad3_plane_wave` | static, three dimensions | nothing |
| 4. zeta1, alpha3, Nordtvedt, Mercury | not attempted | | **cited from the literature**, as before |
| 5. clock held against a moving source | no proof; see below | | **needs a postulate** (Carl's decision) |
| 6. held clock's mu_K^2 term | `static_held_iff`, `pn_00`, `held_superpotential`, `held_point_expansion`, `held_not_ppn` | static sources, P held at zero | nothing for sources at rest |
| `DRV1.coeff2_zero` | `coeff2_zero_iff`, `ansatz_order2_iff`, `ansatz_meets_repaired_not_old` | | repaired, and the old lemma is not needed |

## The equations, for reference

K = 4 pi G, Q = e^(-n), n = -eps U + eps^2 N, z = eps gamma U + eps^2 Z.

- Exact, clock held: lap n + grad n . grad(n + z) = e^(2z) [ K (rho + 3p) + mu_K^2 (Q - 1)(2Q - 1) ].
- First order: lap U + mu_K^2 U = -K r. The off-diagonal spatial equation gives (gamma - 1) d_i d_j U = 0.
- Second order: lap N + mu_K^2 N + (1 - gamma)|grad U|^2 = K (r Pi + 3q + 2 gamma U r) + mu_K^2 (5/2 + 2 gamma) U^2.
- Any source: with lap U_N = -K r and lap Y = 2 U_N, U_N - mu_K^2 Y/2 solves the first-order equation up to
  -mu_K^4 Y/2.
- Point mass: that M cos(mu r)/r solves the first-order equation outside the mass is checked by hand, not in Lean. It differs from M/r - mu^2 M r/2 by at most (5/96) M mu^4 r^3 when mu r <= 1.

## `coeff2_zero`

The old lemma assumed the equation holds exactly for all small e. On the row's own trial solution that is false: the e^3
term is m^3 (alpha - 2)^2/(2 r^3), not zero. The repaired hypothesis asks only that the equation hold to order e^2. The
trial solution meets it exactly when b = 0 and d = (alpha - 2)/8, which is beta = 1. NVA1 found the flaw first
(`degenerate_coeff2_zero_on_ansatz`). No result of the record rests on the old lemma; only NVA1's audit calls it.

## Item 5: what P18M still needs

**First, whether it is needed at all.** Where the clock falls freely and stays smooth (Q = 1), `screened_is_einstein`
shows that (A) alone gives Einstein's equations, every field varied, moving sources included. But around a body the
falling clock focuses, so item 5 does not close by free fall alone: something must be said about what happens where the
stream meets itself. P18M is one answer, for a clock held in the cosmic frame. (A) does not say which happens (BHS1 A2).

**What P18M assumes.** A second clock tau' and a mirror term, -sqrt(-g) mu_K^2 (Q' - 1)^2/(2K) + sqrt(-g) lambda
(tau - tau'), switched on inside the screen. The mirror's stress cancels the clock's, so the metric equation is
Einstein's. P14 (no P inside the screen) is assumed too: P = 0 is not a state of (A) by itself where the clock
accelerates. A holder without stress is excluded (HCK1 A1), so the cheaper version P18 is not available.

| Check | State on the record (HCK1 A1 to A5) |
|---|---|
| Data: Mars (0.173 of its bound), Cassini, pulsars | **met** |
| H2: no ghost, for P = 0 | **met** (finite-dimensional part in Lean, field level in sympy) |
| R1: strong coupling | **met** with P14 imposed |
| H1: a local rule for where the term is on | **not met** for the real Sun. A rule exists for an isolated mass; in the Galaxy it reads the Galaxy at the Sun's L* |
| H3: well-posed evolution | **not met**. Ill-posed outside the screen wherever Q < 1, and such states occur in the record's own galaxy exteriors. Well-posed where Q >= 1. A repair term exists but is a further assumption, and its junction is fragile |
| H4: stress of the boundary layer | **met** on the CTS1 branch; **undecided** with constant stiffness (the bound fails Mars 17.6 times over, the central estimate passes) |

**What would decide it.** One calculation: follow (A)'s clock in time around a body moving through the cosmic frame,
with the screen, and see whether it relaxes to free fall or stays held.

- If it falls freely and passes the focus in a way (A) itself fixes, item 5 closes without a postulate.
- If it stays held, P18M or a substitute is required, and H1 and H3 must then be met.

No Solar System observation can confirm P18M: inside the screen it predicts exactly what the free-falling clock
predicts. Planet ranging already limits a clock held without a mirror (mu_K <= 1.417e5 per Mpc, static reading, HCK1).

Adoption is Carl's decision. This page recommends nothing.

## Checks

- `build_opr4.py` (output `opr4_build.out`): **OPR4 BUILD OK**. All 8 lane files compile from source, exit 0, no sorry,
  admit, axiom or native_decide. All 181 theorems under `OPR4` (generated ones included) use only propext,
  Classical.choice and Quot.sound.
- **Not a full from-source build.** Of the 67 record files the lane reaches, 11 were compiled here (FEQ1's among them).
  The other 56 were taken compiled from earlier local builds. Their sources have the same SHA-256 as in FEQ1's
  from-source run, and each is older than its compiled file. A full build was started and stopped: at the machine's load
  it would have taken about seven hours. `python3 build_opr4.py <empty folder>` runs it.
- The 24 frozen statements are read from the committed criteria file and each is closed by the lane's theorem of the same
  name, so none was changed. `OPR4_Defs.lean` is the frozen text byte for byte.
- Witnesses (`OPR4_Witness.lean`): an expanding universe of dust that solves the equations; unit dust with a non-zero
  first variation; a non-constant static field with matter; a ball of constant density solving the 00 equation at both orders (it has no pressure, so it could
  not stay at rest at second order; with the balancing pressure q = b - (2 pi/3)|x|^2 the reader gets the same four
  values, by hand); a held-clock
  wave; Schwarzschild's field, stationary for the radial action; a field that is not; the row's own trial solution; a
  quadratic potential with constant density.
- Twins, all **proved false** in Lean (none is a compile failure): `twin_fluid_sign`, `twin_static_no_gradient`,
  `twin_gamma_two`, `twin_bracket`, the old hypothesis in `ansatz_meets_repaired_not_old`, `twin_cross_term`.
- The static curvature and the trace-reversed source were also checked once in sympy before the criteria.

## Weak points

1. **The moving part is not done.** alpha1 and alpha2 for a free-falling clock rest on PNX1's sympy expansion. This step
   is not on the A22 checklist, but by the spine's own rule for computer algebra it keeps the row open.
2. The fluid's motion is not varied. Its conservation law should follow from the equations but is not proved here.
3. The static metric is taken in the isotropic form with one spatial function. The Whitehead term is outside that form;
   PNX1 excludes it separately.
4. The second-order spatial equations are stated exactly (`static_held_iff`), but only their first-order off-diagonal
   part is expanded.
5. `action_static_fall` assumes a clock with Q = 1 exists on the static field. Around a star no regular static one does
   (BHS1 A1), so there it can hold only where the falling clock is smooth. The T2 witness meets the hypotheses and does
   not solve the equations.
6. M cos(mu r)/r is one solution for a point mass; sin(mu r)/r may be added, so the choice at large distance is an input.
7. The lane's author wrote both statements and proofs. An independent reader has since gone through the statements (see
   below), not through the proof scripts, the P18M table or the literature values, and made no fresh compile.
8. No sabotaged twin aims at `screened_is_einstein`, `pn_00` or `ppn_static_iff`.

**Read by the lead before this commit:** the build record (exit codes, 24 frozen statements matched, 181 theorems, standard axioms), the fluid's definitions, and the full statements of `field_equations_matter`, `field_equations_screened`, `screened_is_einstein` and `ppn_static_iff`. They say what this page says they say: with K = 4 pi G the source is 8 pi G T, and the equivalences run both ways. The other statements were not read in full by the lead.

**Read by an independent reader after the first commit (72683cfc09):** the statements are sound; none is false, empty, or true by unfolding, and OPEN is the right word. Five corrections of wording were asked for and are made above. The first is the one that matters: the earlier page said free fall would make P18M unnecessary, without saying that a falling clock focuses around a body. No theorem, number or word changed. The comments inside the Lean files were left as they were; where `ppn_static_iff` says "every static source" and the ball is called static, read "every source of the 00 equation".

## Departures

- Added after the criteria, corollaries only: `OPR4_Row.lean` (`action_static_held`, `action_static_fall`,
  `ppn_static_iff`). No frozen statement changed.

## Files

`OPR4_Defs`, `OPR4_Action` (T1), `OPR4_Static` (T2), `OPR4_PN` (T3), `OPR4_Radial` (T4, T5), `OPR4_Quad` (T6),
`OPR4_Witness`, `OPR4_Row` (all `.lean`); `build_opr4.py` with `opr4_build.out`, `opr4_axioms.out`, `opr4_anchors.out`;
`OPR4_SPINE_PATCH.md` (proposal, not applied).
