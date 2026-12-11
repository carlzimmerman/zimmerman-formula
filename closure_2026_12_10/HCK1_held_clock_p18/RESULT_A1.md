# HCK1 A1 RESULT: COMPLETION EXISTS (graded) in class S (the mirror clock); NO-GO IN CLASS Z and P(A); SPINE2's identity verified only in its own convention

2026-12-11. Criteria `FROZEN_CRITERIA_A1.md` (local bb3567b7a0, committed alone first). Carl's decision (2026-12-11):
keep pushing; data decide; Lean certifies. Information only: adopts nothing, changes no gate word, applies no spine
patch. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: every word below is the same on both.

## Words

| item | word |
|---|---|
| V1 SPINE2's identity (lower-index current, Minkowski) | **VERIFIED**, up to SPINE2's overall factor 1/2: T_mn v^n = -J_m (v.v) |
| SPINE2's claim "any action-level current carries stress-energy" | **CONVENTION-DEPENDENT**. V3: an upper-index current has T = eta (J.v), so it is zero with J != 0 whenever J.v = 0. V4: a current density has T = 0 identically. V5: on P18's own held state, v = d chi = 0, V1's stress is zero for every J, so SPINE2's hypothesis v != 0 fails exactly there |
| Class Z: any holder with zero stress, Einstein gravity, conserved matter, the K(Q) Noether identity | **NO-GO IN CLASS Z** (Lean `N1_no_go`, `N2_no_go_D1`). It does not depend on the holder having an action, being local, or having any particular derivative order |
| Class P(A): the holder is action (A)'s own P-sector | **NO-GO IN CLASS P(A)**. Screened (P = 0): zero stress and zero force, so it lies in Z. Unscreened (P != 0): the held clock carries the a0 boost (BHS1 A1), whose a0/2 tail fails Mars by 34,000 / 41,000 times (carried from BOUNDS.md) |
| Class S: a holder with stress, from a local, diffeomorphism-invariant action, first order, no background field | **COMPLETION EXISTS (graded)**: the mirror clock M |
| M graded, canonical and alt | Mars 0.173 of the bound (only P14's hedgehog; M adds 0): **PASSES**. Cassini gamma - 1 = 0: **PASSES**. Binary pulsars alpha-hat1 = alpha-hat2 = 0: **PASSES**. G1 Q2 1.9e-34 against 5.2e-27 (carried; M adds 0): **PASSES** |
| **Overall** (frozen rule) | **COMPLETION EXISTS (graded)**. The P18 text itself is in class Z and so falls under NO-GO IN CLASS Z |

## The no-go (why the stress is unavoidable)

The metric equation is Einstein's, so the contracted Bianchi identity makes the total source divergence-free (Z1).
Matter is conserved on its own shell (Z2). Action (A)'s K(Q) term is diffeomorphism-invariant, so off the clock's
shell div T^Q = -E_tau d tau (Z3). If the holder has zero stress (Z4), then E_tau d tau = 0, so E_tau = 0. In words,
the clock obeys its own free equation and is not held.

D1 gives E_tau = 2 k m_K2 v_z A_h00 on the held configuration. So no zero-stress holder holds the clock against a
moving source at mu_K != 0 (N2). This is stronger than SPINE2's route: it needs no action for the holder and no
convention for a current. It also covers SPINE2's own counterexamples: V3, V4 and V5 are zero-stress couplings that
do exert a force on the clock, and Z1 forbids each of them.

## The completion

In the screened region, add the following to action (A):

    - sqrt(-g) mu_K^2 (Q' - 1)^2 / (2K) + sqrt(-g) lambda (tau - tau')

Here tau' is a second clock field and lambda a multiplier. On shell tau' = tau, and the two clock equations coincide
with lambda free. So the clock's equation is empty, and the held clock tau = t_c is an admitted solution. The
multiplier term has no stress on shell, and T^M = -T^Q, so the metric equation is Einstein's.

- **Sympy** (`hck1_a1.py`, 5 s, 69 MB). This is HCK1's D2 machinery with K1 re-run: GR, Foster-Jacobson, D1
  INCONSISTENT, D2 H UNIQUE with GR. For a moving source at symbolic m_K2:
  - clock held: UNIQUE, G_N/G = 1, gamma = 1, alpha1 = alpha2 = 0;
  - clock free: lambda undetermined, metric unique and GR, chi' = chi.
  - MUTATE (mirror with the wrong sign): the held case is INCONSISTENT, so the mutant bites.
- **Static 1PN.** T^Q + T^M = 0, so the equations are Einstein's. PNX1 D3's unique solution therefore applies (cited,
  not rerun): gamma = beta = 1, xi = 0, zeta2 = zeta3 = zeta4 = 0. These are form B's screened PN values (PNX1 S-fall).
- **Lean** `C1_mirror`: div(T^m + T^Q - T^Q) = 0 for any E, and div(-T^Q) = E d tau. The holder supplies exactly the
  force the hold needs.

M is P18H written as an action: completion H's sigma = -rho_Q is the linear part of T^M = -T^Q.

**What M costs** (information, not a word):
- In screened regions the K(Q) sector does not gravitate, and the clock there has no dynamics of its own. Any role of
  mu_K inside screened regions is switched off; outside them (cosmology, BBN, the forest) nothing changes.
- M needs a switch at the screen's boundary. It is not built here, and it inherits P14's boundary problem (S18 OPEN).
- The mirror term has the wrong sign. On shell the pair's quadratic action cancels, but health beyond that is NOT
  GRADED.

## Lean

- `HCK1_A1.lean`: 9 theorems; exit 0; axioms {propext, Classical.choice, Quot.sound} on all 9; 0 sorry; 2.96 GB peak
  RSS. The theorems: `lagr_linear`, `V1_contract`, `V2_no_stress_zero`, `V3_counterexample`,
  `V4_density_metric_free` (definitional), `V5_held_state`, `N1_no_go`, `N2_no_go_D1` and `C1_mirror`.
- **Scope.** The variation of g^mn J_m v_n is Lean (`lagr_linear`). The variation of sqrt(-g) is the standard
  identity, not Lean. The field equations are sympy.
- **MUTATE twin** `HCK1_A1_MUTATE.lean`: exit 1, one error per mutant:
  - M1: the contraction with +J (v.v);
  - M2: N1 without Z4;
  - M3: an upper-index current with zero stress forcing J = 0.

## Notes on SPINE2 (read as data)

- `dot4` is a Euclidean sum labelled "Minkowski", and `stress4` uses a Euclidean delta. The identity survives in
  Minkowski signature (V1), but `dot4_self_pos` does not transfer: what is needed is v.v != 0, which holds because
  d tau is timelike.
- Its `stress4` is the stress of a current held with a lower index. With the index raised (V3) or as a density (V4),
  the "current carries stress" conclusion fails.
- With v = d chi, the held state has v = 0 (V5), where the theorem's hypothesis fails.

SPINE2's conclusion for S12d still stands, by the stronger Bianchi route: a zero-stress current cannot make P18
consistent.

## Files

- `FROZEN_CRITERIA_A1.md`, `RESULT_A1.md`, `HCK1_A1_S12D_PATCH.md`
- `hck1_a1.py` (+ `.out`, `.json`; MUTATE `.out`, `.json`), `hck1_a1_grade.py` (+ `.out`, `.json`)
- `HCK1_A1.lean` (+ `hck1_a1_lean.out`), `HCK1_A1_MUTATE.lean` (+ `hck1_a1_mutate_lean.out`)
