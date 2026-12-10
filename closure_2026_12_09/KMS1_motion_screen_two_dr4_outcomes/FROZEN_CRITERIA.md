# KMS1 FROZEN CRITERIA: a MOTION screen (crossing time against the medium's relaxation time), graded under BOTH DR4 outcomes

> Committed ALONE, before any script of this lane, any run and any number of this lane. Changes after this commit go
> in an append-only `DEPARTURES.md`, each entry committed alone before it is used, saying which numbers had been seen.
>
> **Every output of this lane carries these lines:** information only; adopts nothing; changes no gate word (that is
> Carl's decision). kappa = 1/2 and 5.41 FITTED. a0 = c H0 / 5.79 on both footings (canonical 9.3603e-11, alt
> 1.1312e-10 m s^-2), never pooled. Form B, rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field
> component, never a particle. No network fetch of any kind.

Lane folder F = `closure_2026_12_09/KMS1_motion_screen_two_dr4_outcomes/`. Lane id checked free 2026-12-09
(`git log --oneline --all | grep KMS1`: none; `ls closure_2026_12_09`: none; the only mention in the repo is the
breakthrough-conditions sheet naming this lane as running).

## 0. Question, and what is on the record (not blind)

Carl's question (typed in chat, 2026-12-09): *"if DR4 lands Newtonian even after the Milky Way's external field is
accounted for, what screens two stars 20,000 AU apart but not a dwarf galaxy at the same acceleration?"* He then said
"Yes, open it" for a lane testing a MOTION screen on BOTH DR4 outcomes.

Read before writing, and NOT re-run here:
- **KFR1** (`closure_2026_12_04/KFR1_khronon_rest_frame_at_the_sun/RESULT.md`), L2: in the frame in which the clock is
  at rest at infinity, a source at omega != 0 has the unique decaying linear solution P = 0, J = 0, Newtonian Phi
  (any mu_K, s, K). E1: a stationary axisymmetric clock cannot co-rotate, so a star on a disc orbit moves through the
  Galaxy's standing clock at about its circular speed (the Sun: 229.8 km/s). Its PROPOSED frame convention (not
  adopted) is used here as the graded frame.
- **X15** (`rebuild_2026_10_22/X15_c1_preferred_frame/`): at beta = 0 a moving source does not carry its hedgehog;
  alpha1 = alpha2 = 0 for the khronon at PPN order; bounds scale as (369 / w)^2.
- **HHG1** (`closure_2026_12_08/HHG1_hedgehog_g2_g3_squeeze/`), A3: the MOVING reading gives Mars 0 and removes the DR4
  binaries' boost (gamma_v - 1 = 4.9e-8 / 5.7e-8 from the ambient wake, MVS1). A FAIL when G2 asks for a boost; under a
  Newtonian DR4 it is the prediction.
- **MVS1** (`closure_2026_12_04/MVS1_moving_sources_at_p9/`): the wake numbers above; P9 core with mu_K in the operator.
- **NOGO2** (`deepseek_push/AGENTS_2026_12_09/NOGO2/`): tide keys are ghosts in Q; a key outside its three classes is
  not excluded. A velocity key is outside them; its health is checked here (section 3, G8).
- **MUT1** (`closure_2026_12_09/MUT1_lagrangian_mutation_search/`): the card machine reused read-only (its
  `mut1_core.py`); its 11 / 4 / 2 member (field-switched erf length screen) is graded here beside, under both outcomes.
- **HFX1** (`closure_2026_12_09/HFX1_forced_fitted_constants/`, findings only): no fitted number is forced; this lane
  uses forced times only and counts anything else.
- **RAW2** (`closure_2026_12_09/RAW2_g2_raw_gaia/`): raw DR4 gamma-hat 1.068 +- 0.034 / 1.076 +- 0.033, about half the
  registered excess. Printed beside outcome N; never a grader here.

## 1. The motion-screened theory (frozen)

**Fields.** Form B as adopted: QUMOND law nu(y) = 1/2 + sqrt(1/4 + 1/y) carried by the khronon / aether field with
unit timelike clock u^mu = -N d^mu phi (KFR1 L1), the cold share 5.41 by rules 5 + 6, P9. The law's phantom charge for
a baryon distribution rho_b is Q_law[rho_b] = div[(nu(|g_N| / a0) - 1) g_N] / (4 pi G) (the QUMOND phantom).

**The new term (relaxation along the clock).** The phantom charge Q carried by the medium relaxes toward the law's
value in the clock's own time:

    tau u^mu d_mu Q + Q = Q_law[rho_b],        tau > 0 a forced scalar (section 2).

It is a covariant equation (u^mu d_mu is the derivative along the clock; tau a scalar), but it is first order in time
and DISSIPATIVE: it is not the Euler-Lagrange equation of a conservative action. It is written as a Rayleigh
dissipation function D = (1 / 2 tau) (Q - Q_law)^2 per unit clock time on the charge sector (equivalently the
retarded part of a Schwinger-Keldysh action). The energy it removes goes to a sink that this lane does not specify.

**Static and moving limits.** For a source moving at constant velocity v relative to the clock frame, in Fourier space
omega = k . v and Q(k) = Q_law(k) / (1 - i k . v tau).
- **Static, v = 0:** Q = Q_law exactly: the unscreened law (control K2).
- **tau -> infinity at v != 0:** Q -> 0: the record's MOVING branch (KFR1 L2, X15), Newtonian (control K1).
- **Finite tau:** the in-phase part (the part that adds to the radial pull) is Q_law / (1 + (k v tau)^2); the
  quadrature part is a dipolar lag (a drag along v). Mapped to position space with k = 1 / r (no 2 pi; a convention,
  its x 2 pi variant printed beside), the screen on the phantom at distance r from a body moving at v is

      S(r) = 1 / (1 + (L_v / r)^2),   L_v = v tau     (shape D-in, GRADED)
      |S|(r) = 1 / sqrt(1 + (L_v / r)^2)               (shape D-mod, the modulus, beside; an upper bound on |S|)

  S multiplies the body's phantom exactly as MUT1's screens do (radial and tangential forcing in CW1's Solver; the
  pair gamma in G2; Pal 4's max S in G6). The dimensionless ratio is r / (v tau) = (crossing time r / v) / tau.

**Members.**
- **R (replace):** S_motion alone; form B's L* = 25 pc step is REMOVED (one fewer fitted constant than form B).
- **P (product):** S_motion x form B's 25 pc step (form B's fitted constants kept).
- Each with one forced tau from section 2 (6 candidates): 12 graded members per footing.

## 2. Forced relaxation times (no fitted value; frozen list)

| id | tau | per body? | value for 1 Msun (canonical / alt) | note |
|---|---|---|---|---|
| TH | 1 / H0 = c / (5.79 a0) | no | 17.5 / 14.5 Gyr | Hubble time on the footing's a0 |
| TC | c / a0 | no | 101 / 84 Gyr | the a0 time |
| TL | r_M / c, r_M = sqrt(G M / a0) | yes, M^(1/2) | 0.126 / 0.115 yr | light crossing of the body's MOND radius |
| TD | r_M / v_M = (G M / a0^3)^(1/4) | yes, M^(1/4) | 1.13e5 / 0.98e5 yr | MOND dynamical time at r_M |
| TK0 | r / c_K, c_K = 0.834 / 0.895 km/s (mu_K = 0, KFR1 from MVS2) | size-free: S = 1 / (1 + (v / c_K)^2) | - | INHERITS the fitted L* through c_K; counted as "inherited", not new |
| TK9 | r / c_K, c_K = 4.9e-5 / 5.3e-5 km/s (P9) | same | - | inherits mu_K at P9 (adopted) |

M is the body's mass: 1 Msun for the Sun, the pair's total Mt for each wide binary, 3e4 Msun for Pal 4, the galaxy's
baryonic mass for galaxies. Any further constant a member needs is counted and printed; none is planned.

## 3. The frame and the velocities (frozen)

**Graded frame FG (KFR1's d1 and E1; its PROPOSED convention).** The medium's clock locally is the rest frame of the
host whose charge it carries: inside a slow system's R_3 the host's rest frame, NON-ROTATING (E1). A body inside a host
(a star, a planet's Sun, a wide binary, a globular cluster) moves through the host's clock at its velocity relative to
the host. A galaxy, isolated dwarf or cluster carries its own standing clock: v = 0 for its own collective phantom (a
statistically stationary mass distribution is a static source in its own frame).

| body | v relative to its medium (FG) | source |
|---|---|---|
| the Sun | 229.8 km/s | KFR1 / MVS1 FROZEN:36 |
| DR4 wide binaries | 229.8 km/s for every pair (graded); 180 and 280 km/s beside | KFR1 F-gal; HHG1 A3 (barycentres orbit with the disc) |
| Pal 4 | bracket 50 and 150 km/s, graded at BOTH ends, PASSES only if both pass | NOT ON RECORD: an approximate galactocentric bracket typed from the literature from memory (heliocentric RV about +72 km/s at about 109 kpc; proper motion small), labelled |
| SPARC galaxies, isolated dwarfs, HUDs, KiDS lenses | 0 (own standing clock) | rules 4 and 6 |
| the Milky Way as the source of G12 and G16 | 0 | rules 4 and 6 |
| cluster as a whole | 0; member galaxies 1000 km/s (information, section 5) | - |

**Information frame FC (the CMB frame).** The Sun at 369 km/s; every galaxy at 627 km/s (the Local Group's CMB
speed, one representative value). Graded beside for G1, G3, G2 and G10a only, never a word. **Information frame FL**
(a co-rotating clock, the Sun at its peculiar ~15-20 km/s): CONTRADICTED BY E1 (a standing clock cannot co-rotate);
printed for G2 only, as the velocity scan in section 6.

**The Sun's own screen.** In FG the Sun's phantom is screened by S(r) at L_v = 229.8 km/s x tau; this decides G1
(Cassini, Park) and G3 (planets) for every member.

## 4. The two DR4 outcome rows for G2 (frozen; graded separately, never pooled)

- **Outcome (B), DR4 at the registered boost (the record's 11-05 rows):** MUT1's G2 grader unchanged (registered
  reading R): DR4's seven bins chi2 <= 14.067 AND pooled gamma on TWR1's 4 PQ populations (S4) in Arm A's band
  (canonical 1.1614-1.1814, alt 1.1917-1.2267) AND on TWR1's 16 EXT populations in the band. Per pair
  gamma = 1 + S (gamma_PQ - 1), S at the pair's r3d and Mt.
- **Outcome (N), DR4 Newtonian after the Milky Way's external field:** the pooled gamma on S4 AND on EXT satisfies
  |gamma - 1| <= 2 sigma_b, sigma_b = 0.0629 canonical / 0.0572 alt (the record's estimator error, G15 row, DR4
  outcome map c0fc9548db). The seven bins are not used under (N) (no Newtonian bin data exist); S4 and EXT are fitted
  for every member whatever its bins chi2.
- RAW2's raw gamma-hat (1.068 / 1.076) printed beside (N), never a grader.

## 5. The card (per member, per footing, per outcome)

| row | grader for a motion member |
|---|---|
| G0 | G0a NOT GRADED (dissipative: not the EL equation of an action); G0b FAILS (share 5.41 imposed by rules). G0 = FAILS. |
| G1 | MUT1 `sun_grade` with S(r) at the Sun (FG); Q2 <= Park. Body key: no S' term (MUT1 D1). |
| G2 | section 4, (B) or (N). |
| G3 | MUT1 `sun_grade`: Earth, Mars, Saturn under their lines and the Newtonian-limit extra field <= 2.3e-5 at 1 AU. |
| G4 | PASSES, carried: the term acts on the scalar charge sector only; the tensor sector is form B's (V3W). |
| G5 | PASSES, carried (V3W's record; no anisotropic stress added). |
| G6 | MUT1 `pal4` with S at both ends of Pal 4's velocity bracket; PASSES iff max S <= 0.02 at r <= L*_95 at both. P members carry form B's step. |
| G7 | PASSES (fields only). |
| G8 | Computed, criterion B: H1 (no ghost) and H2 (no gradient instability): the term adds no kinetic and no gradient term; the Q-carrier kinetic matrix 2 I + S Hess W_Q is checked positive definite for S in [0, 1] with MUT1's `bkey_kinetic_ok`; S is checked in [0, 1]. H3 (bounded below): the relaxation symbol 1 - i omega tau has its root at omega = -i / tau, so the free charge mode decays as e^(-t / tau) for tau > 0 (checked symbolically). PASSES iff all hold. The unspecified energy sink is printed beside (not part of H1-H3). |
| G9 | Carried alpha1 = alpha2 = 0 at PPN order (X15, G9P1) AND the term's own frame dependence: alpha1_eff = (member's anomaly at Earth) / (g_N(1 AU) (w / c)^2) <= 4e-5 and alpha2_eff = (member's anomaly at the solar surface, S x the law's phantom) / (g_N(R_sun) (w / c)^2) <= 2e-9, w = 229.8 km/s (bounds typed from the literature from memory, labelled). |
| G10 | G10a: SPARC at v = 0 has S = 1 identically, so the class word at length 0 (JGS1's CW table, label "0"). G10c FAILS (ASG1's rule; RAW10 / BPL1). G10 = worst. FC beside: MUT1 `r99` for M 1e7-1e11 at v = 627 km/s, mapped to JGS1's label (information). |
| G11 | FAILS (record: rules carry no added outskirt charge; FBR1). Beside: the bound on the change from screened satellite phantoms (WEB1: the whole environment moves <= 0.003 dex) and its sign. |
| G12 | Graded on the Milky Way as the source (v = 0, length 0): PASSES by ASG1's rule (every screen length of the SOURCE <= 272.63 pc). Moving bodies' screens do not touch the Galaxy's own field. |
| G13 | FAILS (record, ZN4 / MUT2 erratum). Beside (computed): the change in cluster-outskirt lensing mass from member galaxies (v = 1000 km/s) losing their own phantom, upper bound f_* (nu(g_c / a0) - 1) / nu(g_c / a0) at 0.5-3 Mpc for a 1e15 Msun cluster, f_* = 0.15, and its sign. |
| G14 | PASSES, carried: CJ1's CMB pass is carried by the 5.41 share (a charge, not the phantom), and at recombination the clock falls with the bulk flow (KFR1 F1, v -> 0). Baryon-cold streaming (~30 km/s at z ~ 1000) printed beside as not graded. |
| G15 | NOT DECIDED (data label). |
| G16 | NOT DECIDED (Carl's decision 12-07n); the pulsars sit in the Galaxy's own field (v = 0 source). |

Tally = (PASSES, FAILS, NOT DECIDED, NOT GRADED). Carried rows are labelled "carried" on every card.

**Beside, information (no word):**
- **MW satellites:** Fornax, Sculptor, Draco, Carina, Leo I, Crater II with approximate M_b, r_h and galactocentric
  speed typed from the literature from memory (labelled); S at r_h for each tau, under both readings (moving through
  the Milky Way's clock, or carrying their own).
- **Prediction:** the onset velocity v* = r / tau below which a binary at separation r recovers the law's boost, and
  gamma - 1 = (gamma_law - 1) / (1 + (v / v*)^2) per pair, at r = 2, 10, 20 kAU, M = 1.5 Msun, per tau.
- **x 2 pi variant** of the k <-> 1 / r map, and the D-mod shape, for every member's G1 / G2 / G3 / G6.
- **The ratio L_v / L*:** whether v_c x tau for a 1 Msun body lands near form B's fitted 25 pc (the record's L* window
  21.68-25 pc); a coincidence among 6 candidates is look-elsewhere, never a derivation.

## 6. Words (frozen)

Per footing and per outcome (B, N), comparing the best member's tally with FORM B'S OWN TALLY UNDER THE SAME
OUTCOME (form B under (N) is graded by the same rule; its 25 pc step screens every DR4 pair):
- **BEATS FORM B:** some member has more PASSES and no more FAILS than form B.
- **TIES:** no member beats form B and some member has form B's exact tally (fitted-constant counts printed beside:
  an R member ties with one fewer).
- **NO MEMBER BEATS FORM B:** otherwise.

**Separate word, per footing (outcome N only): MOTION KEY EXPLAINS A NEWTONIAN DR4 WITHOUT BREAKING DWARFS** iff some
member has G2 (N) PASSES, G1, G3 and G6 PASS, G10a's word equal to form B's, and S = 1 at every isolated dwarf and
SPARC radius in FG. **EXPLAINS A NEWTONIAN DR4 BUT BREAKS {list}** if G2 (N) passes but one of the others fails for
every such member. **DOES NOT EXPLAIN A NEWTONIAN DR4** if no member passes G2 (N). The FC frame's G10a is printed
beside this word, never part of it.

## 7. Controls (frozen; a failed control makes every word NOT EVALUABLE)

- **K0:** form B's card reproduced through MUT1's `evaluate`: FRZ1's seventeen words (10 / 5 / 2 / 0) under (B); under
  (N) the same card with G2 graded by section 4.
- **K1:** HHG1's MOVING numbers read from the record (gamma_v - 1 = 4.9e-8 / 5.7e-8; Mars 0 at linear order) and the
  member's tau -> infinity limit: S <= 1e-12 at every DR4 pair and at Mars, so gamma - 1 from the phantom <= 1e-12,
  i.e. at or below the record's wake.
- **K2:** v = 0 gives S = 1 exactly at every point, and the Sun's Solver numbers equal the unscreened run (scr = None)
  to 1e-12 relative.
- **K3:** MUT1's grader self-checks (ASG1 slice, bins chi2 for TSS1 A4 = 8.186896 / 9.1168).
- **MUTATE (must bite):** (m1) every DR4 pair at v = 0: a member passing G2 (N) must FAIL it; (m2) a0 x 10 in the
  member's tau and law: printed, at least one of G1, G2, G3, G6 must move for some member. If neither bites, the words
  are NOT EVALUABLE.
- **Lean:** the per-member rows -> tallies -> words certified (`KMS1.lean`, exit 0) and a false twin
  (`KMS1_MUTATE.lean`, one tally changed) that must fail (exit 1).

## 8. By-hand guess (written before any code)

- **Outcome (N): TIES on both footings.** TH, TC and TD screen every DR4 pair at 229.8 km/s (L_v of order Mpc for TH /
  TC, about 25 pc for TD) and Pal 4 (TH, TC; TD may straddle at 50 km/s), and the Sun to zero at the planets, while
  every galaxy at v = 0 keeps the law. They read 11 / 4 / 2 / 0 like form B under (N), the R members with one fewer
  fitted constant. Nothing beats form B because G0, G10, G11, G13 fail for every member with rules.
- **Outcome (B): NO MEMBER BEATS FORM B.** Any tau that screens the pairs fails G2 (B). TL screens nothing at 0.1 pc
  (L_v of order 5 AU) and so in R breaks G3 and G6; in P it is form B.
- **Separate word: MOTION KEY EXPLAINS A NEWTONIAN DR4 WITHOUT BREAKING DWARFS** (TH / TC / TD in FG). In FC the
  galaxies move at 627 km/s and TH / TC / TD break G10a.
- **Disclosed:** the tau values in section 2 and v_c x TD(1 Msun) = 26.6 / 23.0 pc were computed with a one-line
  constants calculation before this file was written. No grader, harness or card was run.
- **Prediction:** for TH / TC the onset velocity v* = r / tau is of order mm/s at 0.1 pc: no Galactic binary recovers
  the boost. For TD it is of order 1 km/s at 0.1 pc and scales as r M^(-1/4): only pairs nearly at rest in the
  Galaxy's non-rotating frame would show it. I expect v_c x TD(1 Msun) to land near 25 pc, form B's L*.
- MW satellites under TD: partly screened at r_h if they move through the Milky Way's clock; TH / TC screen them
  fully (Newtonian dSphs): a cost, information only.
