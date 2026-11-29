# Formal statement: the delivery mechanism of form B (candidate, 2026-11-23)

Scratch, untracked, not deposited. Cold dark energy is a gravitating field component, never a particle. Footings canonical
a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Scope: Newtonian order, spherical symmetry, the record's shell infall (STP1 A3 harness lineage) with RRG1's reference supply.

## 1. Setting and notation

Units G = a0 = M_b = 1 (so r_M = sqrt(G M_b / a0) = 1, v_f = (G M_b a0)^(1/4) = 1).
- Baryons: Plummer, y(r) = g_N/a0 = M_b(r)/r^2.
- Cold charge in two states: falling ("dust", s_d = S_d(<r)/r^2) and standing ("held", s_h = S_h(<r)/r^2).
- Held energy (adopted action, Newtonian reduction): E_W = Int r^2 w(s_h) dr, w(s) = -s - ln(1 - s).
- Static balance of held charge: w'(s_h) = y + s_h + s_d (total field in a0 units).
- The law: with s_d = 0 the unique static root is s^2 + s y - y = 0, Q_law(r) = r^2 s_law(y).

## 2. Axioms of the mechanism

- **A1 (single-valued field).** At each point the cold field is in one state: no falling charge may occupy the held region.
- **A2 (inelastic conversion).** When falling charge joins the held state, its kinetic energy pays the conversion cost
  Delta E_W; no energy is created or removed by the gate.
- **A3 (pay or reflect).** A falling element converts only if its own kinetic energy covers its cost; otherwise it is
  reflected at the held boundary (energy-exact).

No new constant enters. A1 is forced (Proposition 1); A2-A3 are the minimal energy-exact boundary condition for A1.

## 3. Propositions

**Proposition 1 (coexistence lemma).** For any smooth local energy e(s_h, s_d, y) with e(s_h, 0, y) = w(s_h) and
e(0, s_d, y) = 0, requiring g_obs = y + s_h + s_d to equal the law on the baryons alone for all s_d forces e_hd = e_hh at
equilibrium, so the stiffness along the gravity-silent direction (delta s_h = -delta s_d) is k_rel = e_dd - e_hh.
Health (k_rel >= 0) then requires e_dd >= e_hh >= 1, i.e. charge sharing space with held charge must be as stiff as held
charge. At the held edge e_dd = 0, so det(Hessian) = -e_hd^2 < 0.
*Evidence:* sympy (SKA1 ska1_derive.out; SKA2 ska2_lemma.out). Unique law-exact term w(s_h + s_d) - w(s_d) has
det = -1/((1-s_d)^2 (1-s_h-s_d)^2). Searched without a pass: 99,938 local terms (SKA1), 858 velocity-coupled (SKV1),
83,846 wide stabilisers (SKA2).

**Proposition 2 (multi-stream failure).** Any caustic-count switch (k = 1, 2, 3; matter-DE equality switch; with Lambda)
leaves 0.5-2.8 M_b of falling charge inside R_k; the held charge then builds the law around baryons + dust (static
prediction matches the runs to ~10 % at 0.5-0.7 x_k) and the RAR is lifted +0.11 to +0.23 dex, against SLR1 H8
(extra mass <= 0.19-0.33 M_b). *Evidence:* SKE1 (frozen NOT FOUND, 0/60 families; D1, A2, A3, D2).

**Proposition 3 (energy match).** Inside the law layout w'(s) = g_tot, so converting unit charge at r costs
psi_A(r) = [Phi(R_e) - Phi(r)] + G S/R_e, while charge falling from rest at R_ta carries
KE(r) = [Phi(R_e) - Phi(r)] + G (M_b + S)(1/R_e - 1/R_ta). Hence
**KE - psi_A = G M_b / R_e - G (M_b + S) / R_ta ~ -v_f^2 R_e/R_ta, independent of r.**
*Evidence:* exact-w quadrature (ICF1 icf1_energy_check.out): -0.47..-0.49 (R_ta = 2 R_e), -0.21..-0.24 (4 R_e),
-0.06..-0.09 (10 R_e) for R_e = 15, 30, 60.

**Corollary 3a (no sink).** Under A2 the record's "needs a sink" disappears: it arose from adding the held energy on top
of the kinetic energy and then dissipating, and drag freezes converted charge at the front (FRW1 diagnosis: 325 shells
within 0.5 r_M, net push +5 % of gravity).

**Corollary 3b (energy-set edge).** Under A3 the held layout ends where KE = psi_A:
**R_ta / R_e = 1 + Q_law(R_e)/M_b**, i.e. x_e (1 + h(x_e)) = R_ta/r_M, roughly R_e ~ sqrt(r_M R_ta).
Inside R_e: the law. Outside: the falling state (a cold envelope). Median R_e ~ 55 kpc for the KiDS host-free lenses.

## 4. Results

| test | lane | result |
|---|---|---|
| Halo forms under A1+A2, no sink | ICF1 | stops (f_osc 0.005-0.018), on the law (layout 0.014-0.09 dex); 6/10 cells S,H,L (10/10 with drag 0.1); fails G-PAY only (0.23-0.97 v_f^2/q, the run converts all supply) |
| A1+A2+A3 (energy closed) | PRF1 | **RUNNING** |
| Multi-stream twin under A2 | ICF1 apoE | fails every cell (as Prop. 1-2 require) |
| Epoch rows for the energy edge | EEK1 | forest H7 MET (0.58 / 0.56 <= 0.72); H8rc narrow miss (0.367 / 0.351 vs 0.391); H9 fails (0.34 vs 1.0; line rests on a junction JNC1 excludes) |
| KiDS lensing, host-free, bins 1-14 | MLE1 | late types FIT (A 0.93 +- 0.15 / 0.89 +- 0.14); early types HIGH (1.18 +- 0.04 / 1.14 +- 0.04); frozen word NOT BOTH. Law alone: 1.27 / 1.77; LCDM halos: 0.67 / 0.93. Early types fit with envelopes +0.15 dex heavier (post hoc). K1 misses its 1e-3 line at 1.3e-3. |
| Fixed front without A3 | FTL1 | fills to the fold at every epoch (f 0.95-0.97): fails H7 |

## 5. What is not established

1. PRF1's word (A3 dynamics).
2. An action: A1-A3 are a boundary condition for a single-valued field, assumed; STP1's step theorem (no other field can
   pay an instantaneous step) does not cover payment by the element's own kinetic energy; to be checked.
3. The envelope's mass from the framework's own supply (MLE1 borrows LCDM stellar-to-halo relations); early-type excess.
4. SPARC galaxies whose data run past R_e (DTR1-style hand-over check).
5. H8rc at the lowest masses; H9 under an allowed junction.
6. Covariant form; beyond spherical, radial orbits.
7. Prior art: "law inside galaxies, ordinary cold halo outside, a transition radius" is structurally close to superfluid
   dark matter (Berezhiani & Khoury 2015). Here: a field with no particle; the transition fixed by energy conservation of the
   conversion (Cor. 3b), not condensation. Must be cited.

## 6. Files
SKE1, SKA1, SKV1, SKA2, FRW1 (paused), FTL1, ICF1, PRF1, EEK1, MLE1 under closure_2026_11_22/, each with FROZEN_CRITERIA.md,
FROZEN_SHA256.txt, scripts, outputs and RESULT.md (PRF1 pending). Synthesis: SYN_mutation_engines_2026_11_22.md.
