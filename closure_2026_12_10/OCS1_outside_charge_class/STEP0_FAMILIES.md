# OCS1 step 0: which escapes from the conserved-charge no-go are already closed

2026-12-10. Read-only map of the committed record, written before any criterion, script or number. No fetch, no
computation. kappa = 1/2 and 5.41 FITTED. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m s^-2, never pooled.
Cold dark energy is a gravitating field component. **Information only. Adopts nothing. Changes no gate word.**

Scope, by Carl's decision (2026-12-10): step 0 stays short. Its only job is to map which escapes are closed. The lane then
builds one action from the record's own clues (`CLUES.md`). Published families appear in this file only where the record
already graded them.

## The no-go being escaped

ZBS2 (origin 87edf2428e) and ZBS3 step 0 (origin 68bdb12308). When the law enters through the clock's lapse
psi = Phi - xi_t - |grad xi|^2/2, the Poisson source is Lap Phi = K (rho_b + N), where N is the Noether charge of the
shift xi -> xi + c. Because d_t N + div J = 0, the halo has to be delivered. The flow delivers 1-7 %. Sourcing the
charge is closed: VCC1, R541A-E, R6CONV, MBS1 / CBK1 and DEX1. Transport is capped (TFD3 0.165).

## Escapes and their status

| escape | what it drops | record | status |
|---|---|---|---|
| E1: source the charge (break the shift) | d_t N + div J = 0 | ZBS3 step 0 rows 1-8 (VCC1 bdac874b1c, R541A ae86f8c505, R541B 35cfd71c0a, MBS1, DEX1, R6CONV) | CLOSED |
| E2: transport the charge faster | flow-limited J | TFD3 (cap 0.165), G0B_DERIVE2 N1-N3 | CLOSED |
| E3: law off the clock, onto an independent frame u (the law's Legendre term P.a with a = a[u]) | the phantom is no longer in N | FLH1 (`closure_2026_11_28/FLH1_field_law_cold_part_not_gathering/RESULT.md`, origin 444884c68c) L2/L3: the clock current is pure dust and the phantom still gravitates. **L4: the frame equation is linear and homogeneous in P, so P = 0 on FRW stays 0. The law never switches on.** C_u+ (aether c1..c3 terms as a source, new constants): **not computed** | CLOSED as written; C_u+ open, needs new constants |
| E4: polarisation of a medium, rho_ph = -div P, zero net charge (Carl's seed) | supply | QX29 (`closure_2026_11_06/QX29_dipolar_medium/README.md`, origin ff71610edf): static AQUAL W derived, rule A (weak clustering, assumed) passes SPARC / KiDS / dSph; fails Cassini (MW-field quadrupole), X-COP +0.47, ellipticals, groups; G6 growth CONDITIONAL. No record checks where the compensating charge sits, whether the polarisation can be the share beyond R_3, or whether P aligns dynamically | **PARTLY GRADED.** The three open questions are taken up in OCS1 |
| E5: field part beside the charge (D-b / D-c), or the law from an AQUAL field with dust beside (D-a) | counted once | DEC1 (`closure_2026_11_23/DEC1_decouple_phantom_from_charge/RESULT.md`, origin 26010ee0f2). Wall 1, photons: a field part that is not the charge either lenses or keeps c_T = c, never both. Wall 2: counting once needs the own-density key, which is closed (MBS1 R1/R8). Wall 3: the edge | CLOSED |
| E6: halo and cosmic share as different objects (free law plus a separate cold share) | the halo is not the share | DEC1 D-a (SPARC worst bin 0.263 / 0.310 dex); FLH1 M0/M1/A1: a free phantom pulls the cold part in, to 0.66-1.11 of the demand against the lines 0.345 / 0.215. A constant Jeans mu has no window (SPARC <= 2.80 / 2.22 per Mpc, forest >= 17.0, BBN >= 8.89e6) | CLOSED at SPARC |
| E7: key the share or the law (own density, depth, environment, time) | a fixed key | MBS1 R1/R8; FLH1 M3; LAW1 / LAW2 rule 0 | CLOSED |
| E8: formation key (non-local, history) | local keys | NOGO2 (`deepseek_push/AGENTS_2026_12_09/NOGO2/REPORT.md`), TVS1: named as open for the screen. Not built for the share | OPEN (as a screen key only) |
| E9: vector sectors (AeST carrier A, TeVeS carrier D) | the scalar clock | VSG1 (origin 430e65b2db criteria): no member beats form B, none ties | CLOSED in grammar |
| E10: rival theories (superfluid DM, SIDM, MOG, emergent gravity, fuzzy DM) | everything | RVL1 (351d9815c5): none beats form B; G10c fails for all; G11a fails for all | GRADED |
| E11: action grammar / mutation / varying law | form | ASG1, MUT1, MUT2 (12/3/2), LAW1, LAW2, EGA1, AGE1, SOC1, KMS1, CHQ1, HFX1 | GRADED; none clears G0b |

## What is still open

- **E4 (polarisation).** Three questions are unchecked: where the compensating charge sits; whether it can be the cosmic
  share; whether P aligns from an action. E3 (FLH1 L4) and E6 (FLH1 A1) bear on the second and third questions, but they
  were stated for an independent frame u, not for each possible frame.
- **E3+ (a sourced independent frame).** Open, but it needs new constants.
- **E8 (formation key).** Open for screens.

OCS1 takes E4 to its end. It classifies every frame the law's Legendre term could use, then tests the clue-built action on
the frozen rows.
