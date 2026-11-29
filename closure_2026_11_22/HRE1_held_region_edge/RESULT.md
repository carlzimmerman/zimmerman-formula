# HRE1 RESULT: does a bounded static held region exist? (2026-11-22)

Scratch theory lane, untracked (commit freeze until Gaia DR4); nothing committed or pushed; nothing downloaded; no
existing file edited; PMX1 not touched. Criteria `FROZEN_CRITERIA.md`, sha256
e14e208b86b0691474dfe83998b85b89a4e7e224cbae186bb02bc017eea3263f, frozen 2026-11-23T03:36:53Z (UTC) after INVENTORY.md
and before any script or number. Not blind (disclosed). Amendment A0: two code fixes, no criterion changed. Cold dark
energy is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2,
never pooled; every word is the same on both footings.

## 1. Words

| question | word (canonical = alt) |
|---|---|
| **Lane** | **DOES NOT EXIST**: rule 5's truncated held halo is not a static solution of the action as written (reading O). A static edge needs negative charge (ALREADY CLOSED, MBS1 D2) or the law's own tail (not gathered) |
| E1 identity | **PROVED** (sympy residuals 0; Lean 8 theorems, exit 0; twin fails) |
| E2 existence (N_dust >= 0) | **DOES NOT EXIST** |
| E2, negative charge allowed | **EXISTS ONLY WITH NEGATIVE CHARGE** (ALREADY CLOSED, MBS1 D2 / CPF1 A2 / SWT1 T1) |
| E3 thick transition | **DOES NOT HELP (STATIC)**. The stream-fraction key is **CLOSED AS A COUNT KEY** (DSW1 C1D, NG-E); graded as a diagnostic only |
| E4 consequence | **DILEMMA STANDS** |
| MUTATE | MT1 BITES (exterior law-on: EXISTS (law tail)); MT2 BITES (tension sign flipped: T-S fails, 24 counterexamples); MT3 BITES (negative charge allowed: EXISTS); Lean twin fails on both theorems |
| Known answers | KA1 Pi_W = MDF1's (|Delta| 0); KA2 law tail to 1.5e-14; KA3 skin ODE vs gate formula to 6e-15; KA4 negative layer = -M_b to 2e-11. All PASS |

Hand estimates (before any script): E1 95 %, E2 85 %, E3 85 %, E4 90 %. Every word came out as estimated.

## 2. The theorem (E1, with E2's static lemma)

Setting: L_ACT2 with the adopted gamma_L term, Newtonian, any mu_K(x, t) >= 0. N_dust := N - div P = mu_K^2 h/K.

- **(a) Gauss.** If P = 0 on the boundary of a region, the polarization charge inside is zero (as SMF1 S0b).
- **(b) Gate.** Across a thin skin the gate takes G = W(P_X) + N sqrt(2W/m) + N^2/(2m) = (sqrt W(P_X) + N/sqrt(2m))^2.
  W(p) >= 0, with equality only at p = 0. So G = 0 only if P_X = 0 and N = 0, or if the skin charge is
  N = -sqrt(2 m W(P_X)), which is negative.
- **(c) Static slaving.** In a static region (v = 0), wherever gamma_L = 0 or div P < 0:
  K P = a0 g/(a0 + |g|), with g the LOCAL TOTAL field. mu_K does not appear. So static P vanishes only where g = 0.
- **(d) Edge.** An edge needs a shell where div P < 0 (Gauss: r^2 P must fall to 0). There gamma_L is off and (c)
  holds. Spherically, K N_dust r^2 (r^2+M)^2 = M'[(r^2+M)^2 - r^4] - 2 M^2 r. So div P <= 0 with M > 0 forces
  N_dust < 0 (Lean T1).

Statement: in the action as written, a static held region whose boundary has P = 0 needs negative non-polarization charge
in its edge shell. For the field to vanish there the total must be -M_b. With N_dust >= 0, the edge tension (b) and the
enclosed-charge condition (a) cannot both be removed while the interior stays on the law. The law needs P != 0 wherever
g != 0, and g != 0 at the edge.

## 3. E2: forces on the skin, per unit area, in units of the edge tension W(P_X) (outward +; balance needs +1)

| force | canonical | alt |
|---|---|---|
| F1 edge tension (inward) | -1 | -1 |
| F2 gravity on the skin's dust part (+Q_k column, ACT2 B2) | -2.03 to -2.11 | -2.03 to -2.10 |
| F3 the dust's own stress | 0 net: it is what carries W to the gate (m h_R^2/2 = W) | same |
| F4 streams crossing, coupled as reading (O) couples them (-N_s grad h over the skin) | 4.9e-6 to 2.3e-5 | 4.4e-6 to 2.1e-5 |
| F4' streams fully reflected (no such mechanism; bound only) | 44-107 | 40-96 |
| F5 conversion events | 0 at apocentre; bound with v_sw = v_f: 0.057-0.122 | 0.054-0.115 |
| F4 + F5 (the frozen line is 1) | max 0.12 | max 0.12 |
| F6 negative skin that zeroes the gate | -6.1 to -21.7 M_b (1.015-1.054 x Q_k) | -6.7 to -23.9 M_b (1.014-1.049 x Q_k) |
| Pi_W (MDF1's column ratio, KA1) | 0.439-0.481 | 0.444-0.483 |

- Nothing coupled supplies the outward push. Gravity on the skin pushes the wrong way and is twice the tension.
- Static shooting with N_dust >= 0 (42 starting values of h_R, mu r_M = 10 / 100 / 1000): the dust charge turns negative
  within 1.025 R_k in every cell. The distance scales as 1/mu, so at the real mu_out it is within a quarter wavelength,
  0.17 pc. The exterior is a Helmholtz (Jeans) oscillation. T-X: no static stiff exterior with N_dust >= 0 reaches
  infinity, because the potential grows as a logarithm.
- The skin is not even stationary (T-B: v^2/2 = -Int (g - W'(P)) dx < 0). Its flow lines fall inward from rest. They
  cross ACT2's 0.11 pc skin in 0.66-1.26 Myr (canonical) / 0.63-1.21 Myr (alt).
- Reflected streams would carry 40-107 times the needed momentum. But reading (O) has no reflector, and a reflecting
  skin is a wall (SWT1 / HE1, closed). With the record's own flow (CSD1: 1-7 % of the law's charge delivered) the bound
  falls about 15-100 fold.
- MT3 (negative charge allowed): a static layer 0.0002-0.002 r_M thick (at mu r_M = 100) carries exactly -M_b of dust.
  Outside it the galaxy has zero mass. That is the closed negative-layer escape in an extreme form.

## 4. E3: thick transition

- (c) has no mu_K. A static region's P is the law of the local total field for any mu_K profile, thin or thick, keyed on
  anything. So no width lets static P fall to 0 while g != 0, and T-S holds unchanged.
- The tension does not spread into a body force carried by held charge. A thick mu_K changes only N_dust, and the edge
  shell still needs it negative.
- In a non-static transition of width l, the charge inside it is out of balance. That charge is
  4e-7 to 4e-6 of Q_k for ACT2's skin, 1 % at 0.01 R_k, 10-11 % at 0.1 R_k and 51-54 % at 0.5 R_k.
- A transition keyed on the local fraction of streams that have crossed k times would be a stream-scale transition,
  much thicker than ACT2's 0.11 pc skin. It is closed as a count key: DSW1 C1D is unhealthy (a critical bubble) and fails
  NG-E (location).

## 5. E4: the dilemma, stated exactly

- **Field lines that continue past the charge.** In a static law-on region (mu_K = 0, N_dust = 0),
  M' = 2 M r/(2 r^2 + M) > 0 and div P > 0 (Lean T2). So "P != 0 outside with div P = 0" is impossible statically. Lines
  that continue carry the law's own tail charge.
  - That charge is X_law(R_k) = 5.8-21.4 M_b (canonical) / 6.4-23.6 M_b (alt).
  - It grows to 84-232 / 92-255 M_b at turnaround.
  - A law-on clock gathers <= 1.727 M_b (CPF1 T*).
- **Stiff dust outside.** The edge needs negative charge (closed).
- **So a static held region is either negative-layered (closed) or untruncated (not gathered).**
- The only remaining reading is non-static: the edge falls (section 3). The edge tension is then unreacted momentum
  non-conservation, MDF1's result, which fails BI1's B0 gate.

Implication for rule 5, exactly:
- Rule 5's truncated held halo is not a static solution of this action under these premises: reading (O), Newtonian,
  spherical, single-stream, N_dust >= 0.
- It can exist only as a non-equilibrium state, whose edge falls and whose edge force is not conserved.
- This lane does not grade rule 5 as a bookkeeping rule. It does not change any row graded with it, and it does not
  speak to a phase-mixed, multi-stream stationary halo. In such a halo, kinetic stress enters (c), and that is PMX1's
  question.

## 6. Limits and caveats

- Newtonian; spherical for T-S, T-X and the numbers; point-mass baryons. Gravity is neglected across the thin skin in
  (b), as in MDF1.
- The shooting uses mu r_M scaled down to 10-1000. The real mu_out is covered by the 1/mu scaling and by T-X.
- The stream density is the reference layout's mean density inside R_k, an upper bound. v_max is taken on the law's
  field.
- (c) assumes single-stream static (v = 0). Multi-stream kinetic pressure is outside the premise.
- Compute: sympy ~1 s; numbers 6 s; check 3 s; Lean 30 s; memory < 0.1 GB. A re-run of the numbers is identical
  (timing aside).

Files: INVENTORY.md, FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, hre1_derive.py/.out/.json (+ _MUTATE),
hre1_numbers.py/.out/.json, hre1_check.py/.out/.json, HRE1.lean, HRE1_MUTATE.lean, compile.txt, compile_MUTATE.txt,
run_commands.txt.

Adopts nothing. Nothing committed. The data are not said to favour the framework over LCDM. kappa = 1/2 FITTED; not
theory closed.
