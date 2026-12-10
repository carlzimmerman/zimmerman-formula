**OCS1 verdict: CLUES CONTRADICT / CLUES CONTRADICT (canonical / alt). G0b-OUT FAILS / FAILS. The contradicting pair is C1 (the halo must not be a delivered conserved charge) x C3+C4 (counted once at SPARC with a cold share that is dust on the web). Pairs C (G11a) and B (G10c, carried) are printed beside.**

# OCS1 RESULT: building the theory from the record's own clues, outside the conserved-charge class

2026-12-10. Carl's decisions (2026-12-10): look outside the class; build our own theory; build it from the record's clues.
Files:
- step 0: `STEP0_FAMILIES.md`;
- clues: `CLUES.md` (origin 03a8795413);
- criteria: `FROZEN_CRITERIA.md`, committed alone before any script (origin 97dae4293c);
- departures: D1-D3 in `DEPARTURES.md`;
- code and outputs: `ocs1.py` -> `ocs1.out` / `ocs1.json`, and the `--mutate` run's `ocs1_MUTATE.*`;
- Lean: `OCS1.lean` exits 0; its twin `OCS1_MUTATE.lean` exits 1.

Sympy and stored numbers only; no fetch. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Cold dark energy is a
gravitating field component. Not blind (prior: CONTRADICT 75 %). **Information only. Adopts nothing. Changes no gate
word.**

## 1. The action the clues force

Thirteen clues are listed in `CLUES.md`. Together they force the action up to one open choice:
- GR's tensor sector (C2: c_T = c, lensing slip 0);
- a pressureless cold share, 5.41 x baryons (C4, FITTED);
- the law as a polarisation: -Pi.a[U] - S W(|Pi|), with W = (a0^2/K)[-y - ln(1-y)]. Sympy checks that this W reproduces
  g_N = g^2/(g + a0). Statically Lap Phi = K(rho_b + sigma - div Pi), so the phantom is -div Pi and its net charge is zero
  (C1);
- MUT2's body screen S and its chameleon (C5, both FIT);
- a baryonic source that is the total T (C7, WEP).

The open choice is the frame U whose acceleration the polarisation couples to.

## 2. Q1: every frame, classified (sympy, 1+1; the same on both footings)

| frame | where -div Pi sits | does the law switch on from FRW? | word |
|---|---|---|---|
| F1 clock (form B / MUT2) | inside the shift charge: X - N = 0 identically | yes (carried) | **IN CLASS** (the ZBS2 wall) |
| F2 the share's own potential flow | inside the share's number charge: X = -N_phi = sigma - P_x | **no**: the share's multiplier equation is Bernoulli B = 0, so a = d_x B = 0 and Pi = 0 | IN CLASS and EMPTY |
| F2' Pi carried by the share (Pi = sigma xi) | inside the number charge | **no**: after the xi equation, the sigma equation reduces to B = 0 exactly | IN CLASS and EMPTY |
| F3 an independent frame u (FLH1's C_u) | outside every charge (phi's charge is -sigma) | **no**: the frame equation is P_t + v P_x = 0, linear and homogeneous, so P = 0 on FRW stays 0 (FLH1 L4 reproduced) | OUTSIDE but EMPTY |
| F4 a fixed frame | outside | n/a | OUTSIDE but BIANCHI-BREAK (not a scalar; DEC1 S3) |

**No frame is both outside the class and able to switch the law on.**
- Where the polarisation couples to a frame with its own dynamics, two things happen. Either the frame's potential flow
  absorbs -div Pi into its number charge (F1, F2), and then the halo must be delivered. Or the frame is dust-like and
  geodesic, and then Pi = 0 persists (F2, F3).
- The only way out is a source for the frame's polarisation that does not vanish at P = 0. The K-plant member (F3 + lambda
  v s(x)) shows the routine reads such a member as OUTSIDE and non-empty. The record's version of that source is C_u+
  (aether c1..c3 terms, new constants, FLH1, not computed). No clue forces it.

**Carl's three questions about the polarisation seed:**
1. *Where does the compensating charge sit?* The phantom inside R is the flux of Pi through R. Its mean over any periodic
   volume is exactly 0 (sympy). So the negative charge sits wherever |Pi| falls off: between galaxies, along void walls,
   at the edges of the polarised regions.
2. *Can it be the cosmic share beyond R_3?* **No.** The mean of -div Pi is 0, so the polarisation carries no cosmic share.
   The share must be a separate component, sigma. That leads to section 3.
3. *Can P align with the baryonic field from an action, with health and c_T = c?* **Statically yes.** The Legendre-reduced
   F has F' = g^2/(K(g + a0)) > 0 and F'' = (g^2 + 2 a0 g)/(K(g + a0)^2) > 0, so the problem is elliptic, and the tensor
   sector is GR's. **Dynamically, from FRW, only in the clock frame**, where the phantom is the charge.

## 3. Q2: the clue-built action graded with Pi put in by hand (most generous)

The polarisation carries no share, so the cold share is a separate dust. The free law then pulls it in (FLH1 A1).

| row | canonical | alt | line |
|---|---|---|---|
| **G0b-OUT** | **FAILS** | **FAILS** | words |
| G10a with the share present (gathered / demand, worst cell in the most favourable reading, phase-mixed ramp) | 0.865 (range 0.674-0.865) | 0.850 (0.662-0.850) | 0.345 / 0.215: **FAILS** in 12 / 12 cells, every reading |
| constant Jeans window (keep the share out) | cap 2.80-21.46 /Mpc against forest 17.02 and BBN 8.89e6: **EMPTY** (0.78 dex below the forest) | cap 2.22-16.98: **EMPTY** (0.89 dex) | — |
| G10c | HUD -0.507, AGC -0.727: FAILS (static law unchanged) | -0.545, -0.765: FAILS | >= -0.10 |
| G11a | bare law 113.7; best additive layout 98.7: FAILS | 126.8; 95.1: FAILS | chi2 <= 73.7 |
| G13a | Z +0.52 (MUT2 chameleon, carried): PASSES | +0.38: PASSES | Z <= 2 |
| G14 | <rho_pol> = 0; share 5.41 FITTED: PASSES by construction | same | — |
| health | static elliptic PASSES; c_T = c PASSES; dynamic: the law never switches on outside F1 | same | — |
| G1, G2, G3, G4, G5, G7, G9 | carried from MUT2 (same S, same tensor sector): PASS | same | — |
| G10b, G10d, G12, G6 | NOT GRADED (they inherit the gathered share) | same | — |

Gates touched (CLOSURE_SHEET): G0, G1-G5, G7, G9, G10 (a, c), G11a, G13a, G14. The three open fails (G0b, G10c, G11a)
stay FAILS, and G10a turns into a fail. **On the letter this is worse than MUT2's 12/3/2.**

**LCDM beside (same rows, carried):**
- G0b: no law (the halo is a particle; the share is FITTED).
- G10a: -0.05 against form B's -0.003.
- G10c: FAILS LOW; AGC 114905 not allowed (LAW2).
- G11a: chi2 8954 (LAW2).
- G13a: PASSES FRAGILE (Z -1.09 / -1.30).
- G14, health and Cassini: PASS.

So LCDM also fails G10c and G11a. It escapes G0b only because it has no law to derive.

## 4. The contradicting pairs

- **Pair A (computed): C1 x C3+C4.** The no-go forbids the halo from being a delivered conserved charge. Every frame that
  lets the law switch on makes it one (F1), and every frame outside that class leaves the law off (F2, F3).
  - Even with the law put in by hand outside the class, the halo is not the share. The cold dust share is then pulled
    into galaxies to 0.66-0.87 of the demand against lines of 0.345 / 0.215.
  - No constant Jeans scale keeps the share out without breaking the forest and BBN lines: the window is empty by
    0.78 / 0.89 dex.
  - A switched key is closed on record: own density, depth, environment and time (MBS1, FLH1 M3, LAW2 rule 0).
  - **The record cannot meet "not a delivered charge", "cold dust share" and "counted once at SPARC" at the same time.**
- **Pair C (carried numbers): G11a x C8.** No non-negative layout scaled by M_b closes G11a (98.7 / 95.1 > 73.7).
  The best one breaks G13a (Z_out -225 / -210). Adding mass cannot fix G11a in the record's reading.
- **Pair B (carried words): G10c x C7.** The only variable that separates the HUDs at the measured radius is mass x
  stellar density (LAW2 rule 0). That is stars-only coupling, which has no action under WEP and action = reaction, and
  which fails the TDG hold-out (SOC1, -0.336 / -0.363).

What would break pair A:
- a polarisation source that no clue forces (C_u+, new constants);
- a formation key on the share (E8, open for screens only, and FIT);
- or reading 5.41 as free, so G0b asks only for the law (MUT2's second reading).

Each of these is a decision for Carl, not a derivation.

## 5. Controls

| control | result |
|---|---|
| K0: F1 = MUT2 / form B carrier reads IN CLASS, X - N = 0 identically (ZBS2 / FLH1 KJ reproduced) | PASS |
| K-plant (a): GR + share reads "no phantom" (X = sigma) | PASS |
| K-plant (b): F3 + lambda v s(x) reads OUTSIDE and non-empty | PASS |
| Noether identities EL + D_t N + D_x J = 0 for every shift field | PASS |
| K-num: FLH1 JSON matches its RESULT text (2.80 / 21.46, 2.22 / 16.98, 17.02, 8.89e6) | PASS |
| MUTATE: law off the clock in K0 flips F1 to OUTSIDE; G10a line 2.0 flips G10a to PASSES; the word flips to ONE ACTION FORCED | BITES (D2: emptiness is carried in the mutant) |
| Lean: `OCS1.lean` (class identities, emptiness skeletons, pair A and G11a inequalities) | exit 0 |
| Lean twin: `OCS1_MUTATE.lean` (claims the Jeans window open) | exit 1 |

Information only. Adopts nothing. Changes no gate word: G0b, G10c and G11a stay FAILS / FAILS until Carl's dated decision.


## ERRATUM 2026-12-10 (forward, append-only): the tilt sign of the C5 clock composite

Carl's decision (2026-12-10): `closure_2026_12_10/CARLS_DECISION_2026-12-10_ZBS2_TILT_SIGN_ERRATUM.md`. Nothing above is edited.

Row F1 of this lane carries ZBS2's result (X - N = 0); in ZBS2, the C5 composite is psi = -ln Q = Phi - xi_t + |grad xi|^2/2 (QX17's Q with tau = t + xi; FPC1 A6 Part A),
not Phi - xi_t - |grad xi|^2/2. The tilt term of ZBS2's own criteria, -(1/2) Pi |grad xi|^2, was folded into psi with
the wrong sign in `zbs2_q1.py` (line 67 and the 3+1 `psi3`). With the corrected composite the khronon charge moves with
v = -grad xi (the leaf normal), its conservation law reads d_t N + div(-grad xi N) = 0, and a positive charge falls into
wells (Jeans scale mu_K). With the slipped composite a positive charge would repel itself. Form B's own reductions
(FLH1, JSS1, SMF1: theta_t + theta_x^2/2 + Phi) already carry the correct sign, and every dust dispersion on the
record is the attractive one. Source: `closure_2026_12_10/FPC1_first_principles_chain/RESULT_A6.md`, `FPC1_A6.lean`
(`dust_euler`, `xi_conservation_covariant`, `jeans_iff_sq_plus`). No graded number found depends on the sign. Changes
no gate word; kappa = 1/2, 5.41 and L* stay FITTED.

What stands here: X - N = 0 is one of the identities that hold for either sign (FPC1 A6), so row F1's word is expected to be unchanged. Not re-run: this lane's script was not executed again with the corrected composite.
