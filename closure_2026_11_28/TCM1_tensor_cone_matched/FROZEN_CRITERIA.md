# TCM1 FROZEN CRITERIA: door H9, a tensor cone matched to the photon cone (2026-11-28)

Scratch theory lane, untracked. Written after INVENTORY.md and before any script or graded number. Nothing committed,
pushed or downloaded; no existing file edited; writes only inside this folder. CPU only, `nice -n 19 python3 -I -B`,
< 1 GB, a few minutes. Cold dark energy is a gravitating field component, never a particle. Footings canonical
a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, graded side by side, never averaged. kappa = 1/2 FITTED; not theory closed.
CANDIDATE is never a result. Adopts nothing.

Disclosure (not blind). Before freezing I read NEON handoff Part 1, NOGO1 THEOREM.md, DEC1 (RESULT, FROZEN_CRITERIA,
DEC1.lean, dec1_numbers.py and .out), FLH1 / OUT1 / CKC1 RESULT heads, SLR1 REQUIREMENTS.md, census_A rows R33 and
C15-C22, MC1 README line 8, MBS1 RESULT key rows, KRR1 RESULT, prep_2026/gw170817_check RESULT / VERIFY, and grep hits
listed in INVENTORY.md. By hand before writing: (i) if gravitons and matter share one metric g~ entirely (Einstein-Hilbert
on g~), the field part is a frame change and its lensing must then come from a Newtonian-order source in the g~ frame;
(ii) a cone can be matched without touching the Newtonian sector by a shear (K_ij K^ij) term with a field-dependent
coefficient; (iii) the counted-once key (DEC1 T3) is set before any cone is chosen, so cone matching cannot remove it.

## 1. Base (DEC1's, unchanged)

Newtonian static spherical cells; point-mass baryons; X_law(x) = (sqrt(1+4x^2)-1)/2, x = r/r_M, r_M = sqrt(G M_b/a0);
supply S = D X_law(x_k) with DEC1's S1 table (CLA2 medians, NDT1 Dsup, log-interpolated, clamped outside 9.4-10.45) and
RRG1 rows (read-only); x_s = sqrt(S^2+S); field part g_f = law - G M_b (1+S)/r^2 for r > R_s, 0 inside; B from
dB/dr = -4 g_f/c^2, B(R_void) = 0, R_void = 3 Mpc graded (1 Mpc reported). Matter metric g~ = A^2 g + B n n
(TeVeS-type pair: ln A = -Phi_f, B = -4 Phi_f / c^2 at first order, so lensing = dynamics = law). GW path: DEC1's
(host NGC 4993 1e11 Msun from 2 kpc out; Milky Way 6e10 Msun in to 8 kpc; radial; IGM 0).

Cells: log M_b 9.4 / 10.45 / 11.5, z 0 / 0.3, k 2 / 3, both footings (24 per footing family, 48 in all).

## 2. Constructs examined (question 1)

- **M-a1** Einstein-Hilbert and matter both on g~ = A^2 g + B n n; the khronon sector (v3s) on g.
- **M-a2** the scalar-tensor class that survived GW170817 by exact cancellation (Horndeski G4(phi), G5 = 0; DHOST with
  the c_T = 1 condition), matter on g. Graded from published results (PROVISIONAL), with the sympy check of item S5.
- **M-b** bigravity (g, f), matter on g, the field part sourced in the f sector (carried by the massive mode).
- **M-c** Einstein-Hilbert on g plus a shear term (M_Pl^2/2) alpha(chi) sigma_mn sigma^mn of the khronon congruence,
  matter on g~ = A^2 g + B n n, with alpha = B/(A^2 - B) imposed as a functional relation.

Algebra (sympy; every claimed lemma must have residual 0):
- S1 photon cone of g~ in the n frame: c_gamma^2 = 1 - B/A^2 (any lapse N, any spatial metric h).
- S2 tensor dispersion of L_T = (M^2/8) sqrt(h) N [(1+alpha) hdot^2/N^2 - (d h)^2]: c_T^2 = 1/(1+alpha).
- S3 M-c match: c_T^2 - c_gamma^2 = 0 for symbolic A, B (identity) when alpha = B/(A^2 - B); the GW effective metric is
  conformal to g~ (ratio lapse^2 / spatial scale equal).
- S4 M-a1: EH[g~] tensor speed equals g~'s light cone (identity); and the Newtonian-order Phi~ equation with the khronon
  on g has source rho_b + charge only (no B, A term), by 1-D variation.
- S5 slip of the TeVeS pair: Phi~ - Psi~ = 0 at first order; lensing potential (Phi~ + Psi~)/2 = Phi_E + Phi_f.
- S6 keyless double count is cone-independent: with any alpha, a field part F not depending on N gives F + N = L at
  N = 0 and N = L only if L = 0 (DEC1 T3 restated; the tensor term does not enter the static Poisson source).

Identity vs tuning: **identity** = c_T = c_gamma for all values of the fields on every background in the eikonal limit,
given the action as written; **tuning** = holds only at one background (e.g. proportional metrics in M-b, or a constant).

## 3. Questions, lines and words

Words: CONSTRUCTED (CANDIDATE) / NO CONSTRUCT (named killer) / NOT EVALUABLE (named missing computation).

- **Q1 construct.** CONSTRUCTED (CANDIDATE) if at least one construct has c_T = c_gamma as an identity (S3 or S4
  residual 0) AND its field part enters the photon lensing potential at Newtonian order. Else NO CONSTRUCT.
  Per construct the reading is reported: identity / tuning; lenses / does not.
- **Q2 lensing.** For the Q1 construct: CANDIDATE if (a) R-KiDS (PD1 P2 as DEC1: pointwise |log10 lensing / law| <= 0.05 on
  the 59 points) passes in every cell, carried from DEC1's disformal branch (shift 2e-16) if the static lensing profile
  is DEC1's disformal one, AND (b) slip: |log10(lensing mass / dynamical mass)| <= 0.05 dex at every graded radius
  (0.1, 0.3, 1, 3 Mpc) in every cell. The record has no explicit slip row (INVENTORY section 5); this is the line.
  M-b's slip reported with the linear vDVZ factor (lensing / dynamics = 3/4 for the massive mode's share).
- **Q3 tensor constraints.** Along DEC1's path: relative photon-graviton delay <= 10 s and |c_T/c_gamma - 1| <= 1e-15
  pointwise; Cherenkov: c_T >= c_gamma (matter subluminal on g~ cannot radiate); binary pulsars and Solar System: the
  construct inside R_s; graviton decay into the field: computed or NOT EVALUABLE. Word: NO CONSTRUCT if any computed item
  fails; NOT EVALUABLE if none fails and one is not computable; CANDIDATE if all pass. Published bounds quoted from
  memory, marked PROVISIONAL.
- **Q4 key.** NO CONSTRUCT if the matched construct still needs (L - N)_+ (S6) and the record's closure applies; the
  exact closing failure is quoted with file:line. Reported per cell: S, x_s, R_s, the law's phantom density at x_s
  (Msun/pc^3, against A.R33's disc range 2.7e-4 to 1.1e-3 and X-COP 7.4e-4 / 7.1e-4), the field part's mass to
  turnaround X(x_ta) - S, B(R_s) and alpha(R_s) to 3 Mpc. Statement: avoids / needs / makes worse, with the reason.
- **Q5 routes and KiDS.** C1 met only if the slaved-P charge demanded beyond x_s is 0 (else MOVES THE PROBLEM; DEC1 Wall 3
  numbers reproduced); C2 met if the demand beyond supply is carried by something other than charge without a closed key
  or created energy. KiDS: PD1 P2 (as Q2a) and KRR1's raw-ESD reading of the law (form A) quoted. Word NO CONSTRUCT if C1
  is not met.
- **Q6 count.** New fields, new functions (free vs fixed), new constants, plainly.
- **Lane word.** NO CONSTRUCT if any of Q1, Q2, Q4, Q5 is NO CONSTRUCT; else NOT EVALUABLE if any question is; else
  CONSTRUCTED (CANDIDATE).

## 4. Known answers (all must pass, else NO VERDICT for the item they feed)

- KA1 the unmatched disformal branch (alpha = 0) reproduces DEC1's R-GW: min over k at 3 Mpc 3.509e8 / 3.916e8 s within 1 %.
- KA2 DEC1's KA4 record setup: 3.53e7 / 3.92e7 s within 1 %.
- KA3 DEC1's C3 edge demand: 0.9904-0.9941 / 0.9920-0.9951 M_b (fixed Einstein mass) within 1e-4.
- KA4 SI independent check: B(R_s) of the Milky Way cell (k 2, 3 Mpc) by scipy quad with CODATA constants
  (G 6.67430e-11, Msun 1.98847e30, kpc 3.0856776e19) equals the main script's within 1 %.

## 5. MUTATE twins (separate output files; each must bite)

- MT1 alpha = 0 (unmatched): the matched delay 0 must return to KA1's 3.5e8 / 3.9e8 s (R-GW FAIL).
- MT2 alpha = B (A ignored): the residual c_T^2 - c_gamma^2 must be nonzero symbolically, and the delay is reported
  (prior: > 10 s, since the mismatch is O(B^2) over Mpc).
- MT3 A = 1 (B only): the slip row must FAIL (dynamics sees 2 g_f while lensing sees the law).

## 6. Priors (frozen before any number)

| item | CONSTRUCTED (CANDIDATE) | NO CONSTRUCT | NOT EVALUABLE |
|---|---|---|---|
| Q1 | 0.55 (M-c) | 0.40 | 0.05 |
| Q2 | 0.60 | 0.35 | 0.05 |
| Q3 | 0.35 | 0.15 | 0.50 (decay / health of chi) |
| Q4 | 0.05 | 0.85 | 0.10 |
| Q5 | 0.05 | 0.85 | 0.10 |
| Lane | 0.05 | 0.85 | 0.10 |

Other estimates: M-a1 does not lens (0.85); M-a2 no lensing tail outside matter (0.9); M-b a tuning only (0.85);
KA1-KA4 pass (0.9); MT2 delay > 10 s (0.7).
