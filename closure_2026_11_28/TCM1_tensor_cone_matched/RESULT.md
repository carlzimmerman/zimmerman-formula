# TCM1 RESULT: door H9, a tensor cone matched to the photon cone (2026-11-28)

Scratch theory lane, untracked. Nothing added, committed, pushed or downloaded; no existing file edited. Criteria
`FROZEN_CRITERIA.md`, sha256 52361ab083bff9738c5accd60aaaeb00b8df29744398d723f09d4de0f3fdfd2d, frozen
2026-11-29T04:09:52Z (UTC), after INVENTORY.md and before any script or number. Not blind (disclosed). Two POST HOC notes
in AMENDMENTS.md (A1 reported only; A2 a reading note on Q4); no frozen word or line changed. Cold dark energy is a
gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.
kappa = 1/2 FITTED; not theory closed. CANDIDATE is never a result. Nothing here says the data favour the framework.

## 1. Words (canonical = alt in every row)

| question | word | in one line |
|---|---|---|
| **Lane** | **NO CONSTRUCT** | the cone can be matched exactly and the field part still lenses, but the key, the edge and the switch are untouched |
| Q1 construct | **CONSTRUCTED (CANDIDATE)** (M-c) | shear term with coefficient alpha = B/(A^2 - B): c_T = c_gamma is an identity on every background (sympy residual 0) |
| Q2 lensing | **CONSTRUCTED (CANDIDATE)** | lensing = dynamics = the law; slip 0.000 dex; PD1 P2 carried from DEC1's disformal branch (shift 2e-16) |
| Q3 tensor constraints | **NOT EVALUABLE** | relative delay 0 (numerically <= 6e-9 s), no Cherenkov; graviton decay into chi not computable (chi's kinetic term is not fixed); PPN with v3s's P sector at constant B not computed |
| Q4 closed key | **NO CONSTRUCT** | the match needs (L - N)_+ exactly as before (S6); it cannot avoid it, and puts the key's output into the graviton kinetic term too |
| Q5 C1 / C2 / KiDS | **NO CONSTRUCT** | C1 not met (edge demand 0.990-0.996 / 0.992-0.996 M_b unchanged); C2 moved from charge to the key; the law to 3 Mpc is delivered, and KRR1's raw ESD fails the law itself |
| Q6 count | (count) | 1 new field, 1 new action term, 1 closed-key switch function, 0 free functions besides it, 0 fitted constants |
| Known answers KA1-KA4 | PASS | KA1 3.5092e8 / 3.9160e8 s; KA2 3.5315e7 / 3.9166e7 s; KA3 0.9904-0.9941 / 0.9920-0.9951; KA4 SI quad to 1e-4 |
| MUTATE MT1 / MT2 / MT3 | BITE / BITE / BITE | alpha = 0 -> 3.5e8 / 3.9e8 s; alpha = B -> 329 / 414 s; A = 1 -> slip 0.299 dex |

Priors (frozen) against outcome: Q1 CANDIDATE 0.55, came out CANDIDATE; Q2 CANDIDATE 0.60, CANDIDATE; Q3 NOT EVALUABLE
0.50, NOT EVALUABLE; Q4 NO CONSTRUCT 0.85, NO CONSTRUCT; Q5 NO CONSTRUCT 0.85, NO CONSTRUCT; lane NO CONSTRUCT 0.85, NO
CONSTRUCT. Other estimates: M-a1 does not lens (0.85), hit; M-a2 no tail outside matter (0.9), hit (from published
results); M-b tuning only (0.85), hit; MT2 delay > 10 s (0.7), hit.

Said plainly: H9 can be dropped. A matched cone costs one engineered term and removes DEC1's 3.5e8 s delay exactly. But
dropping H9 only removes the GW170817 half of route C4. The other half of C4 (the counted-once key) and route C1 (the
edge) do not depend on any cone, and they stay exactly where DEC1 and NOGO1 left them.

## 2. The constructs (question 1)

All four were written down. The algebra is in `tcm1_derive.py` / `.out` (every lemma residual 0, 0.15 s).

- **M-a1: Einstein-Hilbert and matter both on g~ = A^2 g + B n n, khronon on g.**
  - c_T = c_gamma is an identity (S4a): gravitons and photons both see g~.
  - It does not lense. In 1-D Newtonian statics the matter-frame potential's equation is
    (1/4 pi G) Phi~'' = rho_b + P' (charge) with no A or B in it (S4b, S4c).
  - The field part only shifts what the khronon's P sees, Phi_g' = Phi~' - (ln A)' + B'/2 (S4d). So it is a frame change:
    lensing is the charge only. That is DEC1's conformal branch, 1.320-1.485 / 1.361-1.526 dex off KiDS.
  - Read: identity, no lensing.
- **M-a2: the scalar-tensor class that survived GW170817** (Horndeski with G4(phi) and G5 = 0; DHOST with the c_T = 1
  condition). PROVISIONAL, from memory: Creminelli and Vernizzi 2017; Ezquiaga and Zumalacarregui 2017; Baker et al.
  2017; Sakstein and Jain 2017, all PRL 119.
  - c_T = 1 is an identity within the class.
  - A conformal G4(phi) coupling does not lense (DEC1 T4).
  - The class's beyond-Horndeski residue changes lensing only inside matter. It is Vainshtein breaking proportional to
    M'' and M'/r (Dima and Vernizzi 2018, PRD 97, PROVISIONAL), with no 1/r tail outside the baryons.
  - That residue is in turn removed by graviton decay (Creminelli, Lewandowski, Tambalo, Vernizzi 2018, JCAP 12, 025:
    alpha_H must vanish to roughly 1e-10, PROVISIONAL).
  - Read: identity, no lensing tail. NO CONSTRUCT.
- **M-b: bigravity (g, f), matter on g, the field part carried by the massive mode.**
  - Matter and the massless mode share one metric only on proportional backgrounds (f = c^2 g). The field part is
    exactly what makes the galaxy background non-proportional, so the match is a tuning at one background.
  - Unscreened (linear), a massive spin-2 lenses at 3/4 of its dynamics (vDVZ). The slip is then 0.124 dex at the worst
    graded radius, on both footings, against the 0.05 line: FAIL.
  - With m_g = H0 the Vainshtein radius of the cells is 0.39-1.77 Mpc for the Einstein mass M_b(1+S), and 1.9-4.2 / 2.0-4.3
    Mpc for the field part to 3 Mpc. So the massive mode is screened over most of the radii it would have to carry.
  - Read: tuning only, slip FAIL or screened. NO CONSTRUCT.
- **M-c: Einstein-Hilbert on g + (M_Pl^2/2) alpha(chi) sigma_mn sigma^mn (shear of the khronon congruence), matter on
  g~ = A^2 g + B n n, alpha = B/(A^2 - B).**
  - S1: photon cone c_gamma^2 = 1 - B/A^2 for any lapse and spatial metric.
  - S2: tensor dispersion c_T^2 = 1/(1 + alpha).
  - S3: with alpha = B/(A^2 - B), c_T^2 - c_gamma^2 = 0 symbolically, and the GW effective metric is conformal to g~.
    So the cones coincide pointwise, including the Shapiro part.
  - S6b: a static khronon has K_ij = 0, so the new term does not touch statics. Lensing and dynamics are DEC1's
    disformal branch: the law.
  - Read: **identity, lenses**. It is the only construct that does both, so Q1 = CONSTRUCTED (CANDIDATE).
  - Honest qualifier: the identity holds because alpha is imposed as the function B/(A^2 - B). No symmetry protects the
    relation. M-a1 is the protected version, and it does not lense. MT2 shows the relation must hold to second order in
    B: alpha = B, wrong only at O(B^2), already gives 329-360 s (canonical) / 414-449 s (alt), against 10 s.

## 3. Numbers, both footings (`tcm1_numbers.out`; 0.6 s, 89 MB)

| quantity | canonical | alt | line / note |
|---|---|---|---|
| R-GW matched (M-c), host + Milky Way, field part to 3 Mpc | -4.4e-9 to -2.2e-9 s (float noise; symbolic 0) | -6.1e-9 to 2.3e-10 s | 10 s: PASS |
| max abs (1/c_gamma - 1/c_T) along the path, matched | 4.2e-22 | 8.5e-22 | 1e-15: PASS |
| unmatched (alpha = 0) = DEC1, min over k | 3.509e8 s | 3.916e8 s | FAIL (KA1, MT1) |
| alpha = B (MT2), k 2 / k 3 | 329 / 360 s | 414 / 449 s | FAIL |
| slip, M-c (TeVeS pair: ln A = -Phi_f, B = -4 Phi_f / c^2) | 0.000 dex | 0.000 dex | 0.05: PASS (S5: Phi~ = Psi~ = Phi_E + Phi_f) |
| slip, A = 1 (MT3) | 0.299 dex | 0.299 dex | FAIL (dynamics sees 2 Phi_f) |
| slip, M-b unscreened (vDVZ 3/4) | 0.124 dex | 0.124 dex | FAIL |
| supply S (24 cells) | 5.90-18.07 M_b | 5.91-18.06 M_b | |
| supplied radius R_s | 24-206 kpc | 22-188 kpc | |
| law density where the key switches, rho_L(x_s) | 2.7e-5 to 1.8e-4 Msun/pc^3 | 3.6e-5 to 2.3e-4 | A.R33 disc range 2.7e-4 to 1.1e-3; X-COP 7.4e-4 / 7.1e-4 |
| field part carried (not charge) to turnaround, X(x_ta) - S | 76.2-217.2 M_b | 84.6-240.3 M_b | |
| field part to 3 Mpc | 129-1538 M_b | 142-1693 M_b | |
| B(R_s) = alpha(R_s) (constant inside R_s, so it is the Milky Way and Solar System value) | 8.5e-7 to 5.9e-6 | 9.7e-7 to 6.8e-6 | |
| C1 edge: slaved-P charge demanded beyond x_s (fixed Einstein mass), 24 cells | 0.9901-0.9955 M_b | 0.9918-0.9963 M_b | 0 needed: NOT MET |
| same, self-consistent (the law's tail) | 76.2-217.2 M_b | 84.6-240.3 M_b | |

Per-cell values (log M_b 9.4 / 10.45 / 11.5, z 0 / 0.3, k 2 / 3) are in `tcm1_numbers.json` under `cells`. Example,
canonical z 0 k 2: S 18.07 / 13.71 / 9.03; R_s 36 / 92 / 206 kpc; field part to turnaround 213.7 / 141.0 / 94.2 M_b;
B(R_s) 8.5e-7 / 2.1e-6 / 4.9e-6; edge 0.9933 / 0.9910 / 0.9907 M_b. The alt row of the same cell: S 18.06 / 13.70 / 9.04;
field part 236.8 / 156.5 / 104.5; B 9.7e-7 / 2.4e-6 / 5.6e-6; edge 0.9944 / 0.9926 / 0.9923.

## 4. The questions in turn

**Q2 lensing survives.**
- With the TeVeS pair, matter-frame Phi~ = Psi~ = Phi_E + Phi_f (S5). The field part lenses and pulls equally, with no
  slip.
- Photons and gravitons carry the same Shapiro delay: the law's. It is common to both, so it is not observed.
- The static profile is DEC1's disformal one, so PD1 P2 passes in every cell (shift 2e-16; carried, since S6b shows the new
  term is absent in statics).
- The record has no explicit slip row (INVENTORY section 5). The line used is lensing = dynamics within 0.05 dex at 0.1,
  0.3, 1 and 3 Mpc.

**Q3 tensor constraints** (bounds from memory, PROVISIONAL, not re-read tonight).
- GW170817 and GRB 170817A: -3e-15 <= c_T/c - 1 <= +7e-16 (Abbott et al. 2017, ApJL 848, L13). Met identically:
  c_T/c_gamma - 1 = 0 pointwise.
- Gravitational Cherenkov: c - c_T below about 2e-15 c from cosmic rays (Moore and Nelson 2001, JHEP 09, 023). Met:
  matter moves inside the g~ cone, which is the graviton cone.
- Tensor normalisation: the effective Planck mass of tensors changes by about alpha/2 <= 3.4e-6 inside halos, and back to
  1 outside, so standard-siren distances are not affected at the 10 % level.
- Binary pulsars. Inside R_s, B and alpha are constant (<= 5.9e-6 / 6.8e-6), so the quadrupole normalisation moves at
  that order, against the double pulsar's 1.3e-4 (Kramer et al. 2021, PRX 11, PROVISIONAL).
- PPN, by a hand-derived constant-B field redefinition (not sympy): with the cones matched, the matter-frame khronometric
  theory has c13 = c14 = 0 and a lambda-type term of order B. For c13 = c14 = 0, PPN alpha1 = alpha2 = 0 (Blas, Pujolas,
  Sibiryakov 2011, PROVISIONAL), against |alpha2| < ~2e-9 (Shao et al. 2013, PROVISIONAL). Neither check includes v3s's
  P sector, so the PPN item is NOT EVALUABLE in full.
- Graviton decay into the field. alpha(chi) sigma^2 contains an h-h-chi vertex. If chi = B is normalised as a
  Newtonian-strength potential (B' = -4 g_f / c^2), the vertex is of gravitational strength. The rate of gamma -> gamma
  chi needs chi's own speed and kinetic sign, which no construct on the record fixes. NOT EVALUABLE.
  - The DHOST decay bound (Creminelli et al. 2018) concerns the operator alpha_H, which M-c does not contain.
- Word: NOT EVALUABLE (decay; full PPN). Nothing computed fails.

**Q4 the closed key.**
- Where it was closed, exactly. SLR1 REQUIREMENTS.md:54-62 lists "the sector's own density (A.C15-A.C22; A.R33: cold
  density cannot be the switch)". The computed failure is A.R33 (census_A.md:45; MC1 README.md:8): a single density
  cannot be the switch, because the cold density X-COP needs at 0.15 R500 (7.4e-4 / 7.1e-4 Msun/pc^3) lies inside the
  disc range (2.7e-4 to 1.1e-3), and the CMB needs dust at 43 Msun/pc^3.
- DEC1 files (L - N)_+ under this closed key (DEC1 RESULT.md:30-33). MBS1 D6 lists density among the closed switches
  (MBS1 RESULT.md:93).
- **Needs it.** S6: the keyless double count (F + N = L at N = 0 and N = L forces L = 0) involves no cone. alpha does not
  enter the static source. Matching cones cannot remove the key.
- **Makes it worse.** The key's output B now also sets the graviton kinetic coefficient alpha. It must be computed
  exactly: MT2 shows an O(B^2) error already costs 3e2 s.
- **A.R33 does not literally apply (A2, POST HOC).** The key is not a threshold. It switches at law densities of
  2.7e-5 to 1.8e-4 / 3.6e-5 to 2.3e-4 Msun/pc^3, below A.R33's whole range. So the record closes it by classification,
  not by a computed failure of this key.
- **What does bite** (carried unchanged into the matched construct):
  - a non-dynamical switch breaks stress conservation (DEC1 C2, residual -Theta' l), and a dynamical switch field is the
    closed switch class (HE1, DSW1);
  - L must be the held demand, zero where the clock falls. A1 (POST HOC): read from the baryon field alone, the key fires
    on the linear web in 11 / 12 points per footing (L / rho_b 5.2-51.7 / 5.7-56.8 against 5.41), against SLR1 H5. That
    gate is the unsolved joint (rule 6).
- No number of the closed key gets better with the match; none gets worse except the precision now demanded of B.

**Q5 routes and KiDS.**
- **C1 is not met.** Beyond x_s the khronon's P is still slaved to the Einstein-frame field. M-c's Einstein frame is g,
  sourced by rho_b + charge (as in S4b). So P still demands 0.9901-0.9955 / 0.9918-0.9963 M_b of charge beyond the supply
  in the 24 cells (KA3 reproduces DEC1's 0.9904-0.9941 / 0.9920-0.9951 at its cells). The HRE1 edge stays.
- **C2 is moved, not met.** The 76-217 / 85-240 M_b beyond supply to turnaround (129-1538 / 142-1693 to 3 Mpc) are carried
  as metric, not charge. The price is the closed-key switch of Q4, and C1's charge demand still stands beside it.
- **KiDS.** The construct delivers the law's profile to 3 Mpc. PD1 P2 (pointwise against the law) passes as DEC1's
  disformal branch did.
- Against the raw ESD (KRR1 RESULT.md:73-79), the law itself (form A) FAILS: data above the law by 0.14-0.24 (canonical)
  / 0.10-0.20 (alt) dex at 0.1-1 Mpc. With EMR1's masses it is still +0.09 / +0.10 / +0.15 (canonical, 200 kpc / 300 kpc /
  0.5-1 Mpc) and +0.06 / +0.11 (alt, 300 kpc / 0.5-1 Mpc). So delivering the law is not delivering KiDS.

**Q6 count.**
- New field: chi (= B; A is tied to it by ln A = B/4, from the TeVeS pair).
- New action terms: the matter-metric coupling A(chi), B(chi) (DEC1's); the shear term alpha(chi) sigma^2 (new here);
  chi's own kinetic term (needed, not specified on the record).
- New functions: the switch (L - N)_+, a closed key (DEC1's). A and B are fixed by lensing = dynamics = law. alpha is fixed
  as B/(A^2 - B). So there are 0 free functions besides the switch.
- Fitted constants: 0. The relation alpha = B/(A^2 - B) is imposed, not protected.

## 5. What is new against the record

1. The construct M-c and its identity: a shear term with alpha = B/(A^2 - B) puts the graviton cone on the disformal
   photon cone pointwise, and keeps the field part's lensing (S1-S3, S5, S6b). This closes DEC1 RESULT.md:100-101 "Not
   graded" and NOGO1 THEOREM.md:142-146 as a construction.
2. The protected match kills the lensing: Einstein-Hilbert on g~ (M-a1) gives lensing = rho_b + charge only (S4b-S4c). So
   "matched" and "lenses" are compatible only for the engineered term.
3. The match must hold to O(B^2): alpha = B costs 329-449 s (MT2).
4. Dropping H9 removes only the GW half of route C4 (THEOREM.md:75-83). The key half, and C1, are cone-independent (S6,
   KA3).
5. A.R33 (census_A.md:45) is a threshold failure that does not literally close (L - N)_+. This key switches at
   2.7e-5 to 2.3e-4 Msun/pc^3. Its working obstacles are DEC1 C2 and the held-demand gate (A1).
6. Bigravity (no lane on the record): a tuning only; vDVZ slip 0.124 dex; Vainshtein radius 0.39-1.77 Mpc.

## 6. Limits

- Newtonian, static, spherical, point-mass baryons. DEC1's supply S1 (CLA2 medians, clamped outside 9.4-10.45, so the
  11.5 cell uses the 10.45 D) and RRG1 rows.
- The GW path is DEC1's: radial, IGM 0.
- Identities are eikonal (leading derivative order). Corrections from chi's gradients go as (lambda_GW / 100 kpc)^2,
  about 1e-30 at 100 Hz.
- M-a2 and the published bounds are from memory (PROVISIONAL), with no web look-up. The constant-B PPN reading is
  hand-derived.
- chi's dynamics and health (kinetic sign, speed, well-posedness with a kinked source) are not constructed. Neither DEC1
  nor this lane has them.
- M-b slip uses the linear vDVZ factor. Inside the Vainshtein radius it is screened instead; neither reading delivers the
  field part.
- A1 uses one spherical geometry; it is a sign, not a graded row.
- Compute: sympy 0.15 s; numbers 0.6 s per run, 89 MB peak; post hoc 0.05 s. One process, nice 19. The re-run gives
  identical JSON apart from timing.

## Files

INVENTORY.md, FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, tcm1_derive.py -> tcm1_derive.out/.json
(MUTATE: tcm1_derive_MUTATE.out/.json), tcm1_numbers.py -> tcm1_numbers.out/.json (MUTATE: tcm1_numbers_MUTATE.out/.json),
tcm1_posthoc_A1.py -> .out/.json, time_numbers.txt, run_commands.txt.

Adopts nothing; any adoption is the owner's. Nothing committed. kappa = 1/2 FITTED; not theory closed.
