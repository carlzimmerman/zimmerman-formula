# Theory swarm verdict, batch 3 (2026-12-09): the synthesis candidate, and two corrections

Six lanes finished: KAPPA_CLOSURE, KAPPA_HORIZON, SEF3, HALI2, NOGO2, SYNTH2. The parent
re-ran the main scripts and read the Lean logs. This note adopts nothing and changes no gate
word. Kappa = 1/2 and 5.41 remain FITTED. Footings never pooled.

## 1. Kappa: the last non-channel route is closed too

- **KAPPA_CLOSURE** (NO-GO). The channel-count/two-fluid/cold-polarization structure supplies
  `kappa = 1/(1+eps)`, `eps = 3Pbar/rho`. Every perfect fluid (dust, radiation, Lambda) has
  `eps = 0`, so it gives `kappa = 1`, excluded at 6.1 sigma (canonical) / 8.4 sigma (alt) by
  CFG493. `kappa = 1/2` needs `eps = 1` exactly: a **relativistic anisotropic stress**
  `|Pi| = rho_DE c^2 / 2` (c_B = 2). Two cold streams at 5.41:1 with du = 100 km/s give
  `eps = 1.5e-8`; `eps = 1` needs du = 1.95 c. The boundary-term route gives `kappa = 2 pi L/l`,
  so 1/2 needs `L = l/(4 pi)` — one free scale, a trade. Clue ledger: 32 rows, 15 determinate
  (re-derived in sympy), 7 odd-pi-weight, 6 pi-free (all identities, the target written in, or a
  Friedmann tautology). GF2's SIS ratio stays 1/2 and is not the law's kappa.
- **KAPPA_HORIZON** (0.461 forced). The de Sitter thermal scale `T_dS = hbar H_L/(2 pi k_B)` gives
  `a0 = cH_L/(2 pi)`, `kappa = sqrt(8 pi/3)/(2 pi) = 0.460659`, `kappa^2 = 2/(3 pi)` exactly,
  8.54 % below 1/2. The law's 1/2 needs `N = a0/(cH) = sqrt(3/(32 pi)) = 0.172747`; no rational
  count gives it. Its exact step is a Tangherlini/Schwarzschild coefficient at
  `R* = c/sqrt(G rho_DE) = 2.894 L_dS`, a black-hole horizon, absent (`R* sqrt(Lambda) = sqrt(8 pi)`;
  `A Lambda = 315.8 > 12 pi`). Census: surface gravity 2.894; `c^2/2L` 1.447; quarter equipartition
  0.724; Verlinde `1/6` on `H_L` 0.4824 (3.5 % below 1/2); P-T 0.4607; Tangherlini-at-R* 0.500.
  No committed line separates 0.461 from 1/2 (3 sigma needs 2.85 % against the 9.47 % BTFR
  mass-budget floor; 0.21 % H0 degeneracy). P-T is a scale identification, not a force derivation.

**Kappa stays FITTED.** The only coefficient-free number on record is 0.4607, not 1/2.

## 2. SYNTH2, the candidate, and the parent's two corrections

**The candidate.** One structural change: the cold dark-energy component is a two-channel U(1)
order parameter, and its gravitating energy density is the modulus of its charge, `rho_E = |q|`,
not `q`. This replaces form B's two objects (the 5.41 charge with a drawn layout, and the signed
MOND phantom) with one. Consequences computed in the lane:

- **G0b [K1]**: the charge is the modulus's own solution; the 1-7 % delivered fraction is a
  two-object artefact, so the fraction is 1 by construction. The first kill is the cold sector's
  sound speed at recombination against CJ1's CMB line (likelihood 3732.7558).
- **G2 [K2]**: a shift-symmetric phase key has a total-divergence S' term; the target is
  <= 0.343/0.255 x Park (2.25x/3.36x suppression). Background subtraction alone takes the binary
  pushes to -0.070, -0.063, -0.045, -0.026 g_N at 5/12/20/30 kAU. A compact-support edge removes
  the Sun's S' term; it has not been regraded against the DR4 bins (a debt, not a result).
- **G6**: fails as the price of G2. The Pal 4 notch needs a 0.02->0.98 transition inside 0.43 dex;
  the sharpest smooth sigmoid has `w = 0.1272 dex` and a transition span 0.4300 dex, exactly
  saturated, zero margin. (Width reading <0.2 dex = theatre; span reading >0.2 dex = not.)
- **G10c**: the 105-HUD median needs a coherent 15->33 deg face-on bias (+0.646 dex); AGC 114905's
  measured 31 +- 2 deg is 1.02 sigma away. This is a forecast, not a result: DATAAUDIT (batch 2)
  shows the one-sided bias touches only 36/105 and an edge-on SPARC sample reads +0.025/-0.012.
- **Tally**: the lane's report says 11 PASSES / 2 FAILS / 4 NOT DECIDED; its own script prints
  **11 PASSES / 4 FAILS / 2 NOT DECIDED** (G6, G10c, G11a, G13a fail; G15, G16 undecided).

**Parent correction 1 — the kappa step is not a derivation.** SYNTH2 sets `kappa = 1/N` with
`N = 2` from A1 (two channels) and says A1 is independently required by A2. But A2 makes the
equation of state **exactly dust** (`p = 0`), so `eps = 3p/rho = 0`, and the verified
KAPPA_CLOSURE/KAPPA_SLIP identity gives `kappa = 1/(1+eps) = 1`, not 1/2. The two signs of a
charge are not the OR composition's equal channels; `kappa = 1/N` is an extra postulate. If one
forces `eps = 1` to get N = 2, then `gamma = 1/2` and Cassini (2.2e4x its bound) and the KiDS RAR
(2.8-7.6x its tolerance) kill it (KAPPA_SLIP, KAPPA_DHOST). **So the candidate does not derive
kappa = 1/2; kappa stays FITTED under it.** The candidate's other parts (one-object cold sector,
G0b, G2 phase key, G6 price, G10c forecast) stand as a testable hypothesis, and K1 is the right
first kill.

**Parent correction 2 — the ceiling is 11/4/2, not 12/3/2 and not 11/2/4.** On the committed words,
fixing G0b adds one pass, but fixing G2 costs G6 (the certified squeeze), so the ceiling is
**11 PASSES / 4 FAILS / 2 NOT DECIDED**. The lane's 11/2/4 requires G10c and G13a to move to
NOT DECIDED, which the batch-2 data audit rejects (G10c's maximum justified shift leaves -0.422;
G13a needs CSC1's 3.16-sigma joint corner). The route's old 12/3/2 would need G2 and G6 both to
pass, i.e. P4R1's justified Pal 4 corner (G6 law-consistent); that is a reading, not a result.
So: 11/4/2 on the current words; 12/3/2 only under P4R1's corner; 11/2/4 only if the two data rows
move, which they do not.

## 3. G2: two more no-gos

- **SEF3** (NO-GO). SEF2's floor lifts into the screened action intact: static law exact, no ghost,
  bounded negative-charge growth. But the cross term's static effect is a constant rescaling
  `chi -> chi/(1-u)`, `Phi -> Phi/(1-u)^2`, `T -> T/(1-u)`, and the S' operator carries no `u`,
  so it cannot cancel a term whose radial profile is set by `S'(T)`. Solar total: 1.4286/1.6023 x
  Park at u = 0, 1.428611/1.602348 at u = 1.25e-5 (a -1e-4 % change). Reaching 1 x Park needs
  u = 0.7412/0.8237, a 15x/32x rescaling of G, five decades outside the window. G1/G2 stay FAILS.
- **HALI2** (NULL at 2 parameters). 53 templates, 667,420-point sweep, 1.02M GA evaluations, 260
  Nelder-Mead polishes, 1.32M grid points. No screen with <= 2 free parameters reaches 5/5 on the
  ALT1 anchors; the best is 4/5, always failing Pal 4. The unique 5/5 object needs **4 parameters**:
  `S = [1-exp(-|log10(T/T0)/w|^m)]/[1+(T2/T)^m]`, `T0 = 1.9953e-25`, `w = 2.78 dex`, `m = 15`,
  `T2 = 1.2023e-29`, min feature 0.225 dex. `g_ext` never helps. The kappa combinator: only the
  literal 1/2 below complexity 10; 0.461 = Z/(4 pi) is a tautology; `2 pi G rho_DE/H0^2 = 3 Omega/4
  = 0.5135` (2.7 % off); the one structure `a0 = cH0 sqrt(Omega_L)/Z`, `kappa = 1/(2 sqrt(Omega_L))
  = 0.6043` alt, 1/2 only for Omega_L = 1 — a restatement of `rho_DE c^2 = 4a0^2/G`, a clue only.
- **NOGO2** (theorem). Over the six recorded families: matter-stable implies neither tide-keyed nor
  kAU-reaching. Lemmas: T => not-M (GMA1's symbol is negative in every direction for `s'<0`,
  `s''<0`); trace key => not-M (GQS1's threshold `q_c`; a cold sheet is rank-one and unstable);
  M => not-R (HSK1's budget caps at 17.8 AU, 149x short of r_M/3). Ledger: {T,R} = C5 tide (count 2,
  and it is a ghost); {M} = HSK-A (17.8 AU); {T,M} and {M,R} empty. The minimal assumption to drop
  is **A4: the key is a local instantaneous function of the fields**. New class: formation-keyed
  screening, `tau_r dsigma/dt = -(sigma - sigma_eq)`, `S = S(sigma)`, with the khronon foliation's
  elapsed time as the only action home and NLW1 as the warning. First calculation: the Pal 4 / DR4
  formation-variable contrast needs 1.557 dex (a factor 36) at TVS1's 0.2-dex width. Lean
  `NOGO2.lean` exit 0, 14 theorems, zero proof-term sorry, axioms exactly
  {propext, Classical.choice, Quot.sound}; MUTATE exit 1.

## 4. What is left

- The table on the committed words: **form B 10/5/2**. The ceiling on the current words:
  **11/4/2** (G0b fixed, G2 fixed at the price of G6). 12/3/2 only under P4R1's Pal 4 corner.
  No 17/0/0.
- Kappa: FITTED. Channel count, non-channel structures, and the two-channel cold sector all fail
  to derive 1/2; the only coefficient-free number is 0.4607.
- The one live new-physics candidate is **SYNTH2's one-object cold sector**, with K1 (CMB sound
  speed) and K2 (phase-key S' at the Sun) as its first two kills, and its kappa claim withdrawn
  to FITTED by the parent's cross-check.
- The data rows: G10c/G11a/G13a stay FAILS on the committed readings; G10c's inclination forecast
  is not supported by the edge-on sample; G15/G16 stay undecided.
