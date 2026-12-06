# HOLD1 FROZEN CRITERIA: a holding mechanism that ties a0 to Lambda (2026-12-06)

> kappa = 1/2 is FITTED and stays FITTED. 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark
> energy is a gravitating field component, never a particle. Nothing in this lane is ever called "derived". This lane
> adopts nothing and changes no gate word.

Committed ALONE, after INVENTORY.md (b96a8ca2f4) and before any candidate script.

## 0. Why this lane runs (the owner's words, verbatim, 2026-12-06, about 13:50 UTC)

"keep pushing for a breakthrough to derive kappa to 1/2". Then, asked "Do you want the next lane spent on a holding
mechanism that ties a0 to Lambda, at low odds, or held for the RV read?", the owner answered: "Spend the lane".

**Question.** Is there a mechanism that holds the clock field against free fall in a halo, whose own scale is set by
the vacuum sector with c, so that a0 comes out as a number times c sqrt(G rho_DE)? If so, what number?

**Not blind (disclosed).** INVENTORY.md section 4 lists what I sketched by hand before writing this file: the expected
words of H1 (TRADE v* / NEWTONIAN), H2 (MENU), H3 (identity / NEWTONIAN), H4 (CONDITIONAL) and the speed bound of S2.
No script had been written or run.

## 1. Notation and inputs

- I1 = a0^2 / (c^4 Lambda) = kappa^2 / (8 pi); kappa = 1/2 <=> I1 = 1/(32 pi). Speed form: a0 / sqrt(G rho) = kappa c.
- K = 4 pi G. rho_DE = Lambda c^2 / (8 pi G). Vacuum active density rho + 3p = -2 rho.
- Footings (never pooled): canonical a0 = 9.3603e-11 m/s^2 with rho_DE; alt a0 = 1.1312e-10 m/s^2 with rho_crit.
  Densities are recovered from the footings at kappa = 1/2 (rho = (2 a0 / c)^2 / G), G = 6.67430e-11, c = 299792458;
  H0 = sqrt(8 pi G rho_crit / 3); Omega_Lambda = rho_DE / rho_crit. Known answer: v*(0) = 668.5 / 807.9 km/s
  (CJ1) must be reproduced within 0.5 km/s, which checks H0.
- X = 5.41, q = 1 + X (FITTED). k = 3 (chosen). R_3 / R_fold = 0.535 at z = 0 (record, FLD1 shells; RRG1 KA3). No
  caustic radius from outside the record is used.
- Decoys (named in the brief): 1/sqrt(pi), 0.4607, 0.6, 0.6043, sqrt(2 pi/3), 2.894, 3.545, 4.342, 5.789. A value
  "reaches" a target when within 0.5 % of it.

## 2. Kill tests (exact wording, frozen)

A candidate is graded by every test below that applies; all that apply are listed.

- **TRADE**: kappa is exchanged for another free or measured number (named).
- **CIRCULAR**: a0 is put in to get a0 out.
- **NEWTONIAN**: no c enters the relation at O(1), so by CFG893 it cannot fix kappa (it holds for every a0 or makes a0
  depend on a system's mass).
- **MENU**: the construction reaches the target only beside named decoys (its natural set, frozen per candidate in
  section 3, reaches at least one decoy, or reaches 1/2 only at a non-natural member).
- **LEDGER DUPLICATE**: the mechanism is already a row of the kappa ledger or a KDL1 candidate (cited).
- **FAILS**: it violates a gate of X14B's P1-P6, or the static or cosmological solutions on record.
- **CONDITIONAL**: it needs premise A (G in place of 4 pi G for the vacuum, with the factor 1/4) or a unit choice by name.
- **NUMEROLOGY**: a count with no equation behind it.
- **BLIND** (added here before freezing, from KDL1's C1 / C2 usage; not in the brief's list): kappa drops out, the
  condition holds for every a0.

**Statuses.** KILLED (which tests). CONDITIONAL (on what): only if the candidate reaches exactly 1/2 once premise A or
a unit choice is supplied by name AND no kill other than MENU / LEDGER DUPLICATE applies independently of that
condition. PROMISING: reaches 1/2 with no kill and no condition; then the coordinator is messaged at once with the
algebra before anything is built on it.

**Lane words.** NONE: KAPPA STAYS FITTED (every candidate KILLED, or CONDITIONAL only on premise A, which the record
already holds as KFP1 T6 / KDL1 C5). CONDITIONAL (a candidate is CONDITIONAL on something other than premise A or a
named unit choice, i.e. a new, statable condition). PROMISING (needs independent review).

## 3. Candidates (frozen; none added after this file except by a departure in DEPARTURES.md)

### S, structural checks of the coordinating session's argument (not candidates; no status, a CHECK word)
- **S1 (step 1)**: dimension matrix of {a0, G, rho_DE, H, M_b, L*, 1/mu_K, c}. Report: the mass-free dimensionless
  groups containing a0, and the coefficient each would need to give the canonical a0. CHECK word: HOLDS if the only
  group with an O(1) coefficient (between 1e-2 and 1e2) is a0 / (c sqrt(G rho)); otherwise DOES NOT HOLD.
- **S2 (step 2)**: in the law regime (|g| <= a0) a circular or holding speed obeys v^2 <= a0 r. Compute the radius at
  which v = c is possible, c^2 / a0, in units of the de Sitter radius c / H_Lambda (canonical) and of c / H0 (alt),
  and the largest v / c inside the static patch. CHECK word: HOLDS if c^2 / a0 > c / H on both footings (a law-regime
  system at speed c does not fit inside the horizon); otherwise DOES NOT HOLD.

### H1, rule-level over-determination
Rules as given (law; rule 5 with X; rule 6 with R_3 = 0.535 R_fold; v*(z); "a halo is made of the charge its region
brought"). Equations written: (E1) v_200^3 = 10 G q M_b H (200c virial); (E2) v^4 = G M_b a0 (law); (E3) the cold
amount at r_200 from rule 6 (deep law and exact simple law) equals the rule-5 amount X M_b; (E4) the cold amount inside
R_3 from rule 6 equals X M_b. Computed: whether E3 is E1 + E2 (an identity defining v*), what E4 fixes, the S_lambda
covariance of every equation (with R_fold any function of (G M_b, a0, H, t), as FLD1's Newtonian shell ODE gives), and
v* / c as a function of kappa. Known answers: v*(0); equality of the exact-law ratio at v_200 = q v* / (q - 1) =
1.18484 v*. Natural set for the decoy test: kappa from v* / c set to the rational speeds 1/100, 1/300, 1/500, 1/1000.

### H2, the law as an output of a one-scale clock sector
(a) Analytic one-scale sectors L_eff(A) = A^2/(2K) - (S/K) j(A^2/S), S one scale built from Lambda, with j in
{sqrt(1+y) - 1, ln(1+y), e^y - 1} and the coefficient matched so the quadratic terms cancel: find the deep (small-A)
power and whether flat rotation curves (g proportional to 1/r) can emerge. (b) Non-analytic one-scale sectors
L_eff = (S/K) f(|A| / sqrt(S)) with f(s) in {s^2/2 - s + ln(1+s), s^3/(3(1+s)), (s^2/2)(1 - exp(-2s/3))}: compute the
emergent a0 = N sqrt(S) from the s^3 coefficient and the asymptotics. Natural units S (frozen): Lambda, H_Lambda^2 =
Lambda/3 (c = 1), K rho_DE = Lambda/2, G rho_DE = Lambda/(8 pi). Report kappa for each unit and what 1/2 needs.

### H3, a held clock joined to the cosmological clock
A static (held) region inside a free-fall (comoving, A = 0, P = 0) exterior in Schwarzschild-de Sitter. Junction set:
RMF1's (Israel with S_ab the dust-like skin only, so [T_NN] = 0). Computed: (i) known answer, the law-sector radial
stress of a static clock, T_rr = A J'(A) - J(A) = W(P), positive for A > 0 (adopted J); (ii) the junction condition
this gives; (iii) the junction radius with the vacuum inside and outside mu, its a0 dependence and S_lambda covariance;
(iv) the size of the relativistic term (H r / c)^2 at the junction for M_b = 6e10 M_sun, both footings; (v) with an
added holding stress (a surface tension sigma), the equation count. Natural set: none beyond KDL1 C7 (cited).

### H4, the localised-source normalisation
(i) Known answers: Green's functions in 3D for point, line, plane and uniform-sphere sources: the force coefficient and
whether it is pi-free in G or in K. (ii) Vacuum constructions a0 = G |m_active| / l^2, m = rho_DE x volume: lengths l in
{R_Lambda = sqrt(3/Lambda), 1/sqrt(Lambda), L_rho = c / sqrt(G rho_DE)}, volumes in {sphere (4 pi/3) l^3, static patch
proper volume (pi^2) R_Lambda^3 (only at l = R_Lambda), per steradian l^3 / 3}, active factor in {1, 2}. Report each
kappa, its pi-weight class and the decoy test; state the precise condition under which G rather than K multiplies
rho_DE, and whether any construction meets it without premise A.

### H5 (own), the largest held system: a law-regime system held at speed c
Natural set: (a) flat speed c with g = a0 at R_Lambda; (b) the deep-law mass with flat speed c, c^4 / (G a0), equal to
the de Sitter horizon mass c^3 / (2 G H_Lambda); (c) the same mass equal to the vacuum mass (4 pi/3) rho_DE R_Lambda^3;
(d) r_M of that mass, sqrt(G M / a0) = c^2 / a0, equal to R_Lambda. Report kappa for each, and the radius ratio 1/2
needs.

### H6 (own), dust-stiffness holding (the G0 Jeans branch)
The cold component held against its Jeans instability by the dust term -(mu_K^2 / (2K)) (Q - 1)^2: compute the Jeans
wavenumber and whether a0 or the density enters; then the mu_K that "holding at the law's scale" would need
(mu_K = n a0 / c^2, n in {1, 1/2, 2}), against P9's mu_K = 1e9 per Mpc. Known answer: JCL1 [N39], "the dust's Jeans
wavenumber is exactly mu_K at any density" (to leading order in Q - 1).

## 4. Procedure

- One LEDGER.md entry and one `scripts/verify_h*.py` (and `scripts/verify_s_steps.py`) per candidate, each its own
  commit. Every script runs with plain `python3 script.py` from `scripts/`, writes `<name>.out`, exits 0 when every
  check line passes; `--mutate` plants a stated error, writes `<name>_MUTATE.out`, and must exit non-zero. A twin that
  does not bite is replaced before grading and the replacement recorded in the ledger.
- Known answers first in each script. At most 2 processes, each under 1.5 GB.
- Departures: append-only DEPARTURES.md, each committed alone before use.
- Closing: FINAL_SYNTHESIS.md (with the section "What a mechanism would have to do", at most ten lines, each line
  marked "shown here", "from the record (file)" or "argued, not shown") and RESULT.md (status table, lane word).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
