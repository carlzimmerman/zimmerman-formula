# KVR1 FROZEN CRITERIA: independent physical rules for the vacuum energy, and the kappa each implies

2026-12-03. Committed alone, before any script exists and before any kappa is computed in this lane.
kappa = 1/2 is FITTED. Nothing here is adopted. No dark-matter particle. This lane is exact algebra and
bookkeeping; it uses no data file and no network.

## 0. The question (owner, verbatim)

"do this.. Deriving ½ still requires an independent physical rule for the vacuum energy."

The lane assembles every independent physical rule for the vacuum energy that can be stated exactly, computes the
kappa each implies in a0 = kappa c sqrt(G rho), grades it under
`campaign_fresh_gravity/CFG894_kappa_campaign_ledger/KAPPA_CAMPAIGN_RULES.md`, and says plainly whether any such
rule gives exactly 1/2.

Starting point (read, not repeated): `KAPPA_CLOSURE_2026-11-03.md` (kappa = 1/2 is xi = 1 in a0 = c^2/(2 xi l),
l = c/sqrt(G rho); every field equation supplies l with a geometric factor), `KAPPA_DOORS.md`, the register
(848 rows, last K848), `kappa_campaign_lee.out` (60 determinate trials, 17 data-level landings against 16.4
expected).

## 1. Common form every rule is reduced to

Each rule is written, before any identification, as a relation

    rho_R = A c^2 / (G L^2)          (A a pure number forced by the rule)

between the vacuum (or dark-energy) mass density rho_R it governs and a length L it names (a horizon, a region
size, a Compton length, ...). The rule's acceleration is then

    a_R = beta c^2 / L               (beta a pure number fixed by the identification, section 3)

and the implied coefficient is kappa = a_R / (c sqrt(G rho_R)) = beta / sqrt(A), exactly. kappa = 1/2 is the
statement A = 4 beta^2 (with beta = 1/2: A = 1, that is G rho l^2 = c^2, xi = 1).

Rules that are written in H rather than in a density are converted with the Friedmann equation only where the rule
itself uses it (rho = 3 H^2/(8 pi G)); a rule written in Lambda uses Lambda = 8 pi G rho / c^2.

## 2. The rules to be examined (fixed list; citations from memory, every one PROVISIONAL)

| id | rule | stated form (SI, every factor) | source (PROVISIONAL) |
|---|---|---|---|
| R01 | Black-hole bound on a region's vacuum energy, SPHERE of radius L, saturated | (4 pi/3) L^3 rho = M with 2 G M / c^2 = L | Cohen, Kaplan, Nelson, PRL 82 (1999) 4971 (they keep O(1) factors loose) |
| R02 | The same bound for a CUBE of side s, saturated | s^3 rho = M with 2 G M / c^2 = R, R one of: s/2 (inscribed sphere), s sqrt(3)/2 (circumscribed sphere = hoop in every orientation), s (side as "size") | as R01; hoop conjecture, Thorne 1972 |
| R03 | Holographic dark energy, Hubble-horizon IR cutoff | rho = 3 C^2 c^2 /(8 pi G L^2), L = c/H, C = 1 (saturation) | Hsu, PLB 594 (2004) 13; Li, PLB 603 (2004) 1 |
| R04 | Holographic dark energy, particle-horizon cutoff | same, L = R_p = a int_0^t c dt'/a | Li 2004 |
| R05 | Holographic dark energy, future-event-horizon cutoff | same, L = R_h = a int_t^inf c dt'/a; predicts w = -1/3 - 2 sqrt(Omega_DE)/(3C) | Li 2004 |
| R06 | de Sitter-Unruh temperature equality | hbar a/(2 pi c k_B) = hbar H_L/(2 pi k_B), H_L^2 = Lambda c^2/3 | Gibbons-Hawking 1977; Unruh 1976; Deser-Levin 1997 |
| R07 | Milgrom's excess-temperature inertia in de Sitter | T(a) = hbar sqrt(a^2 + c^2 H_L^2)/(2 pi c k_B); inertia from T(a) - T(0); MOND form with a0 = 2 c H_L | Milgrom, PLA 253 (1999) 273 |
| R08 | Elastic / entropic dark medium | a_M = c H0 / 6 (d = 4); derivation in de Sitter with L = c/H | Verlinde, SciPost Phys. 2 (2017) 016 |
| R09 | Holographic equipartition | dV/dt = L_P^2 (N_sur - N_bulk); N_sur = 4 pi c^2 /(H^2 L_P^2), N_bulk = 2 abs(rho + 3p) V c^2/(k_B T), V = (4 pi/3)(c/H)^3, T = hbar H/(2 pi k_B) | Padmanabhan, arXiv:1206.4916 (2012) |
| R10 | Cosmic information (CosMIn) | N_c = 4 pi modes cross the Hubble radius between the Planck era and late times; fixes Lambda L_P^2 ~ exp(-24 pi^2 mu) with mu set by the inflation and equality densities | Padmanabhan and Padmanabhan, IJMPD 23 (2014) 1430011 |
| R11 | Everpresent (fluctuating) Lambda | Lambda = alpha_s / sqrt(V4), V4 the past spacetime volume, alpha_s an O(1) random amplitude | Sorkin 1990s; Ahmed, Dodelson, Greene, Sorkin, PRD 69 (2004) 103523 |
| R12 | Vacuum-energy sequestering | Lambda = (1/4) < T^mu_mu > (spacetime average over the whole history) | Kaloper and Padilla, PRL 112 (2014) 091304 |
| R13 | Unimodular gravity | Lambda is an integration constant (Henneaux-Teitelboim: conjugate to a cosmic 4-volume time) | Weinberg RMP 61 (1989) 1; Henneaux-Teitelboim PLB 222 (1989) 195 |
| R14 | Running vacuum | rho_vac(H) = rho_0 + 3 nu (H^2 - H0^2)/(8 pi G) (pure-H^2 limit rho_0 = 3 nu H0^2/(8 pi G)) | Shapiro and Sola; Sola Peracaula, review 2013+ |
| R15 | Gravitational self-energy with a particle mass | rho c^2 = G m^2 / lambda^4, lambda = hbar/(m c) (so rho = G m^6 c^2 / hbar^4) | Zel'dovich, JETP Lett. 6 (1967) 316 |
| R16 | Self-tuning vacuum variables | q-theory: equilibrium vacuum energy rho_V = eps(q) - q d eps/dq = 0; residual ~ H^2 / G with a model-dependent coefficient | Klinkhamer and Volovik, PRD 77 (2008) 085015; Fab Four, Charmousis et al. PRL 108 (2012) 051101 |
| R17 | Bekenstein bound saturated on the vacuum in a sphere of radius L | S <= 2 pi k_B E R/(hbar c), with S the area entropy of a horizon of radius L | Bekenstein 1981 |
| R18 | Ricci dark energy | rho = 3 alpha (dH/dt + 2 H^2)/(8 pi G) (flat; = alpha c^2 R /(16 pi G) with R the Ricci scalar); alpha free, or fixed by de Sitter self-consistency | Gao, Wu, Chen, Shu, PRD 79 (2009) 043511 |
| R19 | Black-hole bound with the ACTIVE (Komar) mass of the vacuum, sphere | (4 pi/3) L^3 abs(rho + 3p/c^2) = M, p = -rho c^2, 2 G M/c^2 = L | variant of R01 |

Not on the list, and why: Milgrom's "a0 ~ c H0 / 2 pi" is an observed coincidence, not a rule; agegraphic and
Granda-Oliveros dark energy carry free coefficients by construction (register K646, K645 family); Dirac's large
numbers need G(t) (K652).

## 3. Identification of the rule's length with the a0 length (fixed now)

The acceleration a rule implies is the one carried by its own object, nothing else:
- if the saturating object is a black hole of radius R (Schwarzschild), a_R = c^2/(2R), its surface gravity, which
  equals the Newtonian G M / R^2 at that radius;
- if the length is a cosmological horizon, a_R = that horizon's surface gravity: c H for the Hubble or de Sitter
  horizon, c^2/L for a horizon of radius L in the de Sitter limit;
- if the rule names an acceleration itself (R06, R07, R08), that acceleration.

If a rule carries more than one such object (for example a black-hole bound applied to a cosmological horizon), or
more than one length (the cube's size), or reads H in more than one way (H0 written, H_L in the derivation), every
natural option is listed and the rule is a MENU: NOT DETERMINATE.

## 4. Footings

Canonical: rho = rho_DE (a0 = 9.36e-11 m/s^2 at kappa = 1/2). Alt: rho = rho_total (1.13e-10). Never pooled.
Each rule has a native density: V (vacuum or Lambda only) or T (total, through H0 or the Hubble radius). On the
native footing kappa is exact; on the other footing it is converted at the very end with Planck 2018
Omega_L = 0.6847 (allowed by rules section 2: measured Omega_L may convert a finished prediction): kappa_alt =
kappa_can sqrt(Omega_L). No footing value of a0 or measured kappa enters any rule.

## 5. Measurements used only for grading (never upstream)

- M1 0.551 +- 0.043 (distance-free, canonical) and M2 0.465 +- 0.076 (Tully-Fisher, canonical), as quoted in the
  task. The campaign rules (section 0) say not to quote these two (H0 conventions mixed); they are graded because
  the task asks, and beside them:
- M3 CFG493 kappa_L 0.417 +- 0.095 (canonical) and kappa_crit 0.345 +- 0.078 (alt); M4 MNRAS R1 0.450 +- 0.073
  (canonical).
- M5 KDR4 Gaia DR4 Milky Way curve, best 0.580 (canonical; 68 % envelope 0.4675 - 0.7350) and 0.4825 (alt;
  0.3875 - 0.6075); sigma taken asymmetrically from the envelope edge on the side of the value.

## 6. Grading (per rule)

1. INDEPENDENT: the rule exists in the literature or follows from a stated principle, does not reference a0, and is
   not the Friedmann or Einstein equation rewritten (a rule whose content reduces to Friedmann exactly is NOT
   INDEPENDENT, I5).
2. hbar: CLASSICAL / HBAR CANCELS (shown symbolically) / CANNOT APPLY (hbar survives in kappa, or the rule fixes only
   a Planck-unit number).
3. DETERMINATE (one value) / MENU (list) / TRADE (a free constant survives) / NO NUMBER (the rule fixes no relation
   between the vacuum density and a length that an acceleration can share).
4. kappa exact (sympy, symbolic pi, exact rationals) and decimal, both footings; distance from 1/2 in percent;
   distance from M1 to M5 in sigma on the matching footing.
5. a0(z): CONSTANT / FOLLOWS rho_DE / FOLLOWS H / FOLLOWS AN EVENT OR PARTICLE HORIZON, and whether the record's data
   already separate it (record: L189Z1 and CFG689 give the law's flat prediction; the record's own wording says
   a0(z) is not measured flat and a0 proportional to H(z) is untested to 3 sigma; KURVS leans conditionally to H).
6. Register duplicates: which register rows the rule duplicates (by mechanism and value).

## 7. Words and thresholds (fixed now)

- **RULE FOUND (CANDIDATE, TO BE AUDITED)**: at least one rule is INDEPENDENT, DETERMINATE, gives kappa = 1/2
  exactly (symbolic equality), with hbar absent or cancelling, and does not duplicate a register row.
- **NEAR MISS**: no RULE FOUND, and at least one INDEPENDENT, DETERMINATE rule lands within 2 sigma of M1, M2, M3
  (matching footing), M4 or M5 but is not 1/2. Its value(s) are named.
- **NO INDEPENDENT RULE GIVES ONE HALF**: otherwise.
A candidate is never called a derivation in this lane. kappa = 1/2 stays FITTED whatever the word.

## 8. The search for 1/2 (section 5 of the task)

For every near miss the script prints A and beta and factors kappa into (geometric factor) x (identification
factor), names the factor that keeps it off 1/2, and states the physical statement that would remove it. The
statements that would make 1/2 a derivation are written in plain words and called posits unless something
independent in this lane supports them.

## 9. Look-elsewhere (trial-counting rule, fixed now)

- A trial is one DETERMINATE rule (one value on its native footing). MENUS, TRADES and NO NUMBER rules are never
  trials (rules section 4).
- A determinate rule whose mechanism and value already have a register row adds no new trial (as K843 did); it is
  reported as a duplicate.
- For new trials the per-trial chance of a data-level landing is the reference generator's p_data (any_flat 0.2808,
  any_simple 0.2662; odd class 0.2783 / 0.2761) and of an exact 1/2 p_exact (any_simple 0.01110, odd 0); the updated
  campaign expectation is 16.43 + sum p_data over new trials (flat), and P_LEE(exact, simple) is updated from 0.2090.
- W_data stays the campaign's [0.227, 0.607] (canonical). A landing is "more than chance" only if the observed
  data-level count exceeds the expected count by more than 2 Poisson sigma.

## 10. Checks the script must print

- C1 grep of its own source for forbidden constants (9.36e-11, 9.3603e-11, 1.13e-10, 1.1312e-10, 1.2e-10, 0.551,
  0.465, 0.417, 5.7888); the measurement values are held in a separate grading block that is read only after every
  kappa is computed and is excluded from the grep by marker lines.
- C2 kappa symbolic in G, c, rho, hbar: printed dependence; any surviving G, c, rho or hbar fails the rule as
  CANNOT APPLY / TRADE.
- C3 scaling G -> lam G, rho -> mu rho, c -> nu c leaves every kappa unchanged.
- C4 pi-weight of kappa^2 printed for every determinate rule.
- C5 a known identity: R01 sphere must give J = G rho L^2/c^2 = 3/(8 pi) and kappa = sqrt(2 pi/3) (record K843).
- MUTATE (separate run, `_MUTATE` outputs): Einstein coupling 8 pi G -> 4 pi G in every Friedmann or Lambda
  conversion; expected: every H- or Lambda-based kappa scales by sqrt(2), R01/R02 (pure Newtonian-Schwarzschild)
  do not move. The script exits non-zero if a value expected to move does not.

Outputs: `kvr1_rules.py` -> `kvr1_rules.out` / `.json`; `kvr1_rules.py --mutate` -> `kvr1_rules_MUTATE.out` /
`.json`; `RESULT.md`; `PROPOSED_REGISTER_ROWS.csv` (register column layout; the register itself is not edited).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
