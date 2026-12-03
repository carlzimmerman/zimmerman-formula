# KVR1 RESULT: independent physical rules for the vacuum energy, and the kappa each implies

## Word, as frozen: **NO INDEPENDENT RULE GIVES ONE HALF**

No independent, determinate rule for the vacuum energy gives kappa = 1/2, and none falls within 2 sigma of any
measurement. kappa = 1/2 stays FITTED. Nothing is adopted. This lane derives nothing.

Criteria `FROZEN_CRITERIA.md` (819029b067, committed alone before any script or kappa value). Script and outputs
93c34f6a01: `kvr1_rules.py` -> `kvr1_rules.out` / `.json`; `kvr1_rules.py --mutate` -> `kvr1_rules_MUTATE.out` /
`.json`. Exact algebra in sympy, symbolic pi. No data, no network. Every citation below is from memory and PROVISIONAL.

## In plain words

The owner asked for a physical rule that fixes the vacuum energy against a length without any reference to a0. If
such a rule existed and gave 1/2, it would turn kappa from a fitted number into a derived one. The lane collected 19
such rules from the literature: black-hole bounds, holographic dark energy, de Sitter temperatures, Verlinde's
medium, Padmanabhan's equipartition and cosmic information, Sorkin's fluctuating Lambda, sequestering, unimodular
gravity, the running vacuum, Zel'dovich's self-energy, self-tuning and the Bekenstein bound.

Five of them give a definite number: 1.447 (twice: the black-hole bound on a sphere and the Bekenstein bound), 2.047,
2.894 and 5.789. All of these are 3 to 12 times too large, and every one carries a pi, either from a sphere's
volume (4 pi/3) or from Einstein's Friedmann factor (8 pi/3). Five more rules give a short list of values instead
of one. Verlinde's cH/6 (0.482 or 0.583) and a cube-shaped bound (0.707) land near the measurements. But Verlinde's
value depends on whether one reads today's H0 or the dark-energy H_Lambda, and the cube depends on how one defines
a cube's "size". The rules themselves do not choose, so neither counts as a prediction. The remaining rules fix no
number, or leave a free constant, or keep Planck's constant, which the a0 law does not contain.

The law would follow from two statements: "the dark energy inside a length l weighs exactly c^2 l / G" and "a0 is
the surface gravity of a black hole of radius l". No independent rule supports either. Stating them is a posit.

## The rules (canonical footing rho_DE / alt footing rho_total; Omega_L = 0.6847 converts at the end only)

| id | rule | hbar | class | kappa closed form | canonical | alt | a0(z) | register duplicates |
|---|---|---|---|---|---|---|---|---|
| R01 | black-hole bound, sphere, saturated; a = c^2/(2L) | classical | DETERMINATE | sqrt(2 pi/3) | 1.4472 | 1.1975 | follows rho_DE | K843, K343, K179, K131 |
| R02 | black-hole bound, cube (R = s/2, s sqrt3/2 = hoop, s) | classical | MENU | 2, 2*3^(1/4)/3, 1/sqrt2 | 2.000, 0.877, 0.707 | 1.655, 0.726, 0.585 | follows rho_DE | K058, K382, K389 |
| R03 | holographic DE, Hubble horizon, C = 1 | cancels | MENU (a = c^2/2L or c^2/L) | sqrt(2 pi/3), sqrt(8 pi/3) (native alt) | 1.749, 3.498 | 1.447, 2.894 | follows H; Omega_DE = 1, excluded | K645, K343, K131 |
| R04 | holographic DE, particle horizon, C = 1 | cancels | MENU | sqrt(2 pi/3), sqrt(8 pi/3) | 1.447, 2.894 | 1.198, 2.395 | follows R_p; no acceleration, excluded | K645, K017 |
| R05 | holographic DE, event horizon, C = 1 | cancels | MENU | sqrt(2 pi/3), sqrt(8 pi/3) | 1.447, 2.894 | 1.198, 2.395 | follows its rho_DE(z): rises 1.24 / 1.54 / 1.70 at z 1 / 2 / 2.5; w0 = -0.885 | K645, K416, K418 |
| R06 | de Sitter-Unruh T_U(a) = T_GH | cancels | DETERMINATE | sqrt(8 pi/3) | 2.8944 | 2.3950 | follows rho_DE | K455, K093, K163, K361 |
| R07 | Milgrom 1999 excess temperature, a0 = 2 c H_L | cancels | DETERMINATE | 2 sqrt(8 pi/3) | 5.7888 | 4.7900 | follows rho_DE | K324, K171, K191 |
| R08 | Verlinde elastic medium, a = c H/6 | cancels | MENU (H0 written / H_L in the derivation) | sqrt(8 pi/3)/6 = sqrt(2 pi/27) | 0.5830 or 0.4824 | 0.4824 or 0.3992 | follows H (H0) or rho_DE (H_L) | K038, K039, K240, K106, K380, K165 |
| R09 | holographic equipartition N_sur = N_bulk, a = c H | cancels | DETERMINATE but NOT INDEPENDENT (gives exactly rho = 3H^2/(8 pi G): Friedmann rewritten) | sqrt(8 pi/3) | 2.8944 | 2.3950 | follows rho_DE | K057, K134, K380, K412, K366 |
| R10 | cosmic information (N_c = 4 pi) | survives (L_P) | NO NUMBER (fixes the size of Lambda in Planck units, not a0 against Lambda) | - | - | - | - | none by name |
| R11 | everpresent Lambda = alpha_s / sqrt(V4) | cancels | TRADE (alpha_s random) | sqrt(8 pi/alpha_s) | - | - | follows H on average, fluctuates | K651 |
| R12 | sequestering Lambda = <T>/4 | classical | NO NUMBER (needs the whole history) | - | - | - | - | K206, K279, K303, K668 |
| R13 | unimodular gravity | classical | NO NUMBER (integration constant) | - | - | - | constant, free | K594, K276 |
| R14 | running vacuum, pure H^2 | classical | TRADE (nu, rho_0 free) | sqrt(8 pi/(3 nu)) | - | - | follows H | K629 |
| R15 | Zel'dovich self-energy, lambda = hbar/(m c) | SURVIVES | TRADE, cannot apply | hbar c/(G m^2) = (m_Pl/m)^2 | about 1e38 | - | constant | none by name |
| R16 | self-tuning (q-theory, Fab Four) | classical | NO NUMBER (equilibrium vacuum energy exactly 0) | - | - | - | residual follows H | K237, K749, K296 |
| R17 | Bekenstein bound saturated, sphere | cancels | DETERMINATE (identical to R01) | sqrt(2 pi/3) | 1.4472 | 1.1975 | follows rho_DE | K843 |
| R18 | Ricci dark energy | classical | TRADE (alpha free; de Sitter forces alpha = 1/2 = Friedmann) | sqrt(4 pi/(3 alpha)) | - | - | follows H | none by name |
| R19 | black-hole bound on the active mass 2 rho, sphere | classical | DETERMINATE | sqrt(4 pi/3) | 2.0467 | 1.6935 | follows rho_DE | none as a determinate row (2.05 is a K057 menu option) |

Any rule of the form rho = A c^2/(G L^2), a = beta c^2/L gives a0 proportional to sqrt(rho) whatever L does. So its
a0(z) is fixed by which density the rule reads, not by the length: vacuum-only rules follow rho_DE, as the law says,
and Hubble-radius rules follow H. On the record, galaxy a0(z) does not yet separate these (KAPPA_CLOSURE section 3).
R05's rise of a0 into the past is a BAO-testable dark-energy history (w0 = -0.885 at C = 1), not something any
galaxy sample on the record can test.

## Distances (sigma on the matching footing; full table in `kvr1_rules.out`)

- Independent determinate rules: R01 / R17 1.447 (+189 % from 1/2; +20.8 sigma from 0.551 +- 0.043; +5.6 sigma from
  the DR4 curve's canonical envelope), R19 2.047 (+309 %), R06 2.894 (+479 %), R07 5.789 (+1058 %). Nearest to 1/2
  and nearest to every measurement: R01 = R17 = sqrt(2 pi/3) = 1.4472. None is within 2 sigma of any measurement.
- Menu options for information only (never hits): Verlinde 0.4824 (-3.5 %), on the canonical footing -1.60 sigma
  from 0.551, +0.23 from 0.465, -0.87 from DR4. Under the literal H0 reading it is 0.5830 canonical, +0.74 sigma from
  0.551 and +0.02 from DR4, and 0.4824 alt, 0.00 sigma from DR4 alt. Cube with R = s: 0.7071 (+0.82 sigma from DR4,
  +3.6 from 0.551). **Sensitivity, stated plainly:** if Verlinde's literal "c H0 / 6" were graded as a determinate
  rule, the word would be NEAR MISS at 0.583 (canonical) / 0.4824 (alt). It is graded MENU under the frozen section 3,
  because the derivation is in de Sitter (H_L) while the formula is written with H0. Its local term also fails SPARC
  on the record (K039). And it duplicates K038 / K240 (0.482).
- The campaign rules (section 0) say not to quote 0.551 +- 0.043 or 0.465 +- 0.076. They are graded only because
  the task asked. The CFG493 values (0.417 +- 0.095 canonical, 0.345 +- 0.078 alt) and MNRAS R1 (0.450 +- 0.073)
  are graded beside them in the `.out`, with the same conclusion.

## The search for 1/2

kappa = beta / sqrt(A), so 1/2 needs A = 4 beta^2. For beta = 1/2 (a black hole's surface gravity), that means
A = 1: G rho l^2 = c^2, which is xi = 1.

| near miss | what keeps it off 1/2 | what would have to be true for that factor to vanish |
|---|---|---|
| R01 / R17 sqrt(2 pi/3) | the sphere's volume 4 pi/3 and the Schwarzschild 2 in r_s = 2GM/c^2 (A = 3/(8 pi)) | the vacuum mass in a region of size l would have to be c^2 l / G with no volume factor |
| R06 sqrt(8 pi/3) | Friedmann's 8 pi G/3, and the de Sitter surface gravity c H, which has no 1/2 | the vacuum would have to set the horizon through bare G (premise A), and the acceleration would have to be half the horizon's surface gravity |
| R08 sqrt(8 pi/3)/6 | Friedmann's 8 pi G/3 against Verlinde's integer 6 | the 6 would have to be sqrt(32 pi/3) = 5.789, which is not an integer and has no elastic reading |
| R02 (R = s) 1/sqrt2 | the Schwarzschild 2 (this is the only pi-free option) | the cube's side would have to be R / 2^(1/3), which has no natural reading; nothing in the bound picks a cube over the sphere that isotropy selects |

**The statements that would make 1/2 a derivation, in plain words:**
1. *The dark energy inside a length l weighs exactly c^2 l / G.* Equivalently G rho_DE l^2 = c^2: the vacuum couples to
   the a0 sector through Newton's G alone, with no 4 pi/3, 4 pi or 8 pi/3.
2. *a0 is the surface gravity c^2/(2 l) of a black hole of radius l.* The 1/2 comes from r_s = 2GM/c^2.

Together they give a0 = (c/2) sqrt(G rho_DE), which is the law itself. Statement 1 is the record's premise A / xi = 1
(KT2, KAPPA_CLOSURE). The two together are the J = 1 free-fall posit that the record voided (K574). Nothing found
in this lane supports either independently. **Stating them is a posit, not a derivation.**

Structural reading (an observation, not a theorem). Every independent rule that fixes rho against a length does it
through a sphere (4 pi/3, with 2 from Schwarzschild) or through Einstein's equations (8 pi/3). That puts one power
of pi into kappa^2. Exact 1/2 needs kappa^2 rational. Among these rules, only a cube is pi-free, and no reading of a
cube lands on 1/2.

## Look-elsewhere

- Determinate trials in this lane: 5 independent (R01, R06, R07, R17, R19), plus R09 (not independent). Four
  duplicate register rows by mechanism and value: R01 and R17 duplicate K843, R06 duplicates K455, R07 duplicates
  K324. So they add no trial. **One new trial: R19**, which is pi-odd (generator odd class, p_data 0.2783, p_exact 0)
  and lands outside W_data.
- Campaign: determinate trials 60 -> 61; data-level landings 17 (unchanged); expected 16.71 (flat) / 16.32 (simple);
  excess +0.07 Poisson sigma. P_LEE(exact, simple) stays 0.2090. If R01 were counted too (K843 did not count it):
  62 trials, 16.99 expected, 17 observed.
- Nothing lands near 1/2 or near a measurement beyond what chance gives. The only options in W_data are menu options
  (Verlinde), and menus are never hits.

## Checks

C1 forbidden-constant grep (outside the grading block): pass. C2: the symbolic dependence of each kappa is printed.
Surviving symbols make a rule a TRADE or CANNOT APPLY (R11 alpha_s, R14 nu, R15 hbar G c m, R18 alpha). C3 scaling
in G, rho, c: pass. C4 pi-weights: printed. C5: R01 reproduces K843 (J = 3/(8 pi), kappa = sqrt(2 pi/3)). MUTATE
(8 pi G -> 4 pi G): every Einstein-coupled value (R03-R08) moves by exactly 1/sqrt2. Every pure Schwarzschild or
Bekenstein value (R01, R02, R17, R19) and R09 stays put. All pass, exit 0.

## Departures

- D-KVR1-01: frozen section 10 says "every H- or Lambda-based kappa scales by sqrt(2)" under the mutation. The movers
  scale by 1/sqrt2 (down). R09 is H-based but does not move: its density-H relation comes from N_sur = N_bulk, not
  from the Einstein coupling. It equals Friedmann only at 8 pi G. That is the point of grading it NOT INDEPENDENT.
  The script declares the movers per rule.
- D-KVR1-02: the measurement CFG493 appears twice (kappa_L canonical and kappa_crit alt), labelled M3a and M3b.
- D-KVR1-03: R05's a0(z) and w0 use Omega_L = 0.6847 numerically. This is information only, the second prediction.
- D-KVR1-04: rules marked "none by name" (R10, R15, R18) have no register row under that name. None of them adds a
  trial (no number, TRADE, TRADE).

## Proposed register rows

`PROPOSED_REGISTER_ROWS.csv` uses the register's column layout, with ids left as PROPOSED-Rnn for the maintainer to
number. Only R19 is proposed as a determinate row. Duplicates are proposed as audit rows that point at the existing
id, so the LEE is not double-counted. The register and every file in the campaign folder were left untouched.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
