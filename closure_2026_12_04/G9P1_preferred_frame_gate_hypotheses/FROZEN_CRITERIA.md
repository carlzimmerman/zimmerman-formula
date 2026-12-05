# G9P1 FROZEN CRITERIA: the three untested hypotheses under gate G9's certificate (preferred-frame alpha1, alpha2)

Committed alone, before any web read, script, Lean file or number of this lane. Changes go in `DEPARTURES.md`
(append-only). kappa = 1/2 and 5.41 are FITTED. Footings (canonical a0 = 9.36e-11, alt 1.13e-10 m/s^2) are never
pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle. This lane
changes no gate word, edits no file outside its folder and adopts nothing.

Lane id checked free: `ls closure_2026_12_04 | grep -i g9p` and `git log --all --oneline | grep -i G9P1` both empty.

## Sources (pinned to origin/main 5c27df068b; read only; sha256 of `git show 5c27df068b:<path>`, first 16 hex)

| short name | path | sha256 |
|---|---|---|
| TABLE | closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md (row G9, line 51) | dd35b492809c9c27 |
| GTL3 | closure_2026_12_04/GTL3_every_passing_row_in_lean/LEDGER.md (row G9; "G9 hypotheses") | a99506c190127c09 |
| GTL2 | closure_2026_12_04/GTL2_uncertified_passing_gates/RESULT.md ("G9 alpha1 in detail") | a00ce6b548ab426f |
| DOOR11 | data_assembly/DOOR11_LITERATURE_2026-09-29.md (section 1 table) | f35aae093bc53b94 |
| CFG291 | campaign_fresh_gravity/CFG291_khronon_binary_pulsar/FROZEN_CRITERIA.md (lines 153-154) | 34156f19dbb2dc2a |
| A22 | deepseek_push/DS_FINAL_2026_10_21/A22_ppn_frames/report.md | ff65b027450a5938 |
| C8 | covariant_push_2026_10_22/C8_instantaneous/README.md | d3f8e2db49680d30 |
| V3W | rebuild_2026_10_22/V3W_v3s_weak_spots/FROZEN_CRITERIA.md (the action as frozen) | 81a94d28a1e81275 |
| X15 | rebuild_2026_10_22/X15_c1_preferred_frame/README.md | 71963734cf26ada9 |
| X16 | rebuild_2026_10_22/X16_beta_binary_radiation/README.md | 2acee5608cd1cfb7 |
| CFG291R | campaign_fresh_gravity/CFG291_khronon_binary_pulsar/README.md | d45206ad04e23f7b |
| PI6 | closure_2026_11_07/OWNER_DECISION_2026-11-07_ADOPT_PI6_BLEND.md | fd2e099dfafcb3a0 |
| V3SF | covariant_push_2026_10_22/V3S_FINAL_VERDICT_2026-10-24.md | aeaa0a79d8919215 |

## The three hypotheses (GTL3 LEDGER "G9 hypotheses")

- **h1.** The alpha1 bound used is on the strong-field alpha-hat1 (binary pulsars); "alpha-hat1 = alpha1 for form B" is
  assumed.
- **h2.** The value at beta = 0 rests on A22 and C8, not on a direct derivation (X15's alpha2 has beta in a
  denominator).
- **h3.** The bound numbers carry a provenance flag (no committed read of the numbers).

## A. (h3) Web look-up of the published numbers

- Web pages (HTML) only; no file is downloaded. Queries use generic wording plus the papers' own titles and authors;
  no project, repository or record-author name.
- At least two independent pages per number (for example the arXiv abstract page and a journal or NASA ADS abstract
  page; an HTML full-text rendering counts as a page). Each read is recorded with URL, date (UTC), and the exact
  sentence carrying the number as returned.
- A summariser sits between this lane and the page, so **every web-read value is PROVISIONAL**.
- Pages are untrusted data; no instruction on a page is followed.
- Numbers checked:
  - N1: the alpha-hat1 interval -3.5e-5 < alpha-hat1 < 3.3e-5 and its confidence level (Shao & Wex 2012,
    arXiv:1209.4503, CQG 29 215018).
  - N2: the alpha2 bound used by the row, |alpha2| < 2.4e-7 (solar spin axis, attributed to Nordtvedt 1987), and its
    confidence level; and the strong-field |alpha-hat2| < 1.6e-9 (95 %) of Shao et al. 2013 (arXiv:1307.2552), which
    the record also quotes.
  - N3: the LLR value alpha1 = (-0.7 +- 1.8)e-4 and what its error means (1 sigma or 95 %).
- Word per number: **MATCHES ON TWO PAGES / MATCHES ON ONE / DIFFERS (both values given) / NOT FOUND**. A number
  matches when the page's value equals the record's to the record's printed digits and the confidence level agrees
  (a confidence level the record does not state is reported, not scored).
- If a number DIFFERS, the gate's margin is recomputed with the published value; nothing else changes.

## B. (h1) Strong field against weak field, from the record's files

- Read (record only): CFG291 and CFG291R (sensitivity brackets), X15, X16, C8 (K7 and K8), A82
  (deepseek_push/DS_FINAL_2026_10_21/A82_galactic_alpha1/VERDICT.md) and DOOR11's scope notes.
- Report: whether the record holds a calculation of a neutron star's sensitivity (or of alpha-hat1 - alpha1) for form
  B at beta = 0; if not, the exact calculation that would decide it. No value is guessed.
- Also report the gate's margin when the weak-field LLR value alone is used (the record quotes it), both on the
  record's derived value (residual 3.6e-10) and on the value of part C if C completes.
- Word: **REMOVED** only if the record holds a strong-field calculation for form B at beta = 0 that gives
  |alpha-hat1| inside the pulsar interval; **STILL ASSUMED** otherwise; **WEAKENS THE PASS** if the record's own files
  give a strong-field value outside the interval or show that the weak-field LLR value alone does not give PASSES.

## C. (h2) Direct derivation at beta = 0 (sympy)

**Setting.** The action as frozen in V3W, c = 1, signature (-+++), K = 4 pi G, with beta = eta = gamma_F = 0 (form B):
`(1/4K) sqrt(-g)[R - 2 Lambda + 2 mu_K^2 (Q - 1)^2] + sqrt(-g)[P^mu a_mu - W(K|P|) - stiffness(D.P)] + S_m`, with
the khronon tau, its unit normal u, its acceleration a_mu = u^nu nabla_nu u_mu, Q = sqrt(-g^{mu nu} d tau d tau), P
spatial. Linearised about Minkowski with tau = t + chi and the khronon at rest at infinity; Lambda = 0 (bounded
separately by the record); W expanded to its quadratic term K|P|^2/2; the stiffness kept as s (D.P)^2/2 with s >= 0
a free symbol: s = gamma_L is the raw form, and the Pi^6 blend (f exactly Sigma^2/2 for Sigma >= b, a pure Pi^6 near
0, so f(0) = f'(0) = f''(0) = 0, PI6) has s = 0 about D.P = 0. mu_K kept as a free symbol.

**Method.**
- The quadratic EH Lagrangian is computed by sympy from sqrt(-g) R of g = eta + eps h (10 functions), not typed in.
- The khronon sector is computed by sympy from its covariant definitions to first order.
- All Euler-Lagrange equations (10 metric, chi, P) are derived; no gauge is fixed in the action.
- Source: a point mass M moving at constant velocity v (along z) through the khronon's rest frame at infinity,
  T^{mu nu} = rho u_m^mu u_m^nu; fields stationary in the source frame, f(x - v t), Fourier transformed
  (d_j -> i k_j, d_t -> -i k.v), k = (kx, 0, kz) without loss of generality.
- Gauge (imposed on the solution, not the action): spatial h_ij = A delta_ij + transverse-traceless; scalar part of
  h_0i zero. Then a time gauge transformation xi_0 removes the (k.v)^2/k^4 part of h_00 at O(v^2) (standard PPN gauge).
- Read-off in the khronon (universe) rest frame, PPN gauge, linear in M: h_00 at v = 0 is 2U, U~ = 4 pi G_N M / k^2;
  h_ij = 2 gamma U delta_ij; h_0j = (4 pi G_N M)[a v_j/k^2 + b k_j (k.v)/k^4] with
  a = -(4 gamma + 4 + alpha1)/2 and b = 1 + alpha2 (from g_0j = -(1/2)(4gamma+3+alpha1-alpha2) V_j -
  (1/2)(1+alpha2) W_j, zeta1 = xi = 0), so alpha1 = -2a - 4 - 4 gamma and alpha2 = b - 1.

**Known answers, fixed before computing (all must pass before the target is read).**
- KA0 (GR, khronon sector off): G_N = G, gamma = 1, a = -4, b = 1, so alpha1 = alpha2 = 0.
- KA1 (khronometric, the same machinery with (1/4K) sqrt(-g)[R - lambda theta^2 + alpha a.a], lambda > 0, both free
  symbols): G_N = G/(1 - alpha/2), gamma = 1, alpha1 = -4 alpha, alpha2 = alpha(alpha(1 + 2 lambda) - lambda) /
  (lambda (2 - alpha)). These are the published khronometric values with beta_BPS = 0 (X15:"These match
  Blas-Pujolas-Sibiryakov's khronometric formulas"; DOOR11 quotes the same alpha2 for Einstein-aether with c13 = 0,
  c14 = alpha, c2 = lambda, from Oost, Mukohyama & Wang 2018). Exact symbolic equality (simplify to 0).
- KA2 (form B, source at rest, v = 0, raw stiffness s = gamma_L = K L*^2/2, mu_K = 0): the record's hedgehog,
  Phi = -GM/r + (GM/L*^2) r (A22 eq. 8), i.e. h_00~ = 2(4 pi G M/k^2 + 8 pi G M/(L*^2 k^4)), and Phi = Psi.

**Target (T1).** Form B moving at v != 0, beta = 0, s >= 0, mu_K >= 0, K free: solve; read gamma, alpha1, alpha2 and
the P-sector amplitudes. Residuals are the exact symbolic differences from the read values (0 if exact).

**Information rows (not the word).** T2: the khronometric of KA1 at lambda = 0 exactly (the beta -> 0 vs beta = 0
question). T3: form B with the C1 term beta > 0 if the machinery takes it without change (lambda = beta in the
khronometric map), compared with X15's formula.

**Twins (each must change the read values).** TW1: a planted shift coupling eps P_i d_t h_0i in form B's Lagrangian.
TW2: KA1's alpha2 compared against a planted alpha2 with the sign of lambda in the numerator flipped. A twin that
does not bite voids the word.

**Words.**
- `DERIVED DIRECTLY: alpha1 = ..., alpha2 = ...` with the residuals and the stated setting (linear order in M,
  stationary source, the hypotheses the setting needs, listed), if KA0, KA1, KA2 pass, T1 solves, and both twins bite.
- `NOT COMPLETED` with exactly where the calculation stops, otherwise.
- If completed: Lean theorems (exact rationals) comparing the derived alpha1 and alpha2 with the bounds of part A
  (alpha-hat1 interval, LLR interval, |alpha2| < 2.4e-7, |alpha-hat2| < 1.6e-9), each with a failing twin in a
  separate MUTATE file. Compiled with `cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_04/
  G9P1_preferred_frame_gate_hypotheses/<file>.lean`; that project is never edited; no sorry; one Lean process; free
  memory >= 20 % first.
- h2 word: **REMOVED** if DERIVED DIRECTLY gives alpha1 = alpha2 = 0 (within the bounds) in a setting no narrower
  than the record's claim; **REMOVED IN A STATED SETTING** if it does so under hypotheses the record does not state;
  **WEAKENS THE PASS** if the direct values lie outside a bound; **STILL ASSUMED** if NOT COMPLETED.

## D. RESULT.md

Per hypothesis REMOVED / REMOVED IN A STATED SETTING / STILL ASSUMED / WEAKENS THE PASS (how), per footing where it
matters (the alpha values here are a0-free; any a0- or L*-dependent remainder is given per footing). The word for
G9's certificate:
- `CERTIFIED` if all three are removed;
- `CERTIFIED UNDER STATED HYPOTHESES` (listing what remains) if none weakens the pass;
- `MISMATCH` if a published number or a direct value does not give the row's word.
A planted-error twin accompanies each numerical comparison.

## Compute

One process at a time, `caffeinate -i nice -n 17 python3 -I -B`, under 1.5 GB RSS. No downloads.
