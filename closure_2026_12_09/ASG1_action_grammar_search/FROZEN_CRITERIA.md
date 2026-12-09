# ASG1 FROZEN CRITERIA: a brute-force search over ACTIONS, with the gates as fitness

> Committed ALONE, before any script, any run and any number of this lane. Changes after this commit go in an
> append-only `DEPARTURES.md`, each entry committed alone before it is used, saying which numbers had been seen.
>
> **Every output of this lane carries these lines:** a null applies only to this grammar, these grids and these
> graders. A member that reads well is a member of a grammar, not a theory. kappa = 1/2 and 5.41 FITTED. a0 = c H0 /
> 5.79 on both footings (canonical 9.3603e-11, alt 1.1312e-10 m s^-2), never pooled. Form B, rule 6 and P9 stay
> ADOPTED. Adopts nothing; changes no gate word (that is Carl's decision). No network fetch of any kind.

Lane folder F = `closure_2026_12_09/ASG1_action_grammar_search/`. Lane id checked free 2026-12-09 (`git log --all`,
grep of every `*.md`: no ASG1). Opened on Carl's word "Both" (answering whether to run the HaliFlow brute-force
technique over actions rather than formulas).

## 0. Question, and what is already on the record (not blind)

Is there an action, built from a small fixed grammar of field terms, whose static weak-field limit is the law
nu = 1/2 + sqrt(1/4 + 1/y) (y = g_N/a0; the formula as written in FRZ1's CLOSURE_SHEET section 1 and FORM6 rule 4,
g^2/(a0 + g) = g_N), which is healthy, has c_T = c, and reads a better gate tally than form B (10 PASSES / 5 FAILS /
2 NOT DECIDED per footing, FRZ1 CLOSURE_SHEET)?

Read before writing, and NOT repeated here:
- AFS1 (formula search, 1.13e9 expressions per run): NO HIT IN THIS GRAMMAR; G0, G1, G4, G5, G8, G9, G14 NOT
  COMPUTABLE FROM A FORMULA. This lane exists to make those rows gradable.
- ARA3 (12-03): seven FAMILIES of completions (K kernel shape, S fixed screen, B modified inertia, A isotropic EF,
  N khronon non-stationary, E distance screens, F two fields / AeST-TeVeS limit), one by one; none passes G0-G15.
- PA6 (Path A, 115 genomes): dark media, not the law's carriers; its Tier-0 graders (sympy effective-metric speeds,
  ghost sign, light-metric GW factor) are reused here from pinned source.
- JGS1 (1,509,789 screen x edge members per footing): NO MEMBER PASSES; best 10/5/2 = form B itself. Its committed
  per-length / per-T* class words (`jgs1_grade.json`, `class_words`, `edge_words`) are the static graders reused here.
- NOGO2 (theorems): tide key => ghost in C5; density/trace key => cold-sheet growth in generalised QUMOND; value key
  reach <= r_M sqrt(alpha/2) (17.8 AU canonical). SFR1: smooth length filter lifted into C5 is UNSTABLE (unbounded).
  GMA1 (C5 ghost), GQS1/KT40 (cold-sheet), HSK1 (value key HEALTHY, ROWS FAIL), TWA1 (tidal-screen actions: G8c
  UNBOUNDED), RGT2 (Gaussian filter: G2 and G6 trade places), ARA1 (relativistic inventory: AeST row v9 fails the
  quadrupole and the preferred-frame bound; RAQUAL fails lensing; TeVeS fails the GW speed).
- FORM6 section 3 / JCL1: in form B's carrier the law's halo IS the clock's charge; the action's own flow delivers 1-7 %
  (2-12 % seeded) of it, so rule 6 is drawn, not delivered (G0b FAILS).

**What is new here:** not a new family, but the cross product of carriers x kinetic functions x timelike extensions x
screen keys x scales x aether couplings x cold sector x layout x coupling sign, enumerated member by member, every
member pushed through the same automatic funnel, so that combinations no lane graded (e.g. a k-essence carrier with a
tide, density or value key; a two-variable length screen in each carrier; form B's carrier with every length on JGS1's
grid) get a word.

**By-hand guess, written before any code:** NO MEMBER BEATS FORM B IN THIS GRAMMAR on both footings; TIES only for
form B's own carrier with a step length between Pal 4's line (21.68 / 22.85 pc) and 272.6 pc, with rule 6 and the cold
share, relativistic rows carried from form B. Reason expected: (a) the cold share is needed for G14, and in every
carrier the law at galaxy scale plus the cold share needs an imposed layout (G0b FAILS) or double-counts (filter (i)
kills); (b) G2 needs a healthy kAU screen, which no key in this grammar supplies (NOGO2); (c) G10c, G11a, G13a are
pinned by the law itself.

## 1. The grammar (frozen)

A member is one value on every axis below. Axes that do not apply to a carrier take the single value `na`.

| axis | values | count |
|---|---|---|
| C, carrier (how the law's field is completed) | K: covariant k-essence scalar, conformal matter coupling (RAQUAL type); D: scalar + unit vector, disformal matter metric (TeVeS type); Q: khronon / aether-frame QUMOND (C5, form B's carrier v3s + Pi^6 + P9); A: aether vector + scalar with c_T = c built in (AeST type); N: non-relativistic only (QUMOND with auxiliary field, no covariant completion) | 5 |
| F, kinetic / interpolating function | simple mu = x/(1+x) (inverse of the law's nu); standard n = 2 (mu = x/sqrt(1+x^2)); exp (nu = 1/(1 - exp(-sqrt y)), McGaugh's, NOT the law); deep (mu = x everywhere); simple with flipped sign (mutant, mu -> -mu) | 5 |
| E, timelike extension of F (K and D only) | even F(-z) = F(z); odd F(-z) = -F(z); Newtonian branch F(z) = z for z < 0 | 3 (K, D); na otherwise |
| S, screen key and shape | none; Lstep (form B's: Newtonian inside L of each body); Tstep (TWR1's tide 2GM/r^3 + T_host > T*); Ls Gaussian filter (SFA1 / RGT2); Ts smooth tide S = 1/(1 + (T/T*)^n), n in {0.7, 1} (TSS1 / SGS1); R density key (4 pi G rho > T*, step); Gk gradient key (|g_N| > g*, step); V value key (HSK-A, alpha); LG two-variable step (length L_hi where the external field >= g*, L_lo below: JGS1's two-length family) | 9 kinds |
| scale | Lstep: JGS1's 80 lengths (k0-k76, 21.68 pc, 22.85 pc, 25 pc); Tstep and R: JGS1's 33 T* (10^(k/8), k = -216..-184); Ls: l = 6.978 kAU (RGT2, the only graded point); Ts: n 0.7 at T* in {4.22e-26, 5.62e-26} and n 1 at T* {3.65e-26, 4.22e-26} canonical / {2.98e-26, 3.16e-26} alt (SGS1, TSS1 addendum); Gk: JGS1's 10 g*; V: alpha in {1e-7, 1e-6, 1e-5}; LG: JGS1's 81 x 81 x 10 = 65,610 (the 65,610 two-length members, L_hi != L_lo or not, as JGS1 enumerated them) | per kind |
| W, aether couplings (Q and A only) | (c13, c14) in {0, 1e-3} x {0, 1e-6, 1e-3}, c1 = -c3 so alpha1 = -4 c14 exactly when c13 = 0 | 6 (Q, A); na otherwise |
| X, cold sector and layout | none; share 5.41 x baryons with rules 5 + 6 imposed (form B); share 5.41 with action-only layout | 3 |
| s, matter-coupling sign | +1; -1 (mutant) | 2 |

Members are counted with multiplicity (an axis value with no effect on a carrier is not collapsed; `na` axes have
one value). The script prints the total before any filter. Expected order: a few times 1e7 per footing.

**Planted members (controls, section 5):** form B = (Q, simple, Lstep 25 pc, W (0,0), X rules 5 + 6, s +1);
AQUAL / RAQUAL = (K, simple, E Newtonian branch, S none, X none, s +1).

## 2. The funnel, cheapest first, in this order. A member stops at the first filter it fails.

**(i) Static weak-field limit reproduces the law.** Test set (computed, no data): Plummer spheres of baryonic mass
M_b in {1e7, 1e8, 1e9, 1e10, 1e11} Msun, scale a = 2 kpc (M_b / 1e10 Msun)^(1/3), at 40 radii log-spaced 0.3-100 kpc,
no external field. Spherical static solve per carrier: AQUAL-type carriers (K, D, A) solve mu_F(g/a0) g = s g_N; QUMOND-
type (Q, N) give g = nu_F(g_N/a0) g_N, sign s on the phantom term. The screen multiplies the phantom part:
g = g_N + S (g_law-member - g_N), with S evaluated from the key at each test point (Lstep: r < L screened; Tstep: 2 G
M(<r)/r^3 + T_host > T*; R: 4 pi G rho(r) > T*; Gk: g_N > g*; V: r < r_M(M_b) sqrt(alpha/2) (NOGO2 theorem 3);
Ls: Gaussian filter factor at r, l; Ts: smooth formula; LG: L_lo, since g_e = 0). Cold sector: rules 5 + 6 impose the
law's own halo (the law holds by rule); action-only layout: in Q the charge delivered is at most 12 % of the law's halo
(FORM6 section 3, the seeded upper end), so the phantom is scaled by f_c <= 0.12; in K, D, A, N a separately
clustering cold field adds mass M_c(<r) >= 0.01 x 5.41 M_b(<r) (one per cent of the share; the record's X6 double
counting, stated as a lower bound). **Line: |g / g_law - 1| <= 1e-3 at every test point, both footings.** g_law uses
the law's nu at the footing's a0.

**(ii) Health** (the computable stand-in for G0a's well-posedness and G8). Criterion B, the one form B's G8 was graded
on: H1 no ghost (kinetic matrix positive), H2 no gradient instability (spatial symbol positive), H3 Hamiltonian bounded
below (no negative-norm direction of the coupled system and no unbounded growth). Light-cone criterion A
(subluminal, c^2 <= 1) is computed and printed beside, never a kill, as for form B. Backgrounds: B_deep (spacelike,
X = 1e-6 and 1e-2 in a0 units), B_SS (spacelike, X = 1e8, the Solar System), B_FRW (timelike, X = 1e-6, 1e-2, 1, 1e2;
K and D only, through E). Pieces:
- carrier kinetic part (K, D): PA6's `speeds` / `t0_scalar` (pinned source, exec'd), P(X) = -F(-2X) with F'(z) =
  mu_F(sqrt z) extended by E: H1 = P_X > 0, H2 = (P_X + 2 X P_XX)/P_X > 0 on every background.
- carrier kinetic part (Q, A, N): no new computation. Q with S none or Lstep: record (SFR1: kinetic form congruent to
  unscreened QUMOND's, no ghost, growth bounded without filter; form B's G8 PASSES by criterion B, H2N5). A: record
  cell NOT EVALUATED here, passes (ii) provisionally (counted separately). N: H1-H3 on the static energy only.
- the key's own second variation (all carriers that write the key into the field energy, i.e. every carrier with a
  key), on the record's media M1 sheet / filament / sphere (rho = T*/(4 pi G) for T* keys; n_H2 5e2-3e4 cm^-3 for the
  density key's range), the binary shell and the Solar System at the screen's half point: N(q) = (1/2) d^2 S(K(H + e n
  n))/de^2 per unit W on rank-one, cylindrical and isotropic jets, numeric second derivative, sign convention of NOGO2
  theorem 2 (N > 0 is growth; validated by reproducing NOGO2's M1 rows). Value key: no H-dependence, N = 0 (HSK1).
  Gradient key: QUMOND well-posedness of nu_eff(y) = 1 + S(y)(nu(y) - 1): d(nu_eff y)/dy > 0 on y in [1e-6, 1e8].
  Steps are graded as the record grades them: Lstep in Q by form B's record; Tstep / Ts in Q by NOGO2 theorem 1 / GMA1
  (GHOST); Ls in Q by SFR1 (UNSTABLE); keys in K, D, A, N by the jet computation above. LG: its length part as Lstep,
  its field switch as a gradient key.
- sign mutant s = -1 and F flipped: H1 by the same code.
A member with any H1-H3 failure on any background stops here. A member that passes only because a piece is NOT
EVALUATED is counted as "passes (ii) provisionally" and can never read better than NOT GRADED on G8.

**(iii) GW speed.** Line |c_T/c - 1| <= 1e-15 (GW170817). Q, A: c_T^2 = 1/(1 - c13). K, N: c_T = c (tensor sector
untouched; N has none, so G4 NOT GRADED for N and N stops being able to tie). D: photons on the disformal metric,
gravitons on the Einstein metric; |dv/c| >= 2 |phi_s| with phi_s the law's phantom potential along a 40 Mpc path,
reusing PA6's light-metric construction (KA0c, factor 5.4e6 of the 1.7 s window).

**(iv) Gate card** for every member that passes (i)-(iii), each row from a grader already on the record:

| row | how, for a member |
|---|---|
| G0 | G0a PASSES if C in {K, D, Q, A} and the key has a covariant writing graded on record or here (none, Lstep in Q, Tstep/Ts in Q (TWA1), Ls in Q (SFR1)), else NOT GRADED; N FAILS (no covariant action). G0b FAILS when X imposes rules 5 + 6; with X none or action-only there is nothing to derive. G0 = worst. |
| G1, G3 (Sun), G2 (wide binaries, registered reading R; Newton reading N beside), G6 (Pal 4), G10a (SPARC) | JGS1's committed `class_words` at the member's effective length per class (Lstep: L; Tstep: the T* label; LG: JGS1's own `assign` by class field bracket; V: L_eff = r_M(M_class) sqrt(alpha/2); Gk: L_eff = sqrt(G M_class / g*); R: unscreened in vacuum, label "0" for Sun, WB, P4); effective lengths are mapped down to the nearest JGS1 label (less screening). Class masses: Sun 1 Msun, binaries 1.5 Msun, Pal 4 3e4 Msun (stated; sensitivity x/÷ 3 printed). Ls: RGT2's committed words at l = 6.978 kAU. Ts: SGS1 / TSS1 addendum words (template meets G1, G2, G3; G6 tidal: FAILS as JGS1's tidal members). |
| G4 | (iii)'s number. |
| G5 | K: FAILS (conformal coupling only; no extra lensing, PA3's shortfall as PA6 T0.lens). D, A: PASSES as built (lensing metric carries the scalar); Q: V3W record (slip <= 5.9e-15) for none / Lstep, SFR1 / TWA1 records for Ls / Tstep / Ts; N: NOT GRADED. |
| G7 | PASSES for every member (fields only; the cold share is a field component, as form B). |
| G8 | (ii)'s word (PASSES only if H1-H3 computed or recorded PASSES; provisional -> NOT GRADED). |
| G9 | Q: |alpha1| = 4 c14 against the record's line 1e-4 (c14 = 0: AX1's leaf tilt, PASSES); A: ARA1 row A6 FAILS (preferred frame); K: PASSES (no preferred frame); D: NOT GRADED; N: NOT GRADED. |
| G10 | G10a as above; G10c FAILS for every member that passes (i) (HUD radii >> every screen length; JGS1). G10 = worst. |
| G11 | FAILS: G11a fails for every edge and layout on JGS1's `edge_words` and FBR1; with X none or action-only the bare law's layout is KRR1's, also FAILS (AFS1). |
| G12 | PASSES if (i) passes and every effective length <= 272.6 pc (JGS1's size bound on LFL1). |
| G13 | FAILS (G13a; ZN4 / RTG13 / KLC1 / JGS1 bound). |
| G14 | PASSES if X carries the share 5.41 (fitted to the CMB, CJ1); FAILS with X none (PA6 T1.cold: no cold component). |
| G15 | NOT DECIDED (data label). |
| G16 | NOT DECIDED (Carl's decision 12-07n), for every member with lengths <= 272.6 pc; else NOT GRADED. |

A parent row FAILS if any sub-row FAILS. Tally = (PASSES, FAILS, NOT DECIDED, NOT GRADED) over the seventeen rows.

## 3. Benchmark and words (per footing, never pooled)

- **BEATS FORM B:** some member reads PASSES >= 11 with FAILS <= 5 and NOT GRADED = 0. Printed beside, pre-registered:
  "(by deletion)" if the extra pass comes only from dropping an imposed rule (X none or action-only) and some sub-row
  under an already-failing parent gets worse; "(by addition)" otherwise.
- **TIES:** no member beats, and some member other than form B itself reads exactly 10 / 5 / 2 / 0. Members whose
  relativistic rows are carried from form B (Q, Lstep at L != 25 pc) are marked "carried".
- **NO MEMBER BEATS FORM B IN THIS GRAMMAR:** otherwise.
A gate card is written for every member that beats or ties; ties are grouped by identical seventeen-word rows.

## 4. Funnel report

Counts per footing: total; stopped at (i), (ii), (iii); passed (ii) provisionally; graded at (iv); per carrier; best
tally per carrier; rows that pass for no member; which axis killed what (top reasons).

## 5. Controls (all must pass, else the lane word is NOT EVALUABLE and the reading is printed beside)

- K0-formB: the planted form B reaches (iv) and reads FRZ1's seventeen words, 10 / 5 / 2 / 0, both footings.
- K0-AQUAL: the planted AQUAL passes (i) exactly (max |g/g_law - 1| <= 1e-12), passes H1-H2 on every background
  (criterion A fails beside: c^2 = 2 along the gradient in the deep regime, PA6's K_formula), G4 PASSES, and reads G1
  FAILS (JGS1 label "0": Q2 6.06 / x Park), G3 FAILS, G5 FAILS, G14 FAILS.
- K-filters (each filter must kill a known case): F standard and exp killed at (i); deep killed at (i); flipped sign
  killed at (i) or (ii); c13 = 1e-3 killed at (iii); D killed at (iii); Tstep in Q killed at (ii) (GMA1); R in K killed
  at (ii) (sheet); action-only layout in Q killed at (i).
- K-NOGO2: the jet engine reproduces NOGO2's M1 rows N(1), N(1/2) to relative 1e-6 at all four T*.
- K-PA6: PA6's known answers through the exec'd source (k-essence c_s^2 = (1+X)/(1+3X); P = X - X^2/2 superluminal).
- MUTATE (`--mutate`): form B's Lstep inverted (screen OUTSIDE L, JGS1's mutant) must make K0-formB fail.
- Lean: `ASG1.lean` certifies the tallies, the funnel arithmetic and the verdict word per footing (exit 0);
  `ASG1_MUTATE.lean` (a member planted at 11 / 4 / 2 / 0) must fail (exit 1).

## 6. Compute

One process, `nice -n 17`, `caffeinate -i`, OMP_NUM_THREADS = 1, at most 6 workers at 2 GB if parallelised (not
planned). Checkpoint on SIGTERM (per carrier block). Watchdog: pause if free memory < 20 % or free disk < 157 GB. Not
started while a 1024^3 run is live. Wall budget 10 h. Outputs under F; nothing large committed; logs grepped for home
paths and usernames before any commit.

## 7. Rules

Adopts nothing; changes no gate word. Verify a fail as hard as a win. No network fetch. "Carl's", never "owner".
Commits with explicit paths only; no history rewrite.
