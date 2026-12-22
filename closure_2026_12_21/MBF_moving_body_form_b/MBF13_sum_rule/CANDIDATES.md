# MBF13 CANDIDATES: the co-falling sum rule, checked step by step, and its consequences (open lane)

2026-12-22. Committed alone, before any script of this lane and before any number of this lane was computed.

**Contract.**
- `../FROZEN_CRITERIA_SUM_RULE_ADDENDUM.md` (local 78611373ba), committed alone and frozen.
- `../FROZEN_CRITERIA_SUM_RULE_ERRATUM_2026-12-22.md` (local 294aee6ebb), committed alone. It was received from the lead
  before this file, so both of its readings are planned here and it is not a departure.
- Where these two are silent, the earlier MBF addenda hold.

**Standing conditions.**
- Information only, mu_K = 0 only. P9 is not evaluated.
- No gate word moves; rows keep their grading; the hosted rows keep their static grading (Carl's decision 2026-12-05c).
- kappa = 1/2, 5.41 and L* are FITTED.
- Footings (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) are never pooled.
- The charge is cold dark energy, a gravitating field component, never a particle.
- Nothing here says the data favour the framework. README, STANDING, the flagship and the website are untouched.

**Compute.** Algebra (sympy), one Lean pair, and the record's own G12 scorer re-run on scaled inputs. At most one
process at a time, `nice -n 10`. No downloads. Nothing in any other lane's folder is edited or written.

**Record read before this file** (reading the record, not numbers of this lane): the addendum and erratum; MBF4
`RESULT.md`, `DEPARTURES.md`, `MBF4.lean`, `mbf4_equations.py`; MBF5 `DEPARTURES.md`; `RESULT_HOSTED.md`; the start
addendum A1-A4; `covariant_push_2026_10_22/V3_FULL_PICTURE.md` lines 25-60; MGR1's `g12_rule.py`, `g12_rule.out`,
`mgr1_core.py` and Carl's decisions 2026-12-21b and 2026-12-22; SWP1's `swp1.py`, `swp1_brooks_cut1.json` and
`swp1_g12_rule.out`; the MWB1 and LFL1 scorers (structure only); `FORM_B_SIX_RULES.md`; the rule-5 decision for
clusters; SYN15 `RESULT.md`; TTA1 `TTA1_INPUTS.md`; P5T1 `RESULT.md`; heads of the lanes listed under (b).

## S1. The sum rule, step by step (sympy `mbf13_sumrule.py`, Lean `MBF13.lean`)

Equations: V3_FULL_PICTURE lines 51-56 at mu_K = 0, with J_Y = mu - 1:
- 4 pi G rho_tau = div[(1 - mu) grad Xi];
- lap phi = 4 pi G (rho_b + rho_tau);
- charge D v/Dt = -grad phi + grad Xi; baryons D v/Dt = -grad phi.

| id | check | what it settles |
|---|---|---|
| C1 | (M_b + M_D) a = M_b g gives a = g M_b/(M_b + M_D) | step 1 algebra |
| C2 | for any Xi and any h(|grad Xi|^2): div(h grad Xi) d_i Xi = d_j T_ij, with T_ij = h d_iXi d_jXi - delta_ij H, H' = h/2 | the Xi force on a region is a surface integral, with no splitting into "host" and "self" parts (the hold equation is non-linear) |
| C3 | where grad Xi = grad phi (charge held, force-free), T^N(phi) - T^Xi(Xi) is the AQUAL stress tensor with mu = 1 - h | the force on everything inside a surface in a held region is an AQUAL stress flux |
| C4 | AQUAL flux at R+ = Newton flux - hold flux = 4 pi G (M_b + M_D) - 4 pi G M_D = 4 pi G M_b; the layer: jump of mu d_r Xi = -a.n, closed-surface integral 0 | the co-falling unit's AQUAL charge is M_b |
| C5 | first-order stress on a far sphere: dT_zj n_j = G0 [mu_e (I + L zz) grad dphi].n, L = dln mu/dln x at x_e; second order decays as S^-2 | force on the unit = (AQUAL charge) x g = M_b g, exactly, for any R and any carried share, if the outside is held |
| C6 | the far field of an AQUAL charge q in a uniform field (dphi = -K/sqrt(x^2 + y^2 + z^2/(1 + L))): AQUAL flux 4 pi K mu_e sqrt(1 + L), Newton flux 4 pi K (3 + 2L)/(3 sqrt(1 + L)) | the pull far beyond R |
| C7 | Gauss just outside R: monopole M_b + M_D (layer sigma_1 cos(theta) has zero net mass); the layer's dipole relative to the monopole | step 2 in the near zone |
| C8 | far zone: G_eff/G along the field 1/mu_e, across it 1/(mu_e sqrt(1 + L)), angle average (3 + 2L)/(3 mu_e (1 + L)); the left-behind charge's monopole M_b[(3 + 2L)/(3 mu_e (1 + L)) - B] | "the pull of the left-behind charge" (the addendum asks for it) |
| C9 | the product (G_eff/G)(A/g) = 1 for the near-zone monopole, any carried share; inside D at separation s <= R: (M_b + M_D(<s))/(M_b + M_D) <= 1 | step 3, and the inequality for pulls inside the carried sphere |
| C10 | law S at the edge (x^2 = y (1 + x)): (M_b + M_D)/M_b = 1/mu_e, so A = mu_e g; with the host's own law mu_e g = g_N | step 4 |
| C11 | the CF5 layer pulls the baryons at mu_e g for any R; momentum asks g/B(R); equal iff B(R) = 1/mu_e, i.e. R = r_t,law for the isolated profile (B(R) = 1/mu(x_iso(R)) is monotone) | any R, or only r_t,law? |
| C12 | rigid co-motion: if the layer's dipole p changes, the momentum carries dp/dt; d^2p/dt^2 = M_b g - (M_b + M_D) mu_e g | the cost of dropping rigidity |
| C13 | not held: if the host pulls the carried charge as it pulls the baryons, a = g and the product is B | whether the cancellation needs a held host |

**Conditions to be stated beside the word** (checked, not assumed): uniform host field over the unit (no tides); the
charge outside the carried sphere held in the host clock (Xi - phi = const, at rest in the host frame, so it carries no
momentum); the carried charge (inside R and the layer) moving rigidly with the baryons, steady; mu_K = 0; weak field.

**Word rule (frozen now).**
- **SUM-RULE-HOLDS** if C1, C4, C5, C7, C9 and C10 pass. The conditions and the sizes from C6, C8, C11 and C12 are
  printed beside the word.
- **SUM-RULE-FAILS** if any of those fails under the conditions the statement names. The failing step and the
  breaking term are given.
- Step 2 as written sets aside the charge left behind outside R. So the near-zone monopole (C7) is what step 2 is
  checked against. The far-zone pull (C8) is printed beside the word as the left-behind term; it cannot turn the word.

**Lean (`MBF13.lean`, positivity hypotheses visible).**
- the fall rate from (M_b + M_D) A = M_b g;
- the product equal to 1 with G_eff = G (M_b + M_D)/M_b;
- A = mu_e g given (M_b + M_D)/M_b = 1/mu_e;
- A = g_N given mu_e g = g_N (the AQUAL relation as a hypothesis);
- the inside inequality (C9);
- the equal-body and small-near-large relative accelerations of (b);
- the far-zone along-field product 1/(mu_e B), equal to 1 iff B = 1/mu_e;
- the C5 linear-stress identity as a ring identity;
- word arithmetic for (a) from the printed numbers.

`MBF13_MUTATE.lean` alters the statements (host pull on the charge, product B, A = g, wrong inequality direction,
wrong words). Every altered statement must fail. Compile from `fable_independent_2026/lean_2026` with
`nice -n 10 lake env lean`; outputs in `compile.txt` and `compile_MUTATE.txt`; no sorry; axioms printed.

## S2. Consequences (each POST HOC; record numbers only; nothing graded that is not already graded)

### (a) Stars and the wide-binary door (`mbf13_g12.py`)

**The scorer.**
- `g12_rule.py` is copied byte-identical into this folder (sha256 checked against MGR1's file).
- MGR1's `mgr1_core.py` is imported read-only from its folder; it writes nothing on import. The copy's `__main__` is
  not run.
- Outputs go to this folder only. MGR1's files are never edited.

**The scaling.** Only the framework's in-plane model "RMv" of the sealed CFG553 object changes:
- `curve_at_s` is multiplied by the speed factor k(R);
- the bands of the speed rows (P2_Vc_R0, P2_V20, P5_V30..V60, P5_mean_30_60 and the two "_sph(added)" rows) are
  multiplied by k at the row's radius (for the mean, by the ratio of the means of k V and V over 30-60 kpc on the P5
  grid, per s);
- the slope bands are shifted by the log-log slope of k over the row's range (zero for constant k);
- the vertical rows are left unscaled (no G12 vote reads them);
- the predicted halos (LFL1), the fitted NFW and the data are not touched.

**The B values, per footing.**

| label | B | speed factor k |
|---|---|---|
| B_min, literal frozen line | 1.0425 / 1.0601 | B^(-1/2) |
| B_min, corrected (erratum; POST HOC) | gamma_v^2 = 1.0425^2 / 1.0601^2 | 1/gamma_v |
| static-state share 1 + Q_EFE/M_b | 1.27 / 1.22 canonical, 1.32 / 1.26 alt (graded / measured field at the Sun, MBF4 `RESULT.md` line 214; flagged: Sun-place values carried to every radius) | B^(-1/2) |
| 1/mu_e, per radius | 1/mu(x), x = V_RMv(R)^2/(R a0), from each s-curve | sqrt(mu) |
| 1/mu_e, Sun place | from 1.778e-10 (graded) and 2.32e-10 (measured), information | B^(-1/2) |

**Measurement lists.**
- L1: `g12_rule.published()`, the record scorer's own four files.
- L2: L1 plus SWP1's three Brooks et al. cut files, the basis of Carl's decision of 2026-12-22.
- L2 is primary because it is the record's present state; L1 is printed.

**Control.** At B = 1 the copy must reproduce the record:
- L1: NOT DECIDED on both footings (`g12_rule.out`);
- L2: NOT DECIDED canonical and FAILS alt (`swp1_g12_rule.out`), with the same votes.

If the control fails, (a) is NOT EVALUABLE.

**Drops.** V_RMv(R) (1 - k) is printed at R0 = 8.122 kpc and at 15, 20, 22, 27.5, 30, 40, 50 and 60 kpc, as the range
over the five sealed s-curves, for every B.

**Door word per footing (frozen now, before any number).**
- **DOOR-SHUT-BY-SUM-RULE** if, at B_min, the scorer on L2 has a row that goes against form B under rule 1 of Carl's
  decision 2026-12-21b (every published vote on it against) and that row does not go against at B = 1. A whole curve
  that votes against at gap <= -9 also counts. In words: the drop itself creates a vote against.
- **DOOR-OPEN** otherwise, with the gap: every row's distance of the measured value from the scaled form B band, in
  sigma, against the line of 3; and Monari's whole-curve gap (independent points plus the paper's 3 km/s for streaming,
  the record's information line) against -9.
- **NOT EVALUABLE** if the scorer cannot run or the control fails.

The word is given for the literal line and for the corrected identification separately, and never merged. Also printed:
- the scorer's word at each B;
- each individual new vote against, and any vote that stops being against;
- the same for L1;
- per the erratum, the gap at each R0 of the set the scorer carries (8.122, 8.178, 8.275, 8.34 and the paper's own),
  as information. If the word differs across the set, that is said plainly. No new word.

The addendum's claim that a larger B shuts the door for every CONSISTENT reading is checked by running the larger B
values, not assumed. A row where form B sits above the data can move the other way.

**One-line question.** Answered from C9 and the scorer runs.

**Record search.** Any datum on the Galactic kinematics of wide-binary centres of mass against single stars:
- terms: asymmetric drift, v_phi, Galactic rotation or velocity with binaries or pairs, centre of mass with
  Galactic motion, single stars, field stars;
- places: closure lanes, DR4 lanes, the WBC lanes, STANDING and README;
- the answer is stated either way.

### (b) Galaxies (sympy, Lean)

Derive the relative acceleration of two co-falling bodies at separation d:
- for equal bodies;
- for a small body near a large one, A = (G M_L/d^2) B_L/B_s, and the case where the small body sits at its own
  r_t,law inside the large body's isolated region (B_s = B_L(d));
- in the near zone (monopole) and in the far zone (C8 along and across the field).

The conditions are stated, including whether each body's field is held at the other's place.

Record items, listed with file and line and not graded:
- groups: GQS1 (form B's group dispersion), card rows 17 and 18 (G13d), GO1, GO2, DGA1, FCG1;
- satellites: KSD1, SAT1, RB2, row 36, RBS1 (frozen criteria only);
- the Local Group: RB36, LGJ1; a timing-argument lane is searched for;
- the Bullet: G13c;
- SYN15, cited as information.

### (c) A progenitor on its stream

Derive the drift for stripped shed stars (B_star = 1) and for co-falling shed stars (B_star = 1/mu_e):
- the differential acceleration g (1/B_star - 1/B_prog);
- on a circular orbit, the angular drift between the progenitor and the stream, and its sign.

Word: STREAM-DATUM-ON-RECORD or STREAM-DATUM-NOT-IN-RECORD. Read from the record as found before this file:
- the record holds published leading / trailing tail counts (`closure_2026_12_07/TTA1_tidal_tail_asymmetry/
  TTA1_INPUTS.md`, open clusters lines 17-20 and Pal 5 lines 54-56). They say where the stars a progenitor has lost
  sit along the track relative to it.
- They are read as the datum on the progenitor's place relative to its stream, and what they say is stated.
- Nothing is graded; no tail model is run.
- A cross-track offset of a progenitor from its stream track is searched for separately, and the answer is stated.

### (d) Rule 5

- Quote `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md` line 26 verbatim. Compare it with "a
  body's own extra pull and its host's extra pull never both act on it", read at mu_K = 0, weak field, R = r_t,law.
- Word: SAME / SPECIAL-CASE / UNRELATED / IN-CONFLICT. "Derived" is never said unless the texts match.
- Nothing is changed.

### (e) The link

State:
- the link: at mu_K = 0 a law-following rotation curve needs tracers that carry no charge of their own, and stripped
  stars have Newtonian wide binaries and a Newtonian Solar System without a screen length;
- the fitted-number count per fold reading (single-stream, multi-stream), from MBF4 H5e and `RESULT_HOSTED.md`
  section 4, with the link applied;
- the costs, with record numbers: the dwarfs (H5d), Pal 3 (H5c; SHO31's Pal 3 numbers), the DR4 wide-binary reading
  (H5a).

Nothing is adopted.

## Mutations (`MBF13_MUTATE=1`, separate `*_MUTATE.*` outputs)

- **`mbf13_sumrule.py`:** the host's pull acts on the carried charge too (external force (M_b + M_D) g). C1, C9 and
  C13's held check must fail; the script exits 1.
- **`mbf13_g12.py`:** the framework curve is scaled by B^(+1/2) in place of B^(-1/2). The check that the patched band
  equals the unpatched band times k must fail; the script exits 1.

## Commits

1. This file, alone.
2. Scripts, outputs and the Lean pair (explicit paths in this folder).
3. `RESULT.md` and `DEPARTURES.md`.

Each commit uses explicit paths. Nothing is pushed. Each is scanned for home paths, user names, emails and GitHub
URLs before it is made.
