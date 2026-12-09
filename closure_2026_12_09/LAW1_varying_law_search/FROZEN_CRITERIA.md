# LAW1 — varying-law search: frozen criteria (2026-12-09)

Committed ALONE, before any LAW1 code or number exists. Anything decided later goes in DEPARTURES.md with a
statement of whether any LAW1 grade number had been seen.

**Carl's decision (2026-12-09, typed in chat): "Yes, let the law vary".** This lane, and only this lane, may let the
interpolation nu depend on more than y = g_N / a0. That breaks the 12-08 core rule for LAW1 only. **Nothing is
adopted; form B stays the record until Carl dates an adoption. No gate word changes.** kappa = 1/2 and 5.41 stay
FITTED. Footings (canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m s^-2) are graded separately and never pooled.

## 0. What was read before this file (no LAW1 number exists yet)

Read: NOGO2 REPORT (theorems 1-3), MUT1 `mut1_core.py` (genome, graders, `evaluate`, its 11/4/2 seed in the run
log), ASG1 / SRF2 / HLD1 / RAW10 hand-overs, HLD1 FROZEN_CRITERIA sections 3-5, MASTER_SCREEN REPORT (its T-key
band passes G10c's five words with the host tide excluded and is blind, 4/5, with T_HOST included; T-key and DR4
bins never co-occur), MASTER_SCREEN `G10cHarness` and `ms_common.G10C`, RHI_MEASURE `q_table.csv` header and two
rows, `raw10_table.csv` header and one row, RAW_CUBE's corrected AGC 114905 numbers (Delta -0.837 canonical /
-0.876 alt at i = 25 +- 4 deg, V = 23.7 km/s at 9.9 kpc; the brief's -1.40 / -1.44 is the superseded D10 reading).
No LAW1 member has been graded.

## 1. The grammar (typed; only forced constants G, c, a0, H0, Sigma_0 = a0/(2 pi G))

Every member is form-B's law times a key factor on the phantom:

    nu(y, X) = 1 + S_seed * S_X(X) * (nu_B(y) - 1),     nu_B(y) = 1/2 + sqrt(1/4 + 1/y)

S_seed is the seed's screen (form B's 25 pc body step, or MUT1's 11/4/2 switched erf screen, exactly as MUT1 writes
it). S_X is the new part, a product of at most two factors h(log10 X; X*, shape, sense), with

- **shapes:** MUT1's `h_shape` set {step, erf, pow, cedge, logramp, gk} plus MASTER_SCREEN's notch
  `1 - A exp[-(ln(X/Xn)/w)^2]`; **sense:** law ON above X* ("rising") or ON below X* ("falling");
- **amplitude cap:** S_X in [0, A_max], A_max in {1, 1.5, 2, 3} (A_max > 1 lets the law be enhanced somewhere);
- **thresholds:** X* on a 0.05-dex grid spanning the union of every sampled class's X +- 1 dex; widths / slopes on
  MUT1's PAR_RANGE grids.

**Keys X (each unit-free, each computable from the action's own fields):**

| tag | X | carrier field | row value |
|---|---|---|---|
| Ky | y = |grad Phi_N| / a0 (gradient key; Sigma/Sigma_0 at the disc edge = 2y, so the surface-density key is this key) | Phi_N | g_self / a0 |
| KT | T c^2 / a0^2, T = tide invariant of Phi_N (D D Phi_N); the mean-enclosed-density key 4 pi G rho_bar = 1.5 T is this key | D D Phi_N | 2 g_self / R |
| KT+ | the same with the record's host tide added (T + T_HOST, T_HOST = 9.0786e-30 s^-2) — the action's total invariant | | |
| KP | Phi_N / c^2, own depth (value key; Phi_N = 0 at infinity) = y a0 R / c^2 | Phi_N value | |
| Kr | local baryon density 4 pi G rho c^2 / a0^2 (trace key) | rho | (vacuum: 0) |
| Ke | g_ext / a0 | external field | class values only (HUD 0.015 a0, bracket 0.010-0.020; SPARC the record's GE["SP"]) |
| Kg | gas fraction M_gas / M_b | **diagnostic only** (see section 3) | |
| Ks | sigma / V_rot (kinetic invariant) | none in any carrier on record | NOT EVALUABLE |

Two-factor products may mix keys (e.g. Ky x KT, which spans KP since KP x KT = 2 y^2 at the row level).
Fitted constants N = (number of X*, A, w, m, A_max != 1) are counted and reported on the card; each one fitted counts
against the member in the ranking (tie-break: fewer fitted constants first).

**Search:** exhaustive grid over (key(s), shape, sense, X*, width, A_max) for one factor; for two factors, the top
2,000 one-factor members per key by the stage-A score crossed pairwise, then MUT1-style mutation (log-normal steps on
X* and width, shape swap, sense flip) for 40 generations, population 200, seeds 20261209 / 20261210.

## 2. The funnel (ordered, cheapest first; a member stops at its first failure)

- **(a) typing/units.** X must be built from SI row quantities and forced constants only; the code computes every X
  from SI (kg, m, s) and asserts that rescaling the units of the inputs (mass x 10, length x 10, time x 10, applied
  consistently to every quantity and constant) leaves X unchanged to 1e-12.
- **(b) static law on SPARC + HUDs** (the record's G10c harness, `MASTER_SCREEN/ms_harness.G10cHarness` with
  `ms_common.G10C`, re-used read-only; canonical from `q_table.csv`; alt rows built from the same table with
  D_alt = D_can + log10(nu_B(y_can) / nu_B(y_alt)), y = g_self / a0, the row's EFE kept as in the table): **the five
  words** — 105 median D' >= -0.10; SPARC all / faint / gas-rich medians inside (-0.034, +0.031) / (-0.235, +0.032) /
  (-0.078, +0.084); rms of the injected displacement over SPARC <= 0.0344 dex (this is also the G10a faithful-row
  line). D' = D + log10(nu / nu') at the row. Readings: KT primary as the record defines it (host excluded); KT+ is
  red-team line R4 below.
- **(c) health H1-H3**, by carrier:
  - Q (khronon/QUMOND, the seed's carrier): a factor keyed on D D Phi (KT, Kr-as-tide) is ghost-free only if its
    profile has s' >= 0 **and** s'' >= 0 in its key at every sampled value (NOGO2 theorem 1: the symbol at
    sin^2 theta = 2/3 carries the sign of s', at theta = 0 the sign of s''). Checked numerically on the member's own
    profile; a bounded non-constant profile cannot satisfy both everywhere (stated as a lemma and certified in Lean).
    Trace/density keys: MUT1's jet engine (`jet_member`) on the member's own profile with its sense; NOGO2 theorem 2 sign.
    A local-density key vanishes in vacuum (rho = 0) and is graded with S_X(0) at vacuum points.
    Gradient key Ky: MUT1's `gf_wellposed` (d(nu' y)/dy > 0 for all y) — the khronon symbol for Gf is NOT
    EVALUATED on the record, so G8 = NOT GRADED for any Ky member (as MUT1 rules).
    Value key KP: health per NOGO2's remark (no sheet term); but Phi_N's zero point is set by all matter including
    large-scale structure (|Phi_LSS|/c^2 ~ 1e-5): the row's own depth is not the action's value; KP rows are graded
    with own depth (primary) and the KP member is marked "environment-dominated, NOT EVALUABLE per row" on the card.
  - K, D, A carriers: MUT1's `health` unchanged.
- **(d) c_T:** MUT1's `gw_dev` line 1e-15, unchanged.
- **(e) solar system:** MUT1's `sun_grade` (G1 Park Q2, G3 planets + PPN line) with S_X applied at each point's own X.
- **(f) CMB / G7 / G14:** MUT1's rules unchanged (cold-sector X decides; S_X = 1 at cosmological background is
  checked: X at the background must sit where S_X = 1 to 1e-3, else G7 and G14 are NOT GRADED).
- **(g) full card:** MUT1's `evaluate` with `S_member` wrapped so S_X multiplies at every gate's own points; the G10
  row is no longer hard-coded: G10 = worst(G10a, G10b, G10c, G10d) with G10a and G10c from (b) and G10b, G10d carried
  from the record only if S_X = 1 to 1e-3 at every SPARC row (else NOT GRADED). G11 and G13: MUT1's rule (FAILS
  unless charge); a member with S_X != 1 to 1e-3 anywhere in the lensing / cluster range (0.03-3 Mpc around 1e10-1e15
  Msun) and A_max > 1 is NOT GRADED there (no harness on record takes a radial law change). With A_max = 1 (S_X <= 1)
  G11a and G13a stay FAILS: both record fails are predictions **below** the data, and S_X <= 1 can only lower them
  (monotonicity, stated, not a fit).
- **(h) hold-out (frozen, HLD1's rules unchanged: `hld1_core` grade, H1/H2 (with HLD1's D1 allowance)/H3, sets FRIDA,
  COMA, TDG, MCQ, entry nu' = 1 + S(nu - 1) at the row's own r and M_b) plus AGC 114905's resolved point** (Delta
  -0.837 canonical / -0.876 alt at 9.9 kpc; its row PASSES iff D' >= -0.10 - 0.2, i.e. within the HUD line plus the
  0.2 dex tilt allowance (i = 21-29 deg); reported beside the HLD1 word, not merged into it). Keys a row cannot
  compute (KT+ host, Ke per galaxy, KP environment) are NOT TESTABLE there, with the reason.
- **(i) red team (frozen now):**
  - **R2:** 0.05 dex Gaussian jitter on every row's M and R (20 draws, seed 20261209): the five words must hold in
    >= 19 of 20.
  - **R3:** mass scale +-0.5 dex and radius scale +-0.3 dex applied to all rows (four shifts), the member's fitted
    constants refit on the shifted rows (same grid): the five words must hold at every shift with the refit.
  - **R4:** KT members graded with the host tide included (KT+): the five words must hold.
  - **Shuffle nulls:** (label) HUD/SPARC labels permuted over the 258 rows, (feature) X permuted across rows; for each,
    24 reps, the full one-factor search re-run; the member's word counts only if the null produces a five-word pass
    in <= 1 of 24 reps for its key.

## 3. The gas-fraction key (Kg)

Gas and stars are the same baryons (H, He, metals); they differ in state (density, temperature, pressure,
ionisation, velocity dispersion), not in a charge. A field that couples to "gas" differently from "stars" must
therefore couple to a state variable — a density/pressure key (NOGO2 theorem 2's family, and Kr here) or a kinetic
key (Ks, no carrier). A composition-keyed coupling instead (a charge on baryon number vs lepton number etc.) does not
distinguish HI gas from stars at all. So Kg enters **only as a diagnostic**: its stage-(b) words are computed and
printed, never carded. If Kg were carded, G5 is graded FAILS: a source-composition-dependent phantom breaks
action-reaction between a gas-rich and a gas-poor body (self-acceleration), which lunar laser ranging bounds at the
1e-13 level in the Nordtvedt parameter; Eot-Wash / MICROSCOPE (eta < 1e-15) bound the test-body side.

## 4. Words (per footing, never pooled)

- **PASSES ALL 17** — 17/0/0 on the card at frozen tolerances, every control passes, HOLD-OUT survivor, all of R2,
  R3, R4 and the nulls pass, and a fresh-process regrade reproduces the card.
- **BEATS FORM B (tally)** — more PASSES and no more FAILS than form B's 10/5/2 (also stated against MUT1's seed
  11/4/2), with HOLD-OUT and RED-TEAM status printed beside it.
- **TIES** — best card equals 10/5/2.
- **NO MEMBER BEATS FORM B** — otherwise.
- **NO VERDICT** — a control fails.

The 1.5x / 2x / 3x tolerance ladder (MUT1's) is diagnostic only. Grammar verdict: if no member passes stage (b) and
(c) together, say so with the reason per key.

## 5. Controls

- **K0:** form B through the wrapped `evaluate` reproduces 10/5/2 (G10 row FAILS through the real G10c grade, S_X = 1);
  MUT1's seed reproduces 11/4/2; the G10c harness with S = 1 reproduces the record baselines
  (-0.6466 / -0.0031 / -0.0685 / +0.0171 canonical).
- **K1:** a planted varying law (KT rising step at the HUD/SPARC gap, chosen by code before search) is applied to
  synthetic D (rows shifted so that the planted law is exact); the search must find a five-word member whose X* is
  within 0.15 dex of the plant.
- **MUTATE:** a0 x 10 in the member's law: stage (b) / (i) must flip (no five-word pass, or MUT1's stage-(i) stop).
- **Lean:** the tally (main exits 0, mutant exits 1) and the lemma "a bounded, non-decreasing, convex function on
  [0, inf) is constant" (the Q-carrier ghost lemma's core).

## 6. By-hand guess (written before any code)

HUDs are not extreme in any own-field key: galaxy-galaxy lensing at 0.1-1 Mpc sits at lower y, lower T and lower
Sigma than the HUD discs and follows the law, and the SPARC faint quartile overlaps the HUD y range. So a monotone
key that turns the boost off for HUDs must be a sharp notch. I expect KT (host excluded) to pass stage (b), as
MASTER_SCREEN's band did, and then die at (c) in Q (ghost lemma) and at R4 (host floor); Ky to fail stage (b) on the
SPARC rms / faint words; Ke to fail (HUD and SPARC field values overlap); Kg to separate only as a diagnostic. Guess:
**NO MEMBER BEATS FORM B on a healthy carrier; best healthy card TIES (10/5/2) or MUT1's 11/4/2 where its seed
survives; G10c stays FAILS.**

## 7. Operations

Heavy compute (the card) in the background, preemptible (SIGTERM -> checkpoint), with a disk watchdog that pauses at
15 GB free. No network. No raw data committed. Commits with explicit paths; push by replay onto origin/main.
