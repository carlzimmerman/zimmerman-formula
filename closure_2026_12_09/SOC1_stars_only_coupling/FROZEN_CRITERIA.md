# SOC1 — FROZEN CRITERIA: a stars-weighted source for the law's boost (2026-12-09)

**Carl's words (2026-12-09, typed in chat): "Yes, start it"**, answering whether to start a lane that grades a
stars-only coupling. Committed alone, before any SOC1 code or SOC1 number. Information only: **adopts nothing, changes
no gate word.** kappa = 1/2 and 5.41 FITTED. Footings (canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m s^-2) are
never pooled. No network, no fetch.

What the author has seen before freezing: LAW2's RESULT (43e6f513d1: the only separating pair is baryonic mass x
stellar surface density, a stars-only quantity, D2; its Sigma_b analogue fails), HLD1's RESULT (7a66936a47: FRIDA
-0.35 / -0.38, TDG -0.63 / -0.67, McQuinn -0.24 / -0.27, Coma +0.32 / +0.28), RAW10's RESULT and words, SMR1's
RESULT, the G10a grader code (KLP2 klp2_g10a.py on QX8's loader, PD1's line + 0.010). No SOC1 number has been computed.
Not blind: the author knows the HUD and hold-out medians under form B.

## 1. The member family

Newtonian gravity counts every baryon; the law's boost is sourced by a stars-weighted mass. With
g_N = g_N,star + g_N,gas (all baryons) and g_eff = g_N,star + f_g g_N,gas:

    g_pred(f_g) = g_N + g_eff [ nu_B(g_eff / a0) - 1 ],     nu_B(y) = 1/2 + sqrt(1/4 + 1/y)

(boost term set to 0 where g_eff <= 0). f_g is ONE universal constant. **f_g = 1 is form B exactly** (control K0);
**f_g = 0 is stars-only.** Grid: f_g = 0.00, 0.05, ..., 1.00 (21 values), the same on both footings.

Component fields, per sample:
- **SPARC (G10a):** per rotmod point, g_N,gas = sign(Vgas) Vgas^2 / R; g_N,star = U (Vdisk^2 + 1.4 Vbul^2) / R on QX8's
  U grid (0.30-1.20), U profiled per galaxy exactly as the record's grader does.
- **Point-mass rows** (RAW10's 91 raw HUDs, FRIDA, AGC 114905, SPARC R5 last-3 rows, Coma, TDG, McQuinn): g_N,star / g_N
  = M_star / M_b and g_N,gas / g_N = M_gas / M_b at the row's own radius, masses as the record builds them:
  - raw HUDs: RAW10's own split, M_gas = 1.33 x 2.356e5 D^2 S (raw10_table.csv), M_star = M_b - M_gas.
  - FRIDA, TDG, McQuinn, Coma: HLD1's rows (hld1_core.py, imported read-only), M_star = 10^(lms + 8), f_gas = fg.
  - AGC 114905: LAW2's row (RAW_CUBE central kinematics, Leisman-recipe baryons, LAW2 law2_core.build()).
    RAW_CUBE's own frozen reading (-0.837 / -0.876) is reported beside it as that reading plus the member's lift at
    LAW2's row (stated as an approximation, sets no word on its own).
  - SPARC R5: LAW2's rows (LCU1's SOBJ, last three points), gas from the rotmod component velocities at those points.

Each row's residual Delta(f_g) = log10(g_obs / g_pred(f_g)), with g_obs exactly as the record's row has it.

## 2. Graders (reused from the record)

**G10a (SPARC):** KLP2's g10a() logic on QX8's load_sparc (KLP2 @ closure_2026_12_04, PD1's line + 0.010): per galaxy,
U minimising the weighted squared log residual; PASSES iff pooled rms <= line, |pooled mean| <= 0.05, massive
(Vflat >= 250) rms <= line, |massive mean| <= 0.05. Only the predicted field changes (section 1).

**SPARC gas-dominated dwarfs (extra condition, not a record gate):** galaxies with 1.33 MHI > 0.5 L36 (SPARC table).
Report their pooled weighted mean and rms at the profiled U. Condition GD: |pooled mean| <= 0.05 dex (G10a's own mean
condition applied to the subset).

**G10c on measured rows:**
- HUD row: median Delta of the 91 raw HUDs, 95 % interval from 4000 galaxy bootstrap draws (seed 20261209). This
  resamples galaxies only; RAW10 also redrew q, which this lane cannot repeat without its image chain (stated
  departure from RAW10, fixed here before any number). REACHES iff upper end >= -0.10 AND lower end <= +0.10 (no
  overshoot).
- AGC 114905: REACHES iff Delta >= -0.10 at LAW2's row.
- **G10c CLOSES** iff both reach.

**Hold-out (no refit):** FRIDA, TDG, McQuinn (MCQ), Coma, with HLD1's frozen per-set rule H1-H3 (median |Delta| not worse
by > 0.05; wrong-way rows <= h2_allow(n); a set that needs a lift gets at least half of it or its interval reaches 0),
applied to Delta(f_g*) against Delta(1). HOLD-OUT SURVIVOR iff every set passes.

**Baryonic vs stellar Tully-Fisher (information, sets no gate word):** SPARC galaxies with Vflat > 0, Q <= 2, i >= 30
deg. M_eff(f) = 0.5 L36 + f 1.33 MHI. Ordinary least squares of log M_eff on log Vflat; report scatter (rms in log M)
with the slope free and with slope fixed at 4, at every grid f, and the f minimising each. f = 0 is the stellar TF,
f = 1 the baryonic TF.

**Carried gates (no gas in the source, so the member equals form B exactly):** G1 (solar quadrupole), G3 (PPN at 1 AU),
G4 (GW speed), G5, G6 (L* floor), G9 (alpha2), G16 (pulsars): the Sun, binaries and pulsars are stars, so g_eff = g_N
there and the member's words are form B's. **Not regraded here (NOT GRADED, direction stated by hand):** G7, G12, G14
(cosmology: before star formation every baryon is gas), G8 (health: whether an action exists, section 6), G10b, G10d,
G11, G13 (gas-carrying lenses, X-ray halos and clusters), G15.

## 3. Fit rule and words (per footing)

Fit on SPARC + raw HUDs only. **f_g* = the grid value whose G10a word PASSES and whose HUD |median| is smallest**
(ties: larger f_g). If no f_g < 1 passes G10a, f_g* = 1. Also reported (information): f_HUD = the grid value with the
smallest HUD |median| regardless of G10a, and its G10a numbers.

Words:
- **BEATS FORM B (on G10c):** f_g* < 1 and at f_g*: G10a PASSES, GD holds, G10c CLOSES, HOLD-OUT SURVIVOR, red team R1
  passes.
- **MOVES:** f_g* < 1 keeps G10a and lifts the HUD median by >= 0.10 dex over form B, but some other BEATS condition
  fails.
- **TIES:** f_g* = 1, or f_g* < 1 lifts the HUD median by < 0.10 dex (the family adds nothing form B lacks).
- **FAILS:** reserved for a control failure that is not repaired; then the footing reads NOT EVALUABLE instead of a word.

Even BEATS changes no gate word and does not flip G10 (G10d and, canonical, G10b fail for form B independently).

## 4. Controls (all must pass, else NOT EVALUABLE)

- **K0:** at f_g = 1 the member reproduces form B exactly: G10a rms 0.0563 / 0.0558 within 5e-4, the KLP2 word; raw
  HUD median -0.507 / -0.545 within 0.002; FRIDA -0.346 / -0.384 within 0.002 (LAW2) ; AGC 114905 -0.996 / -1.033
  within 0.002; TDG, MCQ, Coma medians equal to HLD1's own F = 0 rows within 1e-9.
- **K1 planted truth:** synthetic g_obs from the member at f_g = 0.40 (SPARC at each galaxy's form-B-profiled U; raw
  HUD rows at their own masses), 0.05 dex Gaussian noise (seed 20261209). The SPARC-only estimate (grid f minimising
  pooled G10a rms) and the HUD-only estimate (grid f with HUD |median| smallest) must both return 0.40 +- 0.10.
- **MUTATE:** a0 x 10 at f_g = 1 must FAIL G10a on both footings.
- **R1 units red team:** re-express every mass in a unit 0.5 dex larger (and G accordingly); every Delta must be unchanged
  to 1e-9, and f_g* must not move. A member that needs a mass-unit zero point (HLD1's trap) fails R1.
- **Lean:** SOC1.lean certifies the bookkeeping (grid size 21, number of grid points passing G10a per footing, f_g*
  index, the word) with 0 sorry and exit 0; SOC1_MUTATE.lean (one count altered) must fail.

## 5. Alternative explanations (controls the record allows; form B, f_g = 1; information)

- **Gas overcounted, helium:** HUD median with M_gas = 1.00 M_HI instead of 1.33 (no helium; an upper bound on what
  helium could do).
- **Gas overcounted, HI beyond the measured radius:** HUD median with M_gas replaced by the HI enclosed within R for an
  exponential HI disc whose 1 Msun pc^-2 radius is Wang+2016's R_HI (D_HI = 10^(0.506 log M_HI - 3.293) kpc, SMR1's
  relation on record, checked on SPARC to 0.000 dex), spherical enclosed-mass approximation.
- **Distance:** the common distance factor that would bring the HUD median to -0.10 (g_obs ~ 1/D, g_N fixed by
  M ~ D^2, R ~ D).
- **Non-equilibrium (TDGs):** the TDG set's Delta under form B and under f_g*; TDGs are young and in their host's field,
  so the set is reported, not used to fit.
- The gas-mass scale s (applied to M_gas only) that would bring the HUD median to -0.10 under form B.

## 6. Equivalence principle and action (written by hand, before any number)

No microscopic charge separates a hydrogen atom in a star from one in an HI cloud: both are H + He. A source that
weights stars and gas differently is a **state-dependent** coupling (dense, bound matter vs diffuse gas), not a
composition-dependent one. In a local action the term that sources a field is the term through which matter feels it.
So:
- (a) if gas sources the boost field with weight f_g, gas also feels it with weight f_g. HI tracers (SPARC's and the
  HUDs' rotation curves are HI) would then feel a reduced boost: a weak-equivalence-principle violation between stars
  and gas in the same potential, testable where both are measured.
- (b) if every body feels the same field (no WEP violation) while the source is stars-weighted, the field is not the
  variation of one local action: action and reaction fail between a gas cloud and a star cluster (unequal mutual
  forces, net self-acceleration of a gas + stars pair).
Section 1's member is reading (b): HI tracers feel the full field. This lane grades it as phenomenology. It states
which G-rows constrain (a) or (b) (G3 / G9 / G16 test stars and vacuum only; none of the 17 rows compares gas with
stars in one potential), and proposes no action.

## 7. By-hand guess (before any run)

For a typical HUD (gas fraction 0.9, y ~ 0.03 at RAW10's radius), f_g = 0 cuts the boost so g_pred falls by about
0.36 dex: the HUD median moves from -0.51 to about -0.15. SPARC's gas-dominated dwarfs drop by a similar amount and the
U profile (<= 1.20) cannot make it up, so G10a fails well before f_g = 0. Guess: f_g* between 0.7 and 1, lift <= 0.10
dex, **TIES / TIES**; the baryonic TF is tighter than the stellar TF (scatter minimum near f = 1).

## 8. Files to be written

soc1.py (rows, member, graders, controls, alternatives), soc1.json / soc1.out, SOC1.lean, SOC1_MUTATE.lean and their
.out, RESULT.md, DEPARTURES.md (if any). No raw data copied; the record's files are imported read-only.
