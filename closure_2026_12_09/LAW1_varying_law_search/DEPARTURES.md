# LAW1 departures

Every point decided after FROZEN_CRITERIA.md (071a53077b), with whether any LAW1 member grade number had been seen.

## D1 — alt-footing rows built from the table's own nu (before any member was graded)

Seen at that point: only the controls' S = 1 baselines. Criteria 2(b) built alt rows from y = g_self / a0. Running the
K0 baseline showed the q_table's `g_self` (the key field at R_out, G (M_star + 1.33 M_HI) / R_out^2) is not the field
its `nu` column was read at (nu_tab / nu_B(g_self / a0_can) - 1 reaches 0.83), so that build gave a wrong alt D. The
alt rows are now built from the table's own nu: y_can = nu_B^-1(nu_tab), g_N = y_can a0_can,
nu_alt = nu_B(g_N / a0_alt), D_alt = D_can + log10(nu_tab / nu_alt). Keys still read g_self and R_out, exactly as the
record's harness builds its tide (T = 2 g_self / R_out). Canonical rows are the table unchanged (K0 reproduces the
record: -0.6466 / -0.0031 / -0.0685 / +0.0171).

## D2 — alt five words use the frozen (canonical-calibrated) intervals (before any member was graded)

`ms_common.G10C` carries one set of intervals; the record graded G10c's five words on the canonical table only. With
S = 1 the alt rows give 105 median -0.686, SPARC all -0.0404 (outside (-0.034, +0.031)), faint -0.106, gas-rich
-0.019, so on alt form B misses two words, not one. The alt words are graded with the same intervals and this
baseline is printed beside every alt result.

## D3 — how the class-level keys are put on rows (before any member was graded)

Ke has no per-galaxy value on disk. Primary reading: every HUD row at the record's central g_ext = 0.015 a0, every
SPARC row at the top of the record's SPARC class bracket (JGS1 `ext_brackets` SP: 1.310e-12 canonical, 1.584e-12 alt
m s^-2, i.e. 0.0140 a0) — the reading most favourable to separating them. Bracket line (reported beside, a pass needs
it): HUD at 0.010 a0, SPARC at both 0 and the bracket top. Kg (diagnostic only): HUD rows from G10C_KEY's
`load_huds` (M_gas = 1.33 M_HI, M_star = MLR L_r), SPARC rows from `load_sparc_cat` (1.33 M_HI vs 0.5 L_3.6), by name.
Rows without a match are dropped from the Kg diagnostic only.

## D4 — how MUT1's `evaluate` is wrapped for the card (written after stage (b) numbers were seen; before any card number)

Seen at that point: stage-(b) counts and best members (law1_search log). No card, health, hold-out or red-team number.
1. MUT1's stage (i) (`law_dev`: the member must reproduce nu_B on ASG1's law test set) would reject every varying
   law by construction. For LAW1 it is run with S_X switched off (it then checks the seed), and stage (b) replaces it
   for the S_X part. The largest |S_X - 1| on ASG1's test set is printed beside the card.
2. S_X is applied inside `S_member` at every gate's own points (Ky = |g| / a0 with the ctx field, external field in
   quadrature as MUT1 builds it; KT = T c^2 / a0^2 with MUT1's T, which includes T_HOST where MUT1 adds it; KP =
   G M / (r c^2); Ke = the gate's g_e / a0). The smallest and largest S_X met at those points are recorded. If
   S_X = 1 to 1e-12 at every point (and so S_X' = 0 there), MUT1's G1 and G2 words stand as computed; MUT1's
   "Gf key -> G1 NOT GRADED" rule is applied only if S_X != 1 somewhere in the Sun's sample.
3. G10, G8, G0, G7, G14 and G11 / G13 are then set by criteria 2(c), 2(f), 2(g) from the member's health, background
   value and stage-(b) words; G10a = worst(the seed's CW G10a word, stage-(b) "all" and "rms" words).

## D5 — K1's synthetic rows re-centre SPARC too (written after K1 had run: canonical ok, alt FAIL)

Seen at that point: stage (b), health, hold-out and red-team numbers for the per-key candidates, and K1 (canonical
nearest step 0.006 dex, ok; alt: no five-word step at all). Cause: K1 shifted only the HUD rows so the plant is exact;
on alt the SPARC "all" median already misses its interval at S = 1 (D2), so no member can pass on the synthetic alt
rows and K1 tested the baseline, not the search. Fix: the synthetic SPARC rows are also shifted by one constant so
their "all" median sits at the interval centre (canonical shift +0.0024, alt the same rule), then the plant is
searched as before. Pass line unchanged (a five-word rising step within 0.15 dex of the plant).

## D6 — a "generous" diagnostic card beside the frozen one (written after the frozen cards were seen)

Seen at that point: every frozen card (law1_card.json). The frozen rules mark G7 / G14 NOT GRADED when S_X != 1 at
the homogeneous background (y = 0, T = 0), and MUT1's class-length routine `r99` returns an infinite length when the
law is switched off at large radius, which makes G10a's length lookup, G12 and G16 NOT GRADED. To show what the
frozen rules cost, `law1_result.py` prints beside each frozen card a diagnostic card that takes G7, G12, G14, G16 from
the seed's own card (as if the phantom played no part at the background and the class lengths were the seed's inner
lengths) and G10 = PASSES when the fresh-process five words pass and S_X = 1 to 1e-3 at every SPARC row. It never
sets a word. Health, hold-out and red team are unchanged.

## D7 — post-hoc diagnostic on RAW10's raw HUD rows (written after every grade above was seen)

`law1_raw10_diag.py` evaluates the carded Ky and KT members on RAW10's 91 raw HUD rows at the radius where RAW10
measured each deficit (its `R_kpc`, M_b), instead of the record table's R_out = k r_h placement. Not frozen; it sets
no word. It answers why the hold-out fails: see RESULT section 3.
