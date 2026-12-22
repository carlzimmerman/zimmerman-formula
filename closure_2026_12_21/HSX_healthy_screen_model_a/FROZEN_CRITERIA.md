# HSX: can SHO25's two-variable screen (model A) be the weak-field limit of a healthy theory, and at what cost? Frozen criteria (2026-12-21)

Lanes opened on Carl's request of 2026-12-21, relayed by the session that started this one. Information only. Adopts nothing,
moves no gate word, edits no README or STANDING. kappa = 1/2, 5.41 and L* are FITTED; model A's lengths, switch and smoothing are
FITTED or CHOSEN as SHO31 counts them. Footings (canonical, alt) are never pooled. No dark-matter particle (the Path A lift does
not cover these lanes; a field whose quanta have a mass is flagged and needs Carl's ruling). This file is committed alone,
before any HSX script, certificate or number.

The SHO lanes (`closure_2026_12_21/SHO_shutoff_swing/`) belong to another session: read only, never edited, ids not reused.

## 1. What is known before any HSX number (not blind)

- **Model A (SHO25):** L = rho(v^2/2 - Phi) - (1/8 pi G)[2 grad Phi . grad phi - |grad phi|^2 - a0^2 Q(|grad K phi|^2/a0^2)],
  K = exp(1/2 d_i l^2(X) d_i), l^2 = l_lo^2 + (l_hi^2 - l_lo^2) exp(-(X/X_c)^2), X = |grad phi_N|/a0 smoothed over 1 kpc.
  l_lo 6.978 / 7.234 kAU, l_hi 30 pc, X_c 0.12. Meets G1, G2 (record's field mix), G3, G6, G10a on both footings; fails G10c.
- **SHO31:** numbers confirmed. The Sun was graded at 1.778e-10 m/s^2 and the binaries at 1.90e-10; the registered G2 band
  was computed at 1.778e-10 (lead note). At one field of 1.90 every line is met; at 1.778 alt needs 7.53-7.87 kAU; at the
  measured 2.32 G2 fails against the registered band, which would itself move. Strip of near lengths about 6 per cent wide.
  Pal 3, Crater, Pyxis (chi2 law 3.2 / 4.2, model A 8.9 / 8.4, Newton 20.7) and 11 dwarfs under 60 pc (model A deepens the
  law's shortfall, chi2 +108 / +116) count against the 30 pc switch.
- **SFR1 (12-08):** a filtered khronon lift has no ghost but grows without bound in k where the clock's charge rho~ < 0
  (external-field quadrupole, equatorial band from about 4 ell): omega^2 = rho~ / (w F^2). The record's health words are
  H1 (ghost), H2 (a growth rate UNBOUNDED in k = UNSTABLE; a bounded rate of dynamical order is printed beside and does not
  decide), H3 (causality, criterion B passes, criterion A printed beside).
- **SHO25 / SHO30:** the cure -lambda K^2 gives omega^2 = lambda(2 - alpha)k^2/(alpha(2 + 3 lambda)). With the cold dark energy
  as the clock's own K(Q) charge, long waves grow for every lambda > 0 (C5_health: the projectable-Horava sign; the bound is
  2(H/mu_K)^2, 1e-25 at form B's mu_K). With the cold component as a separate dust field (S1) the theory is healthy at linear
  order for lambda 8.1e-3 to 0.043, and fails G10 (SPARC 0.105 / 0.120, line 0.066), G11 (chi2 1832 / 2515, line 73.7),
  G13 (Z -19.9 / -22.4, line |Z| <= 2) and G14 (growth at z = 2 of 4.4-5.8 / 4.9-6.5 times standard, line 2 per cent).
  Growth within 2 per cent at k = 0.05/Mpc needs lambda <= 5.4e-6; galaxies at 600 km/s in 0.01 a0 need >= 9.2e-4.
- **DCS1 (12-10):** a law that reads the total mass plus metric-coupled dust inside a bound system raises every prediction
  (Lean `law_strict_mono`, `dust_raises_Lall`); law on baryons only fails clusters and lensing.
- **FMC2 (12-05):** a chargeless clock is geodesic on the linear web, so the law stays off there (lambda = 0).
- Form B's card, both footings: PASS G1, G3-G9, G12, G13a (FRAGILE), G14; FAILS G0b, G2, G10c, G11a; NOT DECIDED G15, G16.

## 2. Lanes (one folder each, one writer each)

| lane | folder | writer | question |
|---|---|---|---|
| HSX1 | `HSX1_failure_map/` | lead | Q1: which four gates SHO30's healthy version fails, by how much; one mechanism or several; forced by health or by the cure |
| HSX2 | `HSX2_other_stabiliser/` | agent | Q2a: a stabiliser other than a constant lambda K^2 (or another filter placement) that cures SFR1's growth in model A |
| HSX3 | `HSX3_own_cold_field/` | agent | Q2b: the cold dark energy as a separate field with its own kinetic structure that keeps it out of the law's double count |
| HSX4 | `HSX4_derived_key/` | agent | Q2c: a khronon or disformal construction that makes the external-field key X a derived quantity, not an added one |
| HSX5 | `HSX5_data_red_team/` | agent | Q3: do Pal 3, Crater, Pyxis and the smallest dwarfs exclude the 30 pc switch; what the field value (1.778 / 1.90 / 2.32e-10) does |
| HSX6 | `HSX6_survivor_card/` | opened only if a route ends HEALTHY | Q4: all seventeen rows on both footings, fitted numbers, sealed DR5 prediction |
| HSX7 | `HSX7_review/` | opened only if a route ends HEALTHY or PASS | independent review, own derivation before the lane's code is read |
| synthesis | `SYNTHESIS.md` | lead | one word, the table for any survivor, a plain paragraph |

Required candidates (each lane may add more; every candidate tried is counted, failures included):
- **HSX2:** (S-a) a static, potential-sector stabiliser with lambda = 0, e.g. sigma ell_s^2 (D_i A^i)^2 or a positive gradient
  term on the clock's charge, keeping the cold dark energy on the clock as in form B; (S-b) a scale-dependent kinetic term,
  lambda ell_s^2 (D_i K)^2 or K(-ell_s^2 Delta)^n K, with both carriers (clock-borne, separate dust); (S-c) a changed filter
  placement or shape (filter on the charge as well, or a polynomial filter with a stabiliser of high enough order).
  Control: constant lambda K^2 with a clock-borne charge must come out unstable.
- **HSX3:** (C-a) a cold field whose stiffness is keyed on the clock's acceleration |A| (zero on the linear web by FMC2);
  (C-b) a cold field whose stiffness rises with its own density; (C-c) form C's keep-out coupling as on record (FMC1-FMC6),
  read first. Control: plain dust (S1) must reproduce SHO30's double count.
- **HSX4:** (K-a) X from the clock's own acceleration |A|, smoothed by the filter's own operator (no 1 kpc); (K-b) a disformal
  factor of matter's metric; (K-c) a massive auxiliary field (SHO25's untried A5), its mass counted as a number.
  Control: an unsmoothed key must bring back the extra pull SHO25's A2 found below about 0.18 pc.

## 3. Health, the line every route is graded on

On each background below, at linear order:
- **H1 ghost:** any negative direction of the kinetic form.
- **H2 gradient:** any growth rate unbounded in k. A bounded rate is printed with its value and graded as follows:
  on FRW, no mode may grow faster than max(H, ordinary clumping with G(1 + W)); in a bound system, no faster than ordinary
  clumping there (SHO30's line); the bounded dynamical-order rate of the unfiltered theory is the record's class and passes.
- **H3 causality:** criterion B (one global time) graded; criterion A printed beside.
- **Moving bodies:** the law's extra pull right to 10 per cent for the Sun (G3) and for galaxies at 600 km/s (field 0.01 a0)
  and 3000 km/s (field 0.1 a0), as in SHO30.
- **Static limit:** model A's static law, or a change of it whose numbers are recomputed on G1, G2, G3, G6, G10a.
- Backgrounds: uniform field; SFR1's B2 (1 Msun in 2.32e-10 and 1.9e-10); FRW with the web's field (0.010 / 0.008 a0);
  a moving source. A background not computed is listed, never assumed.

Route words: **HEALTHY** (H1, H2, H3-B and the moving-body line met on every background above; conditions named; the rows it
then passes and fails, both footings) / **NO-GO** (with its class: the set of actions covered, by proof or by a computation
whose premises are stated) / **CONDITIONAL** (one named extra premise) / **NOT EVALUABLE** (exactly what is missing).

## 4. HSX5 lines (fixed before any HSX5 number)

- **Clusters (Pal 3, Crater, Pyxis), model A at l_hi 30 pc, X_c 0.12, record's likelihood:** EXCLUDES if p < 0.0027 at the
  central reading AND in every justified corner of the record (mass-to-light range, distance, external field, binaries);
  TENSION if p < 0.05 at the central reading but some justified corner reaches p >= 0.05; NOT EXCLUDED otherwise. The same
  is reported over the l_hi and X_c ranges that pass Pal 4 (30-60 pc; 0.049-0.280 / 0.038-0.216).
- **Smallest dwarfs:** EXCLUDES only where model A fails a line that the unscreened law passes; where both fail, NOT DECISIVE
  (BOTH FAIL), with the extra shortfall printed.
- **Field:** recompute the G2 band with the band's own solver at 1.90 and 2.32e-10 if it runs within the limits of section 7,
  then grade model A with one field for G1, G2 (band and estimator) and G3. Words per field and footing: CONSISTENT PASS
  (some near length meets G1, G2 on the record's 4- and 16-population settings, and G3) / NO LENGTH / NOT RUN (with the reason).

## 5. Synthesis word

- **HEALTHY-SCREEN-FOUND:** a route ends HEALTHY with model A (or a recomputed variant meeting G1, G2, G3, G6, G10a) as its
  static weak-field limit, HSX7 confirms it, and on HSX6's card no row reads below form B's word on that footing
  (PASS > NOT DECIDED or OPEN > FAILS). A healthy theory that loses a row form B passes is reported as healthy at that cost;
  it does not earn this word.
- **NO-GO:** every route ends NO-GO; the word carries the union of the classes covered, and says what lies outside them.
- **NOT EVALUABLE:** otherwise, with exactly what is missing.

## 6. Rules carried

- Verify a pass as hard as a fail: the lead re-runs every script and every MUTATE twin (must exit non-zero or change the
  word), recompiles every Lean file and its twin, and checks each route's deciding number against its own derivation.
- Lean: every lane with algebra in it ships `<LANE>.lean` and `<LANE>_MUTATE.lean` (every altered statement fails), built
  with `cd fable_independent_2026/lean_2026 && lake env lean <path>`, outputs in `compile.txt` / `compile_MUTATE.txt`.
  Physical premises appear as definitions or hypotheses. Lean certifies that conclusions follow, not the premises.
- Each lane writes `CANDIDATES.md` before any of its numbers and commits it alone (explicit path), then RESULT.md,
  DEPARTURES.md, scripts and outputs. Departures from this file are listed, never hidden.
- Fitted-number count: a number is FITTED if tuned to pass a gate or moved after a number was seen; CHOSEN if set where a
  wide range gives the same words. Form B carries three FITTED (kappa, 5.41, L*).
- No quote of Carl's chat words in repo files; "Carl's", never "owner"; no home paths in files.

## 7. Compute and data

Single processes under `nice -n 10`, at most 4 GB of memory each, at most about 60 minutes each. `df -h` before any run that
writes more than 100 MB; stop below 20 GB free. No downloads and no data fetches (Carl's OK needed); literature may be read
on the web. Data only from disk. Commits with explicit paths on the shared index; the lead pushes finished lanes only, with
the replay tool, after the checks of section 6.
