# OORT3D frozen criteria: can data on disk separate discovery selection from a tidal pattern in old comets?

Frozen 2026-12-04 (UTC), committed alone, before any forecast number, any count of the real files and any code of this
lane. Later changes only in an append-only `DEPARTURES.md`. Design and forecast only. Information only; adopts nothing;
changes no word of OORT1 and no registered label. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay
ADOPTED; form B stays the adopted form. Nothing is fetched (no network). Never written: that anything confirms, supports,
rules out or closes a theory.

## 0. The question and the two readings (equal strength)

OORT1's third run (CODE catalogue, `closure_2026_12_03/OORT1_oort_cloud_efe_test/RESULT.md`, last addendum) read
UNDECIDED: V = +0.0615 +- 0.0160 on 261 dynamically new comets, while 51 dynamically old comets of the same catalogue read
V_ctrl = +0.073 +- 0.034. Two readings stand:
- **(a) discovery selection.** Fewer comets are discovered where the comet sits near the Galactic plane on the sky. That
  raises V for every comet of the catalogue, new and old; the old comets' V measures the bias.
- **(b) tidal memory.** No Galactic-latitude discovery deficit of consequence; old comets keep the tidal orientation
  pattern they were injected with (planetary kicks change energy, hardly orientation), so the control overstates the bias.

**Physical content of (a), fixed here:** discovery selection acts on where the comet is on the sky as seen from Earth
when it is (or could be) discovered, not on its aphelion direction. The aphelion direction enters V; the discovery
position enters selection. Because |sin 2b| is the same for a direction and its antipode, the two coincide only for
comets discovered near perihelion as seen from the Sun or far out on the inbound leg; most comets are found elsewhere on
their orbit and seen from an Earth 1 au from the Sun. The mocks below keep the real catalogue's perihelion distances,
perihelion dates and first-observation dates, so this geometry is the real one.

## 1. What is read from the real files (and nothing else)

- CODE plain-text export `_external_data/oort1_comets_code/codec_results_original_preferred.txt` (sha256 checked against
  OORT1 `FETCH_LOG.md`, tag sha256-code-txt): per row the designation (for the discovery year and fragment rule), the
  first-observation date (arc1), the perihelion date T, q, e, recip(a) and drecip(a) (class membership only). **The
  angular elements (omega, Omega, i) of the CODE rows are not read by any script of this lane.** The HTML page is not read.
- JPL table `_external_data/oort1_comets/sbdb_comets.json` (sha256 checked): for the H4 count only, through OORT1's own
  parser and its barycentric 1/a proxy (`oort1_data.py` functions; the proxy uses the orbit's angles internally to form a
  barycentric state; no direction statistic is formed): prefix, designation, q, e, perihelion date, data arc, condition
  code, the barycentric 1/a proxy.
- The 2017 tables `_external_data/oort1_comets_original/`: not needed; not read.
- OORT1 templates `runs/tpl_newton.npz`, `runs/tpl_unscreened_canonical.npz`, `runs/tpl_unscreened_alt.npz` (sha256 of
  their arrays must match OORT1 `runs/MANIFEST.txt`; check C4).
**No V, no split of V, no direction, no discovery-position latitude and no handle statistic is computed on any real
comet.** Counts only: rows, classes, eras, perihelion-distance strata, the H4 control size.

## 2. Classes and strata (rules fixed now; counts read after this commit)

- Fragments once (OORT1 A2 rule 2, OORT1's `base_of`). Classes on the CODE export: **N** (new) = original 1/a in
  [-200, +100) x 1e-6 au^-1 and drecip(a) <= 20 (OORT1's 261); **O** (old control) = 1/a >= +100 and drecip(a) <= 20
  (OORT1's 51); **X** = every other row.
- Era from the designation year: **E1** year < 1998, **E2** year >= 1998 (the large CCD surveys). Information only: three
  eras < 1950, 1950-1997, >= 1998.
- Strata for the H2 reference pool: q bins [0, 1.5), [1.5, 3), [3, 5), [5, inf) au x the three eras; a stratum with fewer
  than 10 comets is replaced by its q bin over all eras.
- **H4 control (JPL rule):** prefix C; not a fragment (designation not ending -A, -B, ...); q >= 0.1 au (drops the
  sungrazer groups: Kreutz, Meyer, Marsden, Kracht all have q < 0.06 au); data arc >= 60 d; condition code <= 6 where
  given; OORT1's barycentric 1/a proxy in **[1e-3, 2.9e-2) au^-1** (a 34-1,000 au: old beyond the proxy's scatter, period
  above 200 yr); not in the CODE export (normalised designation, OORT1 `match`). Union control = CODE class O + these.
  Information: the count with the proxy in [3e-4, 2.9e-2).

## 3. Mock recipe (PROVISIONAL shapes; every mock keeps the real slots)

One mock catalogue = one mock comet per real CODE row (after the fragment rule), keeping that row's q, T, arc1, class
and era. Orientation is drawn, never taken from the real row:
- perihelion direction p = minus an aphelion direction drawn from a template, **conditional on q** (template draws with
  template q in the comet's q bin [0.5, 2), [2, 4), [4, 6), [6, 10] au, the real q clipped to [0.5, 10]); direction of
  motion t uniform on the circle perpendicular to p (the templates store no velocity);
- class N: template (Newton, or the unscreened = erased template per footing), with isotropic contamination c;
  class O: isotropic under (a); under (b) the Newton template with probability f_mem, isotropic otherwise;
  class X: template with probability 0.5, isotropic otherwise (enters only the discovery-position handles).
- Position at offset tau from perihelion: parabola of perihelion q (Barker's equation); Earth from the low-precision solar
  formula (Astronomical Almanac), precessed to J2000 by -1.397 deg per century in ecliptic longitude. Geocentric
  direction to Galactic (l, b), equatorial declination, ecliptic latitude, solar elongation.
- **Discovery process** (repeat with a fresh orientation until the comet is discovered; a comet that is never discovered
  is replaced, so the class, era, q and date counts stay the real ones):
  - **M1 (headline):** one attempt at the real first-observation offset tau0 = arc1 - T. Discovered if elongation >= 45 deg
    and it passes the hazards below.
  - **M2 (delay):** start tau_s = tau0 - 30 J days, J uniform in {0, 1, 2, 3}; attempts at tau_s + 30 k, k = 0..3;
    discovered at the first attempt that passes; recorded offset = that attempt.
  - **M1-pre (precovery dilution):** as M1, but for 30 % of comets the selection acts at tau0 + D, D uniform 30-300 days,
    while the recorded first observation stays tau0 (a precovery arc start).
- **Galactic-plane hazard (reading (a)):** at an attempt with |b| < w the comet passes with probability 1 - p(l):
  p(l) = p on the Galactic-centre side (cos l > 0) and r_ac p on the anticentre side. Era dependence: (p_E1, p_E2).
- **Galactic-blind hazards (fakers, used in the null variants):** at the attempted position, pass probability s / s_max
  with s = (1 + a_ecl cos^2 beta)(1 + a_dec sin dec), times (1 - 0.45 k) south of dec -40 deg in era E1; E1: a_dec = 0.6 k
  (capped 0.95), a_ecl = 0.6 k; E2: a_dec = 0.25 k, a_ecl = 0.3 k; k = 1 (nominal) and 2 (strong). (OORT1 A2's `select_ds`
  shape, moved from the perihelion direction to the discovery position and given the real era labels.)

**Grid.** Width w in {10, 15, 20, 30} deg; p in {0, 0.05, ..., 1.0}; r_ac in {1, 0.5}; mechanisms M1, M2, M1-pre; era
dependence (p, p), (p, 0), (0, p).

## 4. The two reference truths

- **(a)_ref:** class N erased (unscreened template of the footing, c = 0), class O isotropic, plane hazard with
  r_ac = 0.5 (crowding worse toward the centre), era-uniform, M1, **w = the narrowest of 15, 20, 30 deg at which a p <= 1
  reaches the calibration target; p = p_ref, the smallest grid p that reaches it.** Calibration target: the mean V of
  class N over 60 calibration mocks reaches +0.0615 (the measured V; an erased truth carried to it by selection). If no w
  reaches it, (a)_ref = w 30 deg, p 1, and the shortfall is reported (then reading (a) in its discovery-position form
  cannot carry an erased truth to the measured V). Per footing.
- **(b)_ref:** no Galactic-plane hazard; class N Newton template with c = 0.41 (mean V about +0.061), class O Newton with
  f_mem = 0.70 (V about +0.073), M1.
- Information cells: every (a) variation of the grid, one factor at a time from (a)_ref (its own p_ref recalibrated, or
  p = 1 if unreachable); (b) with f_mem = 1 in O above the union-control median a and 0.4 below.

## 5. Handles and statistics (each is what a fourth run would compute on the real comets)

Discovery-position handles (sample: all CODE comets after the fragment rule; real orientation in a run, drawn in mocks):
- **H2 (position at first observation).** O = number of comets whose geocentric |b| at the first observation is below 15
  deg. Reference without the intrinsic pattern: for each comet, its own orbit evaluated at the first-observation offsets of
  the other comets of its stratum (at most 60, a fixed random subset), keeping offsets where its elongation is >= 45 deg;
  p_i = fraction of those positions at |b| < 15 deg; E = sum p_i, Var = sum p_i (1 - p_i). **T2 = (O - E) / E**,
  sigma = sqrt(Var) / E. Conditioning on each comet's own orbit removes the aphelion pattern from the reference: it is
  not circular as long as discovery timing given q and era is independent of the sky position (exactly what (a) breaks).
- **H2m (matched).** As H2, keeping only pool offsets at which the comet's declination and ecliptic latitude are both within
  20 deg of their values at its first observation (guards against declination and ecliptic hazards).
- **H3d (longitude asymmetry, discovery positions).** T3d = delta_C - delta_A with delta_X = (O_X - E_X) / E_X on the
  centre side (cos l > 0) and the anticentre side; sigma from the two binomial variances.
Aphelion-direction handles (real orientation in a run, template in mocks):
- **H3a (longitude asymmetry, aphelia).** Over all CODE comets with aphelion |b| < 15 deg: T3a = (n_C - n_A) / (n_C + n_A),
  sigma = sqrt((1 - T3a^2) / (n_C + n_A)). The Galactic tide and the unscreened response are both symmetric under
  l -> l + 180 deg, so (b) predicts 0.
- **H1 (discovery era).** T1 = V(N, E2) - V(N, E1), the frozen V of OORT1 (`oort1_stats.V_stat`, empirical sigma) on the
  new comets of each era; sigma = sqrt(s_E1^2 + s_E2^2).
- **H4a (larger control).** T4a = V on the union control (section 2); empirical sigma.
- **H4b (control split by a).** T4b = V(union control, 1/a below its median) - V(above its median) (large a minus small a).
**Predictions** E_a, E_b = the means of T over the (a)_ref and (b)_ref mocks (per footing for (a)).

## 6. Power, false alarms, words

Per handle and footing, s = sign(E_a - E_b), sigma the per-catalogue estimate as above:
- reads **A** if s (T - E_b) >= 3 sigma; reads **B** if s (E_a - T) >= 3 sigma.
- **power** = min[ P(A | (a)_ref), P(B | (b)_ref) ] (1,000 mocks per truth and footing, seeds 20261211-20261214);
- **false alarm** = max[ P(A | (b)_ref), P(B | (a)_ref), P(A | each null variant) ]; null variants (500 mocks each):
  N0 (b)_ref with no other hazard; N0e an erased-truth catalogue (class N erased, O isotropic) with no plane hazard;
  N1 / N2 (b)_ref with the Galactic-blind hazards at k = 1 / 2.
- A handle **counts** only if its false alarm is <= 0.05.
- **Lane word, per footing:** **A HANDLE HAS POWER** (name it) if a counting handle has power >= 0.5; **MARGINAL** if the
  best counting handle has 0.25 <= power < 0.5; **NO HANDLE ON DISK** if every counting handle is below 0.25 (or none
  counts); **NO WORD** if a check of section 7 fails. Information cells get powers, no word.

## 7. Checks (a failure gives NO WORD)

- **C1 (null):** with no plane hazard (N0 and N0e) every handle reads A in at most 0.05 of mocks. (Galactic-blind hazards
  N1, N2 are fakers: a handle above 0.05 there does not count, but the lane still has a word.)
- **C2 (planted deficit, erased pattern):** under (a)_ref the median T of the best handle lies on the (a) side of
  (E_a + E_b) / 2, and its P(A | (a)_ref) >= P(A | (b)_ref).
- **C3 (no deficit, Newtonian pattern in new and old comets):** under (b)_ref the median T of the best handle lies on the
  (b) side, and P(B | (b)_ref) >= P(B | (a)_ref).
- **C4:** the three templates' sha256 match OORT1 `runs/MANIFEST.txt`; the CODE export's and the JPL table's sha256 match
  OORT1 `FETCH_LOG.md`.

## 8. Reported beside the word (information)

The transfer: the mean selection bias of V (class N, erased; class O, isotropic) as a function of p and w under M1, M2,
M1-pre, set beside OORT1 A2's worst case (selection on the perihelion direction itself). For each handle: what could fake
it, and whether it needs anything not on disk. For the best handle only: `DRAFT_RUN4_CRITERIA.md` (DRAFT, not in force).

## 9. Order

This file committed alone -> code -> counts -> calibration and forecasts -> checks -> `RESULT.md` and the draft.
Compute: `caffeinate -i nice -n 17 python3 -I -B`; at most 3 processes. Local commits with explicit paths; never pushed.
