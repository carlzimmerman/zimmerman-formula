# QW5_G8_SHAPE · DEPARTURES (D1..D10)

Departures from `FROZEN_CRITERIA.md` (commit `0b98fedf65`). Each entry states what departed, why, and what it
does to the verdict. Nothing here moves a threshold, a band, a floor, a footing or a record parameter.

- **D1 (plumbing smoke test before the freeze).** A machinery smoke test ran in untracked `_scratch/` before
  `FROZEN_CRITERIA.md` was committed: it reproduced form B's `S4 = 0.9925 / 1.0131` and FXG2's three `N-RE-*`
  rows (`1.2694 / 1.3362`, `1.2231 / 1.2894`, `1.1969 / 1.2606`) to confirm that the imported record engine
  behaves as FXG2 used it. **No family number existed before the freeze**; the smoke test computed only
  record numbers. The frozen criteria were written from the record (FXG2's twelve rows, SFA1's windows,
  SFR1's theorem, TWO_LENGTH's lengths), not from any number this lane produced.

- **D2 (G8b(ii) over-reaches the record's H2; it is printed, not used for the word).** The frozen G8b carries
  two sub-rows: (i) the screen is a positive response (`h' >= 0`), and (ii) the screened force is strictly
  increasing in `g_N` (`mut1_core.gf_wellposed`'s criterion). Sub-row (ii) **convicts the record's own form B
  screen**: form B's `step(25 pc)` jumps at its own step, so `d f/dy` is negative across it, and form B's G8
  is `PASSES` on the record (FREEZE.md row G8). The record applies the force-monotonicity test only to
  *gradient-keyed* screens (`Gf` keys in `mut1_core.health`), not to body-keyed ones; a test that convicts
  the record's own adopted screen cannot be the record's H2. **Resolution:** `P3` is issued on the record's
  own components — `G8a = bkey_kinetic_ok`, `G8b(i) = h' >= 0`, `G8c = switch_ok` — and `G8b(ii)` is printed
  on every row (`g8b_msg`) beside it, described as this lane's stronger-than-record variant. **No verdict
  changes:** the only cells where the two readings differ are the `P2b`-passing rows — under the frozen `P3`,
  `P2b ∧ P3 = 0`; under the record's components `P2b ∧ P3r = 17` (all class II `step`/compact at `c >= 3`).
  Every one of those 17 fails `P1` on the bins chi2 (`22.6-27.5`) and fails `P4`, so `P1 ∧ P2b ∧ P3 = 0` and
  `P1 ∧ P2b ∧ P3r = 0` alike: the verdict does not depend on the reading.

- **D3 (two Pal-4 external-field bands).** `P2a`/`P2b` use the record's own `GE["P4"]` list, because that is
  the list `mut1_core.pal4` — the function that carries G6's frozen word — grades with:
  `[1.2773e-12, 6.9018e-11]` canonical, `[1.3996e-12, 7.2968e-11]` alt (x_e `0.0136-0.7373` /
  `0.0124-0.6450`). That band is **wider and reaches stronger fields** than D10's `x_e` band
  (`0.0747-0.1346` / `0.0678-0.1178`), which is the band TWO_LENGTH quotes as `r_e`(Pal 4) = `11.05-28.78` /
  `10.74-27.48` pc. Both are the record's; both are printed (`g8shape.out` C4c and `g8shape_bands.out`), and
  `g8shape_bands.py` repeats the whole `P2b` scan on the D10 band. The `P2b` conclusion is
  band-independent (REPORT section 5).

- **D4 (P2b's length clause uses the maximum, as frozen; the minimum is printed beside).** The frozen clause
  is "`r99_P4 = max over the record's Pal-4 g_ext band of r99 >= floor`". The **minimum** over the band (the
  strong-field, short-`r_e` case, i.e. the binding one) is stored per row as `r99_P4_min_pc` and printed in
  the JSON. The discriminating clause is not the `r99` one but `pal4_shape` (the maximum of `S` over the
  record's whole Pal-4 radius band), which does bind — see REPORT section 5.3.

- **D5 (the SFR1 transfer function is evaluated on 61 frozen `q` values).** The frozen line is "`min over
  q in [10, 1000] of F^(q) >= 0.5`"; the integral `F^(q) = int_0^inf h'(x) j0(q x) dx` is evaluated by
  trapezoid on `x in [0, 120]` with `4.0e5` nodes and 61 log-spaced `q` in `[10, 1000]` (the full grid is in
  `g8shape.out`, `p4F_min` is the minimum over it). No analytic closed form is claimed. The tail beyond
  `x = 120` is below `1e-5` for the profiles with `h' ~ x^-2` (the slowest), so the minimum is not an
  artefact. A denser `q` set can only lower the minimum: a FAIL is conservative, and no shape comes within
  0.5 of the pass line (the best is `mu` at `+0.0016`).

- **D6 (the SFA1 Gaussian is cited, not rerun).** `sfa1` is the record's own filter member; SFA1's own frozen
  word is NOT EVALUABLE on its memory control, and this lane does not re-run SFA1's pipeline. Its rows are
  quoted from `SFA1_A1_RESULT.md` (control C5 checks the tokens are in the file). Its `ell := r_e`
  instantiation is read off SFA1's own per-footing windows, which is a *cited* reading, not a fresh grading;
  where this matters it is marked "cited" in the table.

- **D7 (results JSON name).** The run wrote its output as `results_prelim.json`; the committed deliverable is
  `QW5_G8_SHAPE_results.json`, **byte-identical** (the file was copied, no number touched), and the committed
  `g8shape.py` now writes the deliverable name directly (a one-line output-name change made after the capture;
  the captured `g8shape.out` is the stdout of the same script and every number in it is the same code path).
  The run's intermediates (`partial_class*.json`) are written under `_scratch/` and are not committed.

- **D8 (`mut1_core.n_fit` does not know the `RE` key).** The record's parameter counter would raise on an
  `RE` factor (it knows `B`, `Tf`, `Rho`, `Gf`, `V`). This lane's fitted-parameter accounting is therefore
  done by hand in REPORT section 2: record-fixed quantities on one side, shape-supplied constants on the
  other, and the count of fitted framework parameters is **0** for every member (`a0`, `L*`, `ell`, `g_ext`,
  `mu`, `eta` are never varied).

- **D9 (class III's capped length is this lane's construction, not a record object).** `ell = c r_e L*/(c r_e
  + L*)` is a soft minimum of the shape's own EFE length and the record's own `L* = 25` pc. No record file
  contains that key; it is the "two-piece length with continuous derivatives" reading of the frozen class
  list (section 3.2), built only from the record's own `r_e` and `L*`. It is reported as a construction, its
  hard-minimum variant is printed beside it, and no gate word depends on it.

- **D10 (`step`'s G8b(i) is a delta).** For `step` the response `h'` is a delta at `x = 1`; the numerical
  derivative is not taken, and `G8b(i)` is recorded as positive by definition (its `g8b_msg` says so). Its
  `G8b(ii)` is the failure recorded in D2.

- **D11 (the `mu` shape's SFR1 integral is the slowest to converge).** `mu`'s `h' = (1+x)^-2` is the only
  profile whose `F^(q)` has a non-negligible tail beyond `x = 120` (`~1/(q x)`); its minimum (`+0.0016`) is
  the closest to the pass line. With a longer `x` window the minimum falls, so `mu` cannot pass; the number
  is quoted as the numerically computed one, with the window stated.

- **D12 (the C4 control's first run failed on a missing import).** `twins/controls/C4_re_arith.py` used `np` without
  importing numpy; its first run in `g8shape_twins.out` died with `NameError: name 'np' is not defined` after
  C4a had passed. Fixed (import added, expression unchanged); C4a/C4b then reproduced `6.84313` kAU,
  `7.07401` kAU and the K3 identity to `4.44e-16` over 716,117 pairs, and the committed
  `g8shape_twins.out` is the clean rerun. **No number changed and no threshold moved.**

- **D13 (a count in the criteria commit message).** The commit message of `0b98fedf65` says "16 shapes"; the frozen
  document enumerates **15** (6 smooth monotone + 6 compact support + 2 two-piece + 1 cited SFA1 Gaussian).
  The document is the binding text; the commit message is not edited (no history rewritten). The run grades the
  14 computed shapes and cites the 15th.

- **D14 (the frozen 3-step `c` bisection was not run).** `FROZEN_CRITERIA.md` section 3.3 froze a refinement: between
  any two adjacent grid values whose S4 straddles a band edge, bisect `c` three times. It was not executed; the
  crossings are reported at the grid's own resolution, and **no value outside the grid is quoted as a pass**.
  What the grid already fixes, for the one shape that reaches the band: `din`'s canonical S4 is `1.1969` at
  `c = 1`, `1.1837` at `c = 1.5` (above the `1.1814` top), `1.1625` at `c = 2` (in band) and `1.1231` at
  `c = 3` (below the `1.1614` floor); alt is `1.2606`, `1.2425`, `1.2194`, `1.1719`. So the in-band window in
  `c` lies inside `(1.5, 3)` on both footings at grid resolution, and `c = 2` is the only frozen grid point
  inside it. The refinement would have narrowed the window's edges; it cannot change the verdict (the same
  member fails `P2b`, `P3` and `P4` at every `c`).

- **D15 (one path in one capture, normalized; one warning suppressed).** `g8shape.out` carried a Python
  `RuntimeWarning` line whose message contained the **absolute** path of `g8shape_common.py:114` (the
  `exp(-1/x)/x^2` division at `x = 0` inside the `cedge` derivative, both `np.where` branches evaluated). The
  path is rewritten to the repo-relative form in the committed capture — **no number changed** — and the
  script now passes `invalid="ignore"` so a rerun emits no such line. Every committed file of this lane is free
  of absolute repo paths (checked with `grep -rn "/Users/"`).

- **D16 (the termination line on every file; four capture-hygiene fixes after the results commit, no number
  changed).** (i) `tables.md` was regenerated so the line is its last line. (ii) `g8shape_bands.out` and
  `g8shape_witness.out` were regenerated: their scripts wrote the capture *before* the final line; the write
  now follows it, and every quoted number is identical (`M_c` `4.196e5`/`5.071e5`, the ratio `234.6`/`228.2`,
  the hard-cap counts `6/112`, `24/112`, `3/112` and `5/112`, `24/112`, `2/112`). (iii) `g8shape_twins.out` and
  `g8shape_det.out` carried the shell's `exit N` echo after the termination line; that one line is removed and
  the twins runner no longer writes its own stdout file (the shell redirect captures it). (iv) the two JSONs
  carry the line as a trailing `termination` field — the only form in which a valid JSON file can carry it — and
  the scripts now write that field.

---

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
