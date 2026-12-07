# EIM1 criteria (FROZEN; committed alone before any look-up result is read and before any script exists)

Lane: re-grade QX18's elliptical row (`closure_2026_11_06/QX18_elliptical_gate/`, the seven X-ray ellipticals of
Humphrey et al. 2006: NGC 720, 1407, 4125, 4261, 4472, 4649, 6482) with (a) MEASURED stellar mass functions (IMF) in
place of an assumed Kroupa one and (b) measured hot gas added to the baryons. Opened on the owner's "Yes, re-grade it"
(`closure_2026_12_07/OWNER_DECISION_2026-12-07i_ELLIPTICAL_ROW_REGRADE.md`, local 1d2051d0ad). Id check: no EIM1
directory existed at 19:15 UTC.

kappa = 1/2 FITTED. Canonical a0 = 9.360324825027975e-11, alt a0 = 1.1312035414413022e-10 m/s^2. Footings never
pooled. Form B, rule 6 and P9 stay ADOPTED. Not theory closed. Adopts nothing. **The gate table's word for G10d is NOT
changed by this lane; it stays FAILS (CF:40, +0.210 / +0.189 Kroupa) until the owner decides.**

**NOT BLIND.** QX18 already printed the Salpeter row (+0.071 / +0.053). Expectation written before any number, so it
can be wrong in public: row G lands near the Salpeter row and passes; row C lands between Kroupa and Salpeter and may
sit near or above the 0.15 line; the outward growth (D at 8 Re minus D at 2 Re > 0) remains in both rows. Hot gas
lowers D by a few hundredths at most.

## What is held fixed from QX18 (read-only, imported, never edited)

- The loader, the per-galaxy mass models (`make`: Humphrey's best-fit NFW + stars as the observed total mass M_obs(r),
  Hernquist stars with a = Re/1.8153), the law `glaw` (g^2/(a0 + g) = g_N, i.e. g = g_N/2 + sqrt(g_N^2/4 + a0 g_N)),
  `Mlaw`, the radii 2, 4, 8 Re, the line 0.15 dex. `qx18.py` is imported as a module (it runs its own main block on
  import and writes its own outputs; to keep QX18's files untouched the EIM1 script copies `qx18.py`'s source text and
  executes only its definitions, or imports it with its output writes redirected to a scratch directory; QX18's folder
  must show no change in `git status --short` after the run).
- **Statistic D**, per footing, never pooled: per galaxy d_i = mean over r = 2, 4, 8 Re of log10(M_obs(r)/M_law(r)),
  D = mean of the seven d_i. Also printed for every row: D at each radius (mean over galaxies at 2, 4, 8 Re), every
  d_i, every point, the median, and the outward growth D(8 Re) - D(2 Re).
- Error rows as QX18: galaxy-to-galaxy std(d_i, ddof=1)/sqrt(7), and the CFG32-style combination
  hypot(galaxy-to-galaxy, |D_row - D_Kroupa|). Also printed (reported only): the shift of D when every alpha moves by its
  quoted +1 sigma and -1 sigma. Errors are reported; the words are set by the line alone, as in QX18.

## Baryons in EIM1

M_b(r) = M_*(r) + M_gas(r), with M_*(r) = alpha-weighted Kroupa stars: M_*(r) = ups_krou L_K x integral over the
Hernquist enclosed-mass fraction F(r) = r^2/(r + a)^2 of alpha(r'), i.e. M_*(r) = ups_krou L_K x int_0^r alpha(r') dF(r').
alpha = (M*/L)/(M*/L)_Kroupa. ups_fit is never used for baryons (it was fitted with a halo).

### IMF source rule (fixed before the look-up)

1. Primary input: a stellar-population measurement (spectroscopic, gravity-sensitive absorption features: Na I 0.82,
   Ca triplet, FeH Wing-Ford, TiO, Na D and similar, full-spectrum fitting with IMF-sensitive models) of alpha for the
   galaxy itself. If several exist: the most recent with the widest radial coverage is primary; the others are listed
   beside, not graded.
2. Conversion: alpha quoted relative to Salpeter or Chabrier is converted to Kroupa with the paper's own stated factor,
   recorded. If a paper gives an IMF slope (e.g. bimodal Gamma_b) and not alpha, its own stated mass-to-light mapping is
   used; if it states none, the conversion used (with source) is recorded and the galaxy is flagged CONVERTED. Fallback
   factors only if the paper states none: Salpeter/Kroupa = that galaxy's own QX18 ups_salp/ups_krou (Humphrey's SPS
   ratio); Chabrier/Kroupa = 1.00.
3. No spectroscopic measurement of the galaxy's own: alpha from a published spectroscopic alpha-sigma relation at the
   galaxy's central velocity dispersion; the galaxy is flagged RELATION. The relation is chosen once, before any
   galaxy's alpha is read from it: the most recent spectroscopic alpha-sigma relation found whose coefficients are
   printed in the paper's text or a table and which is stated relative to Kroupa (or with a stated conversion). Central
   sigma: the value the relation's own paper uses for that galaxy if it lists it, else HyperLeda's central sigma,
   recorded with source.
4. Dynamical or lensing IMF estimates (they assume a dark-halo model) are recorded beside as INFORMATION only and never
   enter a graded row.
5. Count for the NOT EVALUABLE rule: a galaxy has "its own spectroscopic measurement" only if rule 1 applies with a
   value read at TABLE or TEXT level (or FIGURE-READ with a reading error). ABSTRACT-ONLY values are PROVISIONAL and are
   counted as their own measurement only if flagged so in the report; the count is printed both ways.

### Two graded IMF rows

- **Row G (global):** the galaxy's alpha applied to all its stars (alpha(r) = alpha constant). If the source quotes one
  aperture value, that value; if it gives only radial bins, the innermost bin's value (the aperture-spectrum reading).
  The aperture is recorded.
- **Row C (central):** where the galaxy has its own published alpha(r) gradient, alpha(r) is interpolated linearly in
  r/Re between the published points (projected radius taken as r; an approximation, stated), held at the innermost
  value inside the first point and at the outermost value beyond the last point, and integrated over the Hernquist
  light profile above. Where no gradient exists: alpha inside 0.4 Re (the Row-G value) and alpha = 1 (Kroupa) outside.
  The 0.4 Re radius is fixed now; if the look-up finds a different published generic radius, a row at that radius is
  printed beside as INFORMATION, and the frozen row is not changed.

### Hot gas

- M_gas(< r) at r = 2, 4, 8 Re from published X-ray gas masses for that galaxy: Humphrey et al. 2006 itself or another
  X-ray paper (an enclosed-mass profile, enclosed masses at radii, or a published density model integrated in 3-D).
- Distances: radii are scaled by D_Humphrey/D_source and masses by (D_Humphrey/D_source)^(5/2) (X-ray gas mass from
  emission measure). Between published radii: log-log interpolation. Beyond the outermost published radius: the
  outermost published log slope is extended and the point is flagged EXTRAPOLATED. Inside the innermost: the innermost
  log slope extended, flagged.
- No gas mass published for a galaxy: zero in the graded rows, flagged NO-GAS, and an UPPER-BOUND row is printed that
  gives that galaxy, at each radius, the largest M_gas/M_*(Kroupa) found among the galaxies that have one.
- Every row is printed with and without gas.

### Rows printed

Kroupa (alpha = 1), Salpeter (QX18's ups_salp/ups_krou), G, C, each with and without gas; the upper-bound gas rows
where needed; the INFORMATION rows (dynamical alphas, other-radius row C). Graded rows: **G + gas and C + gas.**

## Words, per footing

- **ROW PASSES ON MEASURED INPUTS:** |D| <= 0.15 for both row G + gas and row C + gas.
- **ROW STILL FAILS:** |D| > 0.15 for both.
- **IMF-GRADIENT-DEPENDENT:** they split; the word says which passes.
- **NOT EVALUABLE:** a control (K0, K1, K2) fails, or a MUTATE does not bite, or fewer than 4 of the 7 galaxies have a
  spectroscopic measurement of their own; the numbers are then printed as INFORMATION.
- One line per row: whether the outward growth D(8 Re) - D(2 Re) > 0 remains.

## Controls (before any word)

- **K0:** the EIM1 code path with alpha = 1 and no gas reproduces QX18's D = +0.210 / +0.189 to 1e-3 (against QX18's
  printed +0.2099 / +0.1888 four-decimal values, |diff| <= 1e-3); with alpha_i = ups_salp/ups_krou (QX18's Salpeter
  factor) and no gas it reproduces +0.0711 / +0.0528 to 1e-3. Row-C code path with alpha = 1 everywhere also reproduces
  the Kroupa value.
- **K1 (planted):** seven synthetic galaxies with the real galaxies' L_K, Re and light profile, whose observed mass is
  set exactly to M_law(alpha_true = 1.6 x Kroupa stars) at every radius (per footing). Graded with alpha = 1.6 through the
  row-G path: |D| <= 0.01; graded with alpha = 1.0: D >= +0.05 ("clear positive"). The same through the row-C path with a
  planted central-only alpha (1.6 inside 0.4 Re, 1 outside): grading with that alpha gives |D| <= 0.01, grading with
  alpha = 1 gives D > 0.
- **K2 (sign of gas):** for every galaxy and radius, adding a positive gas mass lowers the point (d strictly smaller).
- **MUTATE twin** (`--mutate`, separate outputs `eim1_MUTATE.out` / `.json`): (i) every alpha replaced by 1/alpha;
  (ii) separately, gas subtracted instead of added. Each is applied to the graded rows G + gas and C + gas. Each bites if,
  on each footing, it changes that row's word OR moves its D by more than the row's galaxy-to-galaxy error. The twin
  exits 1 if any mutation fails to bite on any graded row and footing. Written now: if the measured hot gas is small,
  mutation (ii) may not bite; then, by this rule, the word is NOT EVALUABLE and the numbers are printed as information.

## Lean

`EIM1.lean`: the printed graded comparisons as integers (D in units of 1e-3 dex against 150), the record's `decide`
pattern (as MGMI1.lean). `EIM1_MUTATE.lean`: one planted false comparison, must fail. Both exit codes recorded.
Compile: `cd fable_independent_2026/lean_2026 && PATH=/opt/homebrew/bin:$PATH lake env lean <abs path>`.

## Look-up scope

Public pages only (arXiv abstract / HTML / source, ADS abstract, journal abstract and open tables, CDS / VizieR),
anonymous, no account, under 50 MB, queries by galaxy name and generic terms only. Every value goes in `EIM1_INPUTS.md`
(value, error, radius range, arXiv id or DOI, table / section, a short verbatim quote, flag TABLE / TEXT / FIGURE-READ
(with a reading error) / ABSTRACT-ONLY = PROVISIONAL) and the values the script reads in `eim1_inputs.csv`; those two
files are committed alone before any re-graded number. A galaxy with nothing found is recorded as nothing found.

## Departures

None allowed after the fact. A departure, if truly needed, is its own file committed alone before use and marked POST
RESULT.
