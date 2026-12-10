# OSP1 departures from the brief and from FROZEN_CRITERIA.md

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41, L* FITTED.

- D1 (before the freeze, disclosed in FROZEN_CRITERIA.md). M_c is the cold mass in excess of the edge density, not
  the total. Reason: hand arithmetic showed that at n_e = 100 n_2 the uniform edge density alone fills R3 with mass
  comparable to X M_b at 300 km/s. That would make the planted rigid control K1 read GATHERS for a reason that has
  nothing to do with gathering. The total is printed beside every cell. The excess reading is the conservative one for
  the CLOSED word.
- D2 (from the brief's wording). The brief asks for "the radius of the unsupported core". c_cap rises with density, so
  the core inside r_* is the supported part and the outer shell r_* < r < R3 is the unsupported part. The script
  prints r_* and the shell's mass fraction. FROZEN_CRITERIA.md already states it this way.
- D3 (from FROZEN_CRITERIA.md T2). The frozen scan range was [10, 3000] km/s. Below about 21.2 km/s (canonical) and
  23.3 km/s (alt), R3 <= r_in = 1 kpc and the galaxy model is undefined. The scan therefore starts there. Every
  v_crit lies between 57 and 97 km/s, well inside the range.
- D4. The envelope check used 400 pairs, against the frozen ">= 200".
- D5. T3(b) and T3(d) use a cluster model: flat 1000 km/s, r_in = R3/50, with a harmonic core. Its D(0) is
  (1000 km/s)^2 (ln 50 + 1/2). T3(a) uses the brief's depth (1000 km/s)^2 ln 50 exactly.
- D6. The first run of the K1 control covered only the primary cells. The script was corrected to run K1 on every
  T1 cell, as frozen, before any file was committed. All 216 read ABSENT. The main, MUTATE and SI outputs come from
  the corrected script.
- D7. The main run prints no numerical warning. The MUTATE run prints one scipy IntegrationWarning (round-off) on an
  excess mass near zero; it has no effect on any word.
- Not done: no Lean file (none was requested; the LOCK-type hydrostatic identity is FPC1 A11's). No self-gravity of
  the cold part (argued in RESULT.md to favour ABSENT). Nothing about the forest's underdense regions.
