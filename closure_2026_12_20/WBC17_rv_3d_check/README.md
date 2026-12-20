# WBC17: Gaia DR4 radial-velocity (3D) check of the published new companions

Criteria: `FROZEN_CRITERIA.md` (committed before any target RV was fetched). Scripts: `WBC17_fetch.py` (Gaia DR4
`gaia_source`, 978 of 979 ids; host B of Zimmerman 226, 4209855720108009600, is in `all_source_astrometry` only and
has no RV), `WBC17_classify.py`. Tables: `WBC17_gaia_rv.csv`, `WBC17_rv.csv`. Figure: `WBC17_rv.png`.

Interpretation recorded after fetching: DR4 writes `rv_invalid_reason = 0` (a bitmask) for "no invalid reason";
the criteria said "null". 0 or null is read as valid; every star with an RV has 0.

## Result

| batch | companions | no RV for C | no RV for host | COMOVING_3D | BOUND_3D_N | NOT_BOUND_3D |
|---|---|---|---|---|---|---|
| WBC14 v1.1 (resolved binaries) | 262 | 160 | 63 | 38 | 0 | 1 |
| WBC16 (acceleration hosts) | 98 | 56 | 26 | 15 | 1 | 0 |

**54 of the 55 testable companions are 3D-consistent with a Newtonian-bound pair** (53 agree in radial velocity
within 3σ + 1 km/s; 1 differs but within the remaining escape-speed room). Median |ΔRV| 2.8 km/s against a median σ
of 3.0 km/s; 11 agree with σ < 2 km/s and 22 within 2 km/s outright.

**Mutation (shuffled C velocities, 20 runs):** COMOVING_3D fraction 0.964 real against 0.336 mean (max 0.455)
shuffled, so the test discriminates.

**The one NOT_BOUND_3D: Zimmerman 266** (Gaia DR4 1967171682449670016, WBC14). RV(C) = −59.2 ± 1.3 km/s against
the host centre-of-mass −49.0 ± 0.7 (6.9σ). Caveats: host A has `rv_renormalised_gof` 32.7 (RV-variable, likely a
spectroscopic binary itself), host B has only 3 RV transits, and A and B differ by 10 km/s from each other; C vs A
alone is 5.5 km/s (3.1σ). Its sky-plane v/v_esc was already 0.985. Per the criteria it was a candidate
retraction; **Carl's decision (2026-12-20): keep it listed with a flag** (`CARL_DECISION_2026-12-20_ZIMMERMAN_266.md`).

WBC16 results carry the caveat that the host's unseen inner companion can shift its RV; the inner orbit is not removed.
