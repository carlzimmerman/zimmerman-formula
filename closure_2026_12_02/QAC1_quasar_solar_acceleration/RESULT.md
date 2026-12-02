# QAC1 RESULT: the Sun's acceleration from the Gaia DR4 quasar glide

2026-12-02. Criteria `FROZEN_CRITERIA.md` (local 1ab246e289 / origin 806832e7eb) and amendment A1 (local 81e3c362a6 /
origin 6d3f3cc51e) were committed before any data. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays
ADOPTED. Adopts nothing.

## Verdict (frozen rule, section 5)

**Form B is EXCLUDED and LCDM's predicted halo is CONSISTENT, on both footings and at all four R0. The like-for-like word
is PREDICTED HALO PREFERRED on both footings.** The secondary A1 label (central baryons, s = 1) reads **LEVEL** on both
footings: form B is 4.4 to 5.7 sigma away, but no LCDM mass comes within 2 sigma (the nearest is 2.63 sigma, the
heaviest halo).

The measured value is **above both bands**:

- **Measured (DR4):** g_R = **2.668 +- 0.120e-10 m/s^2**. The error is the total: stat 0.049, l_max 0.024, magnitude 0,
  4 % floor 0.107. A = 5.82 +- 0.11 microarcsec/yr toward (ra, dec) = (267.1, -33.8) deg, (l, b) = (356.1, -3.0).
  From 2,150,487 sources, 2,150,225 of them kept after clipping.
- **Bands and distances at R0 = 8.122:**

  | Model | Band (e-10 m/s^2) | Distance d | Label |
  |---|---|---|---|
  | Form B canonical | 1.889-2.199 | 3.92 | EXCLUDED |
  | Form B alt | 1.982-2.299 | 3.08 | EXCLUDED |
  | LCDM | 2.087-2.519 | 1.25 | CONSISTENT |

  At R0 = 8.34, d_F is 4.40 / 3.58 and d_L is 1.80; the words are the same at all four R0.

The value read as a circular speed is sqrt(g R0) = 259 km/s at 8.122 kpc. That is above form B's sealed P2_Vc_R0 band
(217.6-240.0) and at the top of the predicted halo band (228.7-251.3). Plainly, the glide is high for both models, and
form B's band sits lower, so it is the one excluded.

## Checks (all printed in `qac1_dr3.out`, `qac1_dr3_MUTATE3.out`, `qac1_selftest.out`)

| Check | Result | Outcome |
|---|---|---|
| R1 rehearsal (DR3) | A = 5.31 +- 0.32 against Klioner+21's 5.05 +- 0.35; direction (265.7, -37.5) within 2x their errors; g_R = 2.42e-10 > 0 | PASS |
| T1 injected glide | recovered exactly; g_R moved by the injected amount | CAUGHT |
| T2 injected spin | glide moved 0.00 | PASS |
| T3 g_R sign flip | the R1 sign test fails and T1 fails | CAUGHT |
| Synthetic self-test | recovered the input | PASS |

DR4 columns were as frozen (no substitution, no departure entry needed).

## Red team (information only, written after the DR4 fit; `qac1_redteam.py` / `.out`; labels unchanged)

| Variant | g_R (e-10, stat) |
|---|---|
| Frozen baseline | 2.668 +- 0.049 |
| unreliable_astrometry kept (2,827,692 sources) | 2.667 +- 0.049 |
| 6-parameter only | 2.672 +- 0.049 (5-parameter: 2,838 sources, uninformative) |
| G < 20 | 2.704 +- 0.053 |
| DR3-selected sources, DR4 motions | 2.701 +- 0.053 |
| Sources new in DR4 | 2.590 +- 0.149 |
| **\|b\| > 30 deg** | **2.558 +- 0.087** |

**The plane cut is the one weak spot, and it is stated plainly here.** Run with the frozen budget (stat 0.087, l_max
0.024, floor 0.102, total about 0.137), the |b| > 30 subsample gives:

| Model | Distance d | Label |
|---|---|---|
| Form B canonical | 2.6 | IN TENSION |
| Form B alt | 1.9 | CONSISTENT |
| LCDM | 0.3 | CONSISTENT |

Like for like, that would read LEVEL. The shift from the baseline (0.11) is about 1.5 sigma of the subsample
difference, so it is not significant in itself. Still, the alt-footing exclusion is not robust to a plane cut the
criteria did not freeze. The canonical footing stays at least IN TENSION in every variant.

## Other caveats

- **The model floor dominates the error.** It is 4 % of g_R, carried from MWB1's 2 % V_c floor. The Sun's peculiar
  acceleration from the bar and spiral arms could be larger, and if it were the distances would shrink. The floor was
  frozen before data and is not changed here.
- **The DR3 rehearsal is not a result.** Its own value (2.42 +- 0.24) lies inside the LCDM band and at the top of the
  alt band. DR4 moved up by 0.25 (about 1 sigma of DR3).
- **Vertical (information only):** a_z = -0.14 +- 0.06e-10. Both models predict about -0.04e-10. The forecast said the
  vertical component separates the models by under 0.1 sigma, and it does not separate them. The azimuthal component is
  g_phi = -0.18 +- 0.05e-10; both models predict 0, so this is a non-axisymmetric pull, unscored.
- **Like for like is not symmetric.** L has four masses to choose from and form B none. "Never confirmed, never LCDM
  excluded" applies in both directions.

## Data and route

- Both files were fetched from ESA's TAP service by the owner's logged-in run (DEPARTURES.md D1, "Yes, use login").
  - DR3: job c3ded7ce-..., 1,614,173 rows, sha256 7cded2ce...
  - DR4: job 97eacdb8-..., 2,827,692 rows, sha256 12a1ee61...
  - The queries are in `fetch_dr3.out` and `fetch_dr4.out`. The data files are kept out of git, under `data/`.
- No Lean certificate and no Zenodo deposit: nothing goes toward a deposit without the owner's go. If it does, the
  certificate covers each d against 2 and 3.

## Post hoc red team of the assumption g_R = V_c^2 / R0 (information only; `RED_TEAM.md`)

The glide sits 20-28 % above every direct V_c(R0)^2 / R0. Those are the DR4 self-built curve's 229, Eilers' 229 and
GRAVITY with the Sgr A* proper motion, about 235. The gap is 2.7-3.9 sigma with the 4 % floor included. Known bar,
spiral and LMC pulls add only a few percent. Read against the direct V_c, both forms are CONSISTENT and the comparison
is LEVEL on both footings. **The exclusion does not survive that reading.** It rests on the glide being the
axisymmetric radial force, and the direct data say it is not. The frozen labels above are unchanged.
