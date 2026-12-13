# QW5_BOLTZ2 SOURCES

Every file this lane read, with the commit pin of its last change on branch main at the time of
the run (`git log -1 --format=%h -- <path>` from the repo root).  All are READ-ONLY references:
this lane writes only inside `qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/`.

## The wave brief and status

| file | pin | what was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | 393f0a9049 | the lane rules: write only in the lane folder, pathspec commits, FROZEN first and alone, no network, no fabricated numbers, the termination line, DEPARTURES/SOURCES, twins/controls |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | 28a211c376 | the wave-5 dispatch record; QW5_VERIFY_NUM's finding that QW4_BOLTZ reproduces only with `--fast` and that its REPORT's C1 = 233 is stale against 228.142 |

## The predecessor lane (read in full)

| file | pin | what was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/FROZEN_CRITERIA.md` | a262e77fd9 | L1-L4, C0/C1 thresholds, the MUTATE predictions, the settings — the frozen basis this lane re-freezes (its own FROZEN_CRITERIA.md, commit 0296028457) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/REPORT.md` | 321eb6f521 | the four named kills: z_rec 1281.4 vs 1090.03; L1(b) 76.7x; L2 l_peak/l_A 0.66; L3 not measurable; C1 228.1 |
| `qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/DEPARTURES.md` | 321eb6f521 | D1 (L2's correction), D2 (the recombination choices: f = 1.0, the 0.25 helium prefactor), D3 (the optical-depth rescaling), D10 (the slip sign) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/qw4_boltz_recomb.py` | 849698cc47 | the ad-hoc history reproduced as TWIN M3 (`twins/m3_legacy_recomb.py`): Saha above z = 1500, Peebles with x^2 and C = 1/(1+K Lambda_2s n_H(1-x)), the 0.25 helium prefactor, no reionisation |
| `qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/qw4_boltz_rhs.py` | 321eb6f521 | the hierarchy RHS, the Einstein sector and the Lean DRV1 reductions — copied into `qw5_boltz2_rhs.py` (physics unchanged) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/qw4_boltz_solve.py` | 849698cc47 | the solver, the tight-coupling switch, the late-time truncation and the line-of-sight projection — copied into `qw5_boltz2_solve.py` (physics unchanged except the declared amplitude-rescaling removal, DEPARTURES D3) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/qw4_boltz_checks.py` | 849698cc47 | the frozen statistic `max_l abs(dC_l)/(C_l cv)` and the C0 CAMB comparison — copied in form into `qw5_boltz2_checks.py` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/recomb.out` | 321eb6f521 | QW4's x_e table (z = 6000..0) used only to confirm the TWIN M3 reproduction |
| `qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/QW4_BOLTZ_results.json` | 321eb6f521 | QW4's measured values, cited for the before/after table |

## The record's parameters and physics references

| file | pin | what was taken |
|---|---|---|
| `closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json` | 215ea5a09c | the B2 fit: h, omega_b, omega_c, ln(1e10 A_s), n_s, tau — the only cosmological input of this lane |
| `sol61_push/recombination_and_structure_growth/atomic_recombination/atomic_checks.py` | 11b994fee3 | the three-level closed form this lane's C factor implements: C = (Lambda_2s + R_esc)/(Lambda_2s + R_esc + beta_2) with R_esc = 8 pi H/(lambda_alpha^3 n_H(1-x)) and beta_2 = alpha_B n_q exp(-E_2/kT); the same record lane also writes the alpha_B fit and the E_2 = chi/4, E_21 = 3chi/4 split |
| `real_research/reviews/mi_recombination_why_2026.py` | 0cdd21a0a3 | the physics statement that the net rate to the ground state is throttled by the 2s->1s two-photon rate Lambda_2s ~ 8.22 s^-1 (the bottleneck the C factor encodes) |
| `book/figures/ch10_recombination_saha.py` | e5ed45747d | the record's own statement that Saha gives a hot midpoint and the full (Peebles) non-equilibrium treatment moves the half-ionisation to z ~ 1100 (this lane: x_e = 0.5 at z ~ 1280 and the visibility peak at 1089) |

## The reference code (local, no network)

CAMB 1.6.6 (installed in the Python environment at
`/opt/homebrew/Caskroom/miniconda/base/lib/python3.13/site-packages/camb`) is the lane's
cross-code reference, used exactly as QW4_BOLTZ used it:
- `camb.CAMBparams`, `camb.get_results`, `get_derived_params()` -> zstar, rstar, thetastar,
  zdrag, rdrag, zeq;
- `get_total_cls(CMB_unit='muK')` -> D_l = l(l+1)C_l/2pi in muK^2 (this is what CAMB returns
  from that call; the lane converts to C_l before applying the record's statistic);
- `get_background_redshift_evolution(z, ['x_e'])` -> CAMB's own Recfast x_e(z);
- `camb.recombination.Recfast` -> its default parameters, printed in `camb_ref.out` (fudge 1.125,
  fudge_He 0.86, Heswitch 6).  The default model IS Recfast, which is why a RECFAST-type solver
  can and does hit zstar = 1090.03.
No network was used.  The `hyrec` model is not built into this CAMB binary (checked; irrelevant
to this lane because the reference is Recfast, the same family as the lane's solver).

## What this lane did NOT take from any source

No number was copied from a source into a result: every measured value in REPORT.md is printed by
this lane's own scripts (`recomb2.out`, `conv.out`, `checks2.out`, `twins/*.out`,
`twins/controls/controls.out`, `QW5_BOLTZ2_results.json`).  The CAMB reference values are
computed at run time by `qw5_boltz2_cambref.py` and `qw5_boltz2_checks.py`, not hard-coded
(they appear as literals only in FROZEN_CRITERIA.md, where they are the frozen lines, and in the
printed comparison text).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
