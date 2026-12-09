# Wave 5 brief (2026-12-09): symbolic-regression combinations

**State (verified):** form B 10/5/2; ceiling 11/4/2 (12/3/2 only under P4R1); kappa FITTED and
closed from every route (channel count, non-channel structures, two-fluid, CMB); G10c FAILS with
three independent no-gos — inclination (G10C_BIAS), instantaneous key (G10C_KEY), velocity
estimator (G10C_DISP). The 105 HUDs and SPARC's faint quartile sit at the same g_bar, Sigma_b, j_b
and f_gas and differ by 0.65 dex. The A4 history-key lane (HISTKEY) is running separately.

**What this wave is.** A finite, pre-registered symbolic-regression search over the three live
mathematical questions. It is NOT a claim to exhaust all mathematics: every lane searches a stated
grammar (operator set, max complexity, max parameters). A no-go is a no-go over that grammar, and a
hit is a description unless it carries a structure and passes the independence test. PySR is
verified working on this machine (`PYSR_OK`); if a lane's loss cannot be expressed in PySR, use a
grammar/GA enumerator and say so.

**Standing rules:** write only in your own folder under
`deepseek_push/AGENTS_2026_12_09_WAVE5/<LANE>/`; use only committed data; no network; adopt
nothing; change no gate word; footings never pooled; kappa = 1/2 and 5.41 remain FITTED; fabricate
no number; the parent re-runs every script.

## Lane 1 — SR_LAW: can any compact function reconcile the 105 with SPARC?

- Build the per-object table from the committed loaders (`G10C_KEY/keydata.py`, `G10C_BIAS`'s SPARC
  chain): `Delta = log10(g_obs) - log10(g_bar nu(g_bar/a0))` for the 105 and for SPARC (all, faint
  quartile, gas-rich). Features: `log10 g_bar`, `log10 Sigma_b`, `log10 j_b`, `f_gas`,
  `log10 M_b`, `log10 R`, `log10 sigma_v` if on record, `log10 sSFR`/age/color if on record,
  environment/companions if on record.
- Search `Delta = F(features)` with PySR (operators `+ - * / square exp log sigmoid`; max
  complexity 30; max 4 fitted constants), with a physical constraint: the law's boost is multiplied
  by `S = clip(exp(F), 0, 1)` or `nu` is modified, so the key cannot exceed 1.
- Acceptance (all must hold): hold-out test AUC >= 0.8 for "is a 105" vs SPARC faint; median
  separation >= 0.5 dex of the 0.647; SPARC faint inside its CI; G10a rms <= 0.0660; <= 4
  parameters. A step narrower than 0.2 dex in any continuous key is theatre and is rejected.
- If no expression passes, report the no-go over the grammar and the best 50. If one passes, give
  the expression, its parameters, the train/test residuals, and the first measurement that would
  kill it.

## Lane 2 — SR_KAPPA: any expression for 1/2 or 0.4607 not yet in the ledger?

- Constants: `2, pi, e, Z=sqrt(32 pi/3), 8 pi/3, 32 pi/3, 4 pi, Omega_L (0.685 and 1), H0, c, G,
  rho_DE, hbar`; operators `+ - * / ^ integer powers, sqrt, log, exp`; complexity <= 12.
- Targets: exactly 1/2 and 0.4606588659617806. Use PySR with a constant target and an enumerative
  grammar for completeness; report every expression within 1e-6.
- The bar: an expression is a CLUE ONLY unless it names a structure in the record's action and
  passes the independence test (`kappa_law -> 0.4` must move or kill it). The constant combinator
  already found only the literal 1/2 and the tautology `0.461 = Z/(4 pi)`; do not re-report them as
  hits.
- Report the best 20, labelled clue/numerology/tautology, and the no-go over the grammar.

## Lane 3 — SR_SCREEN: any <= 3-parameter screen beyond the 53 templates?

- Search `S(log10 T, log10 g_ext)` over nested compositions (PySR or a grammar/GA) with <= 3 fitted
  constants, against the frozen ALT1 anchor bands: SS >= 0.98, WB/DW/SP <= 0.02, Pal 4 <= 0.02;
  min feature width >= 0.2 dex; S in [0,1].
- Acceptance: 5/5 on both footings with <= 3 parameters and no feature narrower than 0.2 dex. A
  4-parameter pass already exists (HALI2's m=15 band-pass) and is NOT a hit; this lane asks whether
  a 3-parameter composition can do it.
- A screen hit is not a carrier hit: the S' key-variation obstruction (SEF3) still applies; state
  that explicitly. If no expression passes, report the no-go over the grammar and the best 50.
