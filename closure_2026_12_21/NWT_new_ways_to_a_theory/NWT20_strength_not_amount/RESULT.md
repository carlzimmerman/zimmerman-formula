# NWT20 RESULT: FAILS AT CMB, both footings. 5.41 is an amount, not a strength

Canonical (a0 9.3603e-11): **FAILS AT CMB.** Alt (1.1312e-10 m/s^2): **FAILS AT CMB.** a0 does not enter this test, so the two footings read the
same numbers. UNREVIEWED. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED.

## In plain words

The early universe seems to hold 5.41 times more cold dark energy than ordinary matter, while galaxies want almost none. We asked whether
there could be much less of it, pulling harder. The oldest light, the microwave background, says no. We let the extra pull change freely with time,
separately for cold on cold and cold on ordinary matter, and let everything else in the fit move too. Taking away about 6 per cent of the cold is
tolerable, 15 per cent is not, and half is far off. The reason is simple: a stronger pull changes how lumps grow, but not how fast the
smooth universe expands, and the pattern in the light records both. The other version, keeping the full amount but letting it
fall differently, does not empty the galaxies without spoiling the gas between them or the larger structures, in every form we ran.

## The numbers (branch B: less energy, stronger pull)

Planck (CamSpec NPIPE) + ACT DR6 below l 4000. Delta is the worsening of chi2 against the full amount with the same freedom.

| share of the full amount | Delta, strengths free | also dark radiation free | h and n_s the fit then needs |
|---|---|---|---|
| 0.95 | +8.1 | | 0.70, 0.98 |
| 0.90 | +14.4 (+40.5 with no extra pull) | | 0.72, 1.00 |
| 0.80 | +41.8 | | 0.78, 1.03 |
| 0.65 | +116 | | 0.88, 1.09 |
| 0.50 | +283 (+3033 with no extra pull) | +233 | 1.02, 1.15 |
| 0.33 | +676 | +681 | 1.26, 1.23 |
| 0.185 (equal to the baryons) | +1219 | +1222 | 1.59, 1.33 |

- **The amount:** at most 6 per cent less (Delta 9), at most 15 per cent less (Delta 25), whatever the strength within the premises below.
  The upper side was not bounded: f = 1.05 is 2.8 better.
- **The pull at the full amount:** consistent with gravity's own. One-sigma errors: cold on cold 0.17 / 0.026 / 0.020 / 0.035 at z = 10^4 / 2000 / 800 /
  100; cold on baryons 0.11 / 0.054 at z = 3000 / 500.
- **The fits do not use the idea.** At f = 0.5 the best strengths are mixed in sign, not twice gravity. Most of the recovery comes from
  the expansion rate today and the tilt, which end far from every measured value (no such data were used; they would only add to Delta).
- **Fits are upper bounds.** A search can miss a lower chi2 by a few units, or more at the far end. The steady climb from 0.95 to 0.185 is the evidence.

## What can be traded for what

| | can a strength replace it? |
|---|---|
| energy of the cold, in the expansion | no: a force between lumps does not act on the smooth part |
| its pull on photons (wells) | only partly. Exact (Lean): a smaller amount copies both sources of the wells only where the wells do not change in time, whatever the force |
| its pull on baryons and on itself | yes in principle, but the data hold both near gravity's value |
| everything at once, expansion included (branch A) | yes, exactly, and it is only a new name: s x f is what counts. A strength that is weaker inside galaxies speeds the cold up, and the weight that arrives is the same (Lean) |

**The expected short argument is wrong.** The ratio (damping length)/(sound horizon) was meant to fix the energy alone. Halving the cold moves
it by only 1.6 per cent; 9 per cent more baryons, or N_eff 2.3, would undo that. The no-go rests on the full spectrum.

## Premises of the no-go

1. Gravity is general relativity for the expansion and for light; the law is inert at z about 1100 (CMB3 A1).
2. The extra pull is attractive or repulsive, varies freely in time at the stated nodes, and is the same on all scales inside the horizon. A
   strength that depends on scale was not run.
3. The carrier's own energy is not charged, and no extra baryon-baryon pull is included. Both favour the idea.
4. Power-law starting lumps, standard recombination, no other new energy except the dark radiation of the rescue.

## Branch C: the full amount, falling differently

- **Cold blind to the law, pushed by baryons, pushed by the law, wave support:** ALREADY DONE, excluded on both footings, X57
  `README.md` M1 to M4 (correction A1 leaves them standing) and DCS1. **Environment switch:** BI1, FAIL at B0.
- **Cold that repels itself** must do so at 29 (canonical) / 205 (alt) times gravity to leave no more than X57's 0.0354 / 0.0049 of
  the baryon mass. The forest's gas lumps at z = 3 then fall to 0.037 / 0.034 of normal. FAIL.
- **Cold that falls less.** Constant: the forest allows only 5 per cent less, and galaxies still fill. Switched at z = 3: a push that keeps
  galaxies empty cuts large-scale growth to 0.37 or less. FAIL.
- **Open:** a late push of finite range (about 0.1 to 1 Mpc) that starts after z = 3. The record's walls for groups and clusters, which need
  their cold, stand against it, but it was not computed.

## Checks

- Controls: patched code with zero strengths against the unpatched code, Delta chi2 -0.003; extra growth power 0.2624 against 0.2638 analytic; F1A's
  stored chi2 reproduced to 0.001. Growth control 0.787089 (X22).
- MUTATE: the pull counted in the expansion (branch A) gives ALLOWED at both shares, exit 1. For branch C, dropping the forest line gives a
  survivor, exit 1.
- Lean: `NWT20.lean` exit 0 (5 theorems, standard axioms); `NWT20_MUTATE.lean` exit 1 (all 4 twins fail).
- A solver fault in the first version gave wrong spectra and was found and repaired before any quoted fit (`DEPARTURES.md` D3).

## Not done

Growth, Bullet cluster, galaxies and G11a for branch B (the lane stops at the first fail). No published limit on a long-range force in the cold sector
is on the record, and none was looked up. No blind review. A polish of the far fits.

Expected outcome, written before: FAILS AT CMB 0.9, Delta above 1000 at 0.185, amount fixed within 10 per cent. Right on all three; wrong on the short argument.

## Files

`build_class.py` (patch and build), `nwt20_lib.py`, `nwt20_controls.py`, `nwt20_background.py`, `nwt20_fit.py`, `run_fits.sh` (logs `run_fits.log`,
`run_fits_part1.log`), `parts/`, `nwt20_grade.py`, `nwt20_fall.py`, `NWT20.lean`, `NWT20_MUTATE.lean`, `compile.sh`, `env.sh`.
