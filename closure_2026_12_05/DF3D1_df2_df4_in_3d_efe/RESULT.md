# DF3D1 result: with the external field solved natively, static form B does not host DF2 or DF4, at any distance the literature allows

Criteria `FROZEN_CRITERIA.md` (committed alone, local 7d8c35cbee). Departure D1 (RB2's Plummer scale) and the script
were committed before any number (local 0e22382625). kappa = 1/2 and 5.41 FITTED. Footings never pooled. CQ2
UNDECIDED. Adopts nothing. No line here says the data confirm, support or rule out a theory.

## Word: STATIC FORM B DOES NOT HOST THEM (canonical and alt). Every galaxy word is EFE FAILS.

Gates: K1 (N and ISO equal RB2 to 0.0000), K2 (all solves converged), K3 and MUTATE all pass.

| | DF2 canonical / alt | DF4 canonical / alt |
|---|---|---|
| sigma_obs | 8.5 (+2.3 / -3.1) | 6.3 (+2.5 / -1.6) |
| Newton (swept) | 7.33, z +0.40 | 7.10, z -0.30 |
| isolated law | 19.99 / 20.89, z -3.16 / -3.32 | 18.65 / 19.49, z -2.74 / -2.85 |
| **EFE at the projected distance** (most favourable) | **17.01 / 17.74, z -2.56 / -2.72** | **18.18 / 18.99, z -2.67 / -2.78** |
| d3 needed for EFE consistency | <= 50 kpc (MH x1, canonical; never on alt); <= 69 kpc (MH x2) | <= 50 kpc (canonical); <= 62-69 kpc (MH x2) |
| d3 under S-HST / S-JWST / S-SBF (median) | 1458 / 575 / 1413 kpc | 1325 / 2114 / 1826 kpc |
| P_EFE in every scenario | 0.000 | 0.000 |

## What it says

- **The record's own field equation gives a much weaker external-field effect than the usual recipe.** At DF2's
  projected 79 kpc, the native solve lowers the prediction only from 20.0 to 17.0 km/s. (The quick algebraic EFE
  estimate gave about 12-13 km/s; the solved field does not.) Reaching the data needs DF2 within about 50-70 kpc of
  NGC 1052 in 3D, and twice the host mass.
- **The measured distances put both galaxies far beyond that.**
  - The TRGB distances against NGC 1052's SBF, PNLF or group distance place DF2 0.2-3 Mpc and DF4 0.4-3.8 Mpc from NGC
    1052 (16-84 % ranges). The medians are 0.6-2.1 Mpc, against NGC 1052's virial radius of about 390 kpc.
  - The literature disagrees by up to 4 Mpc on these distances, but no scenario brings either galaxy within 70 kpc.
- **Consequence for the sweep idea.** At those distances DF2 and DF4 are probably not hosted at all. Then neither a
  sweep (it needs motion through a host's standing clock) nor tides (RB2: TIDES CANNOT REACH even at projection) nor
  the external field reduces form B's prediction. Form B predicts about 19-21 km/s against the observed 6-9.
- **Both galaxies stay where row 36 already had them: below the form, now with the hosted escapes closed one by one.**
  - sweep: MOVE withdrawn; SKM1 found no key; the SKM2 key failed its blind audit (SKA1);
  - tides: RB2;
  - external field: this lane.

## Limits

- Wolf's global estimator, isotropic, a Plummer profile; DF2's tracer is partly globular clusters. None of these moves
  a 17-to-8.5 km/s gap of about 2.6 sigma by itself, but a full anisotropic, tracer-specific model is not done here.
- The host is a point law mass (1e11 Msun, brackets x0.5 and x2). NGC 1052's group mass beyond that is not modelled;
  x2 is the bracket.
- The distances are as looked up (Opus, primary-text verified except where the criteria say otherwise). The DF2
  distance is itself in tension (HST 21.7 against JWST 17.6).

## Files

`FROZEN_CRITERIA.md`, `DEPARTURES.md`, `df3d1.py`, `df3d1.out` / `.json`, `df3d1_MUTATE.out` / `.json`.
