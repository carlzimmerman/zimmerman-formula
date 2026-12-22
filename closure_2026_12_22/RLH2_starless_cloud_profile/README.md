# RLH2: how the gas of the starless cloud J1351+0039 thins out from its centre

**Word on both footings: FRAGILE CANNOT TELL. The law on its own HOLDS** (chi^2 7.2 canonical, 6.6 alt, for 7 degrees of freedom; p 0.41 / 0.47). The deliberate-error check failed as I had written it; see below.

Rules: `CRITERIA.md`, committed alone (f1a67b0a0f) before the figure was opened. Data: the seven ring averages in Figure 5b of arXiv:2612.06403 (two VLA, five FAST), read from the vector file of the figure (`rings.tsv`) and a second time by eye (`rings_second.tsv`; differences under 2 per cent).

## In plain words

A cloud of gas without stars is held together either by the law acting on its own gas, or by a halo. The law makes it wide and faint, a halo of usual concentration makes it compact and bright. The published rings do not separate the two. The law fits them well with one free number. So does a halo, if its concentration is well under the usual value.

| model | chi^2 (canonical / alt) | degrees of freedom | what it needs |
|---|---|---|---|
| the law, one free number | 7.17 / 6.64 | 7 | distance 4.2 / 4.1 Mpc (published 3.6 +- 0.7) |
| halo, concentration drawn to the usual one | 10.13 | 7 | concentration 7.7, 6.2e9 suns |
| halo, concentration free | 5.37 | 6 | concentration 3.8, 9.4e9 suns |

Law minus halo A: -3.0 / -3.5 (the line for a word was 4).

- The law's weak spot is the innermost VLA ring: it predicts too little there (1.8 / 1.6 errors).
- Halo A's weak spots are the third FAST ring (1.6 errors too faint) and the line width (1.8 errors too narrow).

## Why FRAGILE

| set-up | law minus halo A | word |
|---|---|---|
| main | -3.0 / -3.5 | CANNOT TELL |
| second reading of the figure | -3.0 / -3.5 | CANNOT TELL |
| gas at the printed temperature | -5.1 / -5.4 | FAVOURS THE LAW |
| ultraviolet background HM12 | +2.3 / +1.1 | CANNOT TELL |
| ultraviolet background FG09 | -0.3 / -1.2 | CANNOT TELL |
| every second ring | -2.3 / -2.7 | CANNOT TELL |

The one run that favours the law uses the set-up that misses the authors' own model by a factor of about 100 (RLH1's K1). It must not be quoted as a win. The gas set-up moves the difference by more than the whole CANNOT TELL band.

## Checks

- **Known answer: PASS.** The authors' halo gives their drawn curves within 10 per cent at all six places looked at (four of them count).
- **Second program, blind** (`second_program/`): 7.14 / 6.61, differences -2.6 / -3.1, same words in every run. Its halo fits are 0.3 to 1.3 lower than mine. A finer grid of halo masses leaves mine where they were, so the reason is not found; no word depends on it.
- **Deliberate error: FAILED AS WRITTEN.** I had written that halving the VLA ring radii must move the result towards the halo by 2. It moved it by 4.5 / 4.4 towards the law. The second program finds the same and the reason: the telescope's beam is as wide as the inner ring, so the halved rings only look like a fainter centre. My expectation was wrong; the program does react.
- **Reach (made by the second program, after the fact).** Noise-free rings made from the law read -11; from halos of concentration 5.7, 9 and 13 they read +3.9, +12 and +19 (canonical). The real cloud, near -3, lies between the two pictures.
- **Shared noise:** neighbouring rings share noise and the paper prints no covariance. Up to three quarters of full sharing the difference stays between -2.5 and -3.1.

## What it means

- Of the 3.0 in favour of the law, 1.8 comes from the usual relation between mass and concentration, not from the map. Starless halos may form late and be less concentrated than usual (the authors argue this), so that part is weak.
- My guess before the run was CANNOT TELL 0.5, FAVOURS THE HALO 0.4, FAVOURS THE LAW 0.1.
- **What a sharper map could do (`forecast.py`, after the result).** If the law is right, a halo with a freely chosen concentration imitates its rings at any observing time (expected difference -0.2 to -0.3, even after 200 hours in the VLA's C configuration). So a map of one cloud can count against the law, never prove it. If a halo of concentration 5.7 is right, the law would be behind by about 10 / 8 after 50 hours and 13 / 10 after 100. The noise is scaled from the published map; the calibration of a real run is not included.
- **What could count for the law:** several clouds. Each one like this would put a halo of the usual concentration behind by about 8 with today's kind of data, but only if starless halos really follow the usual relation, which the authors doubt.

Run: `python3 -I rlh2.py` (53 s), `python3 -I rlh2.py SECOND`, `python3 -I rlh2.py MUTATE`, `python3 -I forecast.py`.

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
