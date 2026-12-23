# Blind repeat of SYN24: how fast the disc drifts when a halo is called back

2026-12-22. Information only; adopts nothing; moves no gate word. kappa = 1/2 is FITTED. Footings are never pooled. Cold dark energy, never a particle: the tracers follow a field component.
Written from the frozen rules, the brief and the lead's messages for the added versions. **Sections 1 to 5 were written before any addendum, result or output of the main lane was opened.** I did open SYN22's RESULT, SYN22's repeat, and in SYN22's `syn22_lmc.py` the measuring function and the head of the file (for the definition of the fit and the Clouds' shape).

## 1. The numbers (km/s, stars at 40 to 120 kpc)

+- is the scatter divided by the root of the number of runs. It is not the forecast's full error: masses and today's speed were not varied.
"Off today's" = mean speeds of those runs minus 68.2 (out) and 312.7 (sideways). n = full runs used; in brackets how many have both speeds within 4.
Direction (l, b) of the main fit. The measured drift points south.

**Main version: the ordinary matter alone takes the opposite change**

| footing | tau, Gyr | main fit | plain fit | line of sight | direction | off today's | n |
|---|---|---|---|---|---|---|---|
| canonical | 0.3 | **8.8 +- 0.5** | 8.6 | 9.4 | (102, +67) | -1.9, -2.5 | 8 (1) |
| canonical | 1 | **9.8 +- 0.5** | 9.7 | 12.4 | (161, +83) | -6.1, -0.7 | 12 (0) |
| canonical | 3 | **5.0 +- 0.7** | 5.8 | 11.8 | (-114, +42) | -4.1, 0.0 | 5 (2) |
| canonical | never called back | **28.1 +- 0.2** | 21.9 | 29.8 | (-67, -78) | +4.0, -1.5 | 5 (3) |
| alt | 0.3 | **9.1 +- 0.7** | 8.3 | 11.9 | (131, +83) | +6.7, -3.0 | 2 (0) |
| alt | 1 | not run | | | | | |
| alt | 3 | **7.1 +- 0.7** | 7.2 | 15.0 | (-104, +34) | 0.0, 0.0 | 7 (1) |
| alt | never called back | **29.0 +- 0.7** | 22.7 | 30.7 | (-61, -80) | +7.0, -2.4 | 3 (2) |

**Added versions, canonical only**

| version | tau, Gyr | main fit | plain fit | line of sight | direction | off today's | n |
|---|---|---|---|---|---|---|---|
| (c) whole galaxy shares the opposite change | 1 | **17.9 +- 0.2** | 14.2 | 22.3 | (-87, -62) | -4.4, +0.7 | 5 (3) |
| (c) | 3 | **24.2 +- 0.2** | 18.7 | 26.9 | (-79, -73) | +1.4, -1.6 | 2 (2) |
| (g) gravity only for ordinary matter | 0.1 | **6.9 +- 0.1** | 6.8 | 13.3 | (-100, +11) | -11.7, +2.2 | 5 (1) |
| (g) | 1 | **22.3 +- 0.5** | 17.8 | 26.0 | (-82, -66) | +2.9, -0.6 | 3 (1) |
| **(m) gravity only, holder only inside R_3** | 0.1 | **14.1 +- 0.1** | 10.3 | 17.3 | (-86, -66) | +6.3, -1.5 | 5 (3) |

By distance (40-50, 50-60, 60-80, 80-120 kpc), canonical, main fit: (m) 4.2, 10.8, 18.4, 27.2; (g) at 0.1: 9.4, 7.5, 8.7, 13.7; (g) at 1: 11.2, 18.9, 26.3, 36.7; never called back: 17.6, 22.5, 33.7, 41.6. More in `parts/rs_table.out`.

**In plain words.** A halo that is never called back gives about the measured drift. In the main version every return time from 0.3 to 3 Gyr gives a small drift, and it points north or sideways, not south. Who takes the opposite change decides most of it: at the same 1 Gyr the drift is 10, 18 or 22.
A quick holder that acts only inside R_3 gives 14: twice the 7 of a quick holder of the whole halo, and half of the free end.

## 2. tau_low and tau_up

The rule's FAILS needs 3 errors against 32 +- 4 and 2 errors against the nearest other average (24.0 +- 3.8). With no forecast error that means a drift below 16.4. If the forecast is uncertain by a fifth of itself (my guess, not computed) it means below about 14.3.

| version, canonical | what FAILS | tau_low |
|---|---|---|
| main | 0.3, 1 and 3 Gyr | above 3 Gyr. Not bracketed: 10 Gyr was not run |
| (c) whole | neither 1 nor 3 (17.9: STRAINED). By the plain fit 1 Gyr FAILS | below 1 Gyr, not bracketed |
| (g) gravity only | 0.1 | about 0.4 Gyr (0.3 with the forecast error), straight line in log tau between two rows |
| (m) inside R_3 | 0.1 FAILS, **narrowly**: 14.1 against lines of 16.4 and 14.3. The line of sight, 17.3, would be STRAINED | above 0.1 Gyr, not bracketed |

On alt the main version FAILS at 0.3 and 3 Gyr too.
**tau_up = 5.15 Gyr** on both footings (they agree because the rule is written in units of a0), reading "inner pull of 0.1 a0" as the ordinary matter's pull today. If it is the whole pull, 3.88. Program `rs_tauup.py`.

## 3. How

- Own program. Fields in multipoles to order 6 about each galaxy, on 200 shells even in log radius, own kernels for the graphics chip. Step 1 Myr. 700,000 tracers for the Milky Way's halo, 300,000 for the Clouds', 100,000 far stars; half are mirror images. A tracer and its mirror go home together.
- `rs_run.py` also has two versions that were not run on the pair for a result (R: home with the shifted speed; PS, WS: far stars pushed too).
- Same family of method as the lead's (multipoles), so an error common to that method would not show here.
- Halo tables of SYN23's repeat. Milky Way to 400 kpc, Clouds to the rule's r_t. Clouds' ordinary ball: 60 per cent with width 1 kpc, 40 with 3.
- Speeds: sums of energy steps with weights of zero or more, fitted to the density. Equal speeds in all directions cannot hold a sharp edge, nor the bend at R_3. I use the density the speeds really give: 1 per cent less mass in all, equal inside 200 kpc within 0.3.
- "Its galaxy's speed" for a tracer going home is the ordinary matter's speed **without** the shift; the measured speed of the disc, and the pair's two speeds, include the shift (its expected rate at that moment).
- Home in (m): radius of the round orbit of the same energy in the lone galaxy at the start. This holder has 27 per cent of the Milky Way's halo and 56 of the Clouds' at a start near 300 kpc.
- **Start.** One run's end speeds scatter by up to about 20 km/s outward and 6 sideways in the main version (3 to 10 in the others), because the closest pass is only 1 to 2 kpc inside today's distance. So I fitted straight lines and averaged runs near the best start. Single runs were not required to lie within 4 km/s. Reading the drift at exactly today's speeds by straight lines changes no row by more than 0.7.

## 4. Checks

| check | result |
|---|---|
| lone galaxy, 3 Gyr, tau = 1 Gyr, both footings (main version) | PASS: drift 0.1 to 0.2; mass inside 20, 50, 100, 200 kpc within 0.7 per cent |
| lone galaxy, never called back, both footings | PASS: 0.3; within 0.7 per cent |
| lone galaxy, version (g), 1 Gyr, canonical | PASS: 0.2; within 0.7 per cent |
| lone galaxy, version (m), 0.1 Gyr, canonical | PASS: 0.04; within 0.7 per cent |
| very long tau (300 Gyr) against never, canonical | PASS: 27.5 against 28.1 +- 0.4 per run; plain 21.3 against 21.9 |
| momentum and centre of mass kept | PASS: at most 0.42 and 0.23 per cent of the Clouds' own (allowed 3) |
| both speeds within 4 km/s, as a mean over the runs | FAILS for canonical 1 Gyr (-6.1), canonical 3 Gyr (-4.1), alt 0.3 (+6.7), alt never (+7.0), (c) at 1 (-4.4), (g) at 0.1 (-11.7), (m) (+6.3 over all five; the three runs within 4 give 14.0). All outward speeds. The straight-line numbers allow for it |
| fewer tracers, half the step, order 4 | NOT DONE |

**Left out** for lack of time after the restart: main version on alt at 1 Gyr; every added version on alt; the far stars that share the shift and kick; tau = 10 Gyr; the fewer-tracers and half-step checks; (c) at 3 Gyr has two runs.

## 5. What I object to

1. **The main version's bookkeeping drives the answer.** The halo has 33 times the disc's mass (28 for the Clouds). If the disc alone pays for every returned tracer, it is dragged onto its halo's centre of mass within tau/33: 30 Myr at tau = 1 Gyr. So tau there is not how fast the holder acts on the disc, and 3 Gyr still looks stiff. No force does this. The small drifts of the main version say more about this choice than about a slow or quick holder.
2. **Two speeds for one galaxy.** With the shift, the rate at which the ordinary matter's place changes and its momentum-speed differ, by up to 50 km/s sideways for the pair at 3 Gyr. The rules do not say which one a tracer takes home. I took the one without the shift. The other choice was programmed and passes the lone-galaxy check, but it was not run on the pair.
3. **"Within 4 km/s" for a single run cannot be met on purpose** with this many tracers. It should ask for the mean of several runs.
4. The main fit takes off a mean motion outward and over the pole besides the turning. The rules' text says only "a rotation taken off". The two differ by up to 6 km/s when the drift is large, enough to change a word: (c) at 1 Gyr is STRAINED by one and FAILS by the other.
5. In (g) and (m) the part of the halo that stays pays for the part that returns. That keeps the books, but it is still a rule by hand: no force is named.
6. No row carries the forecast error the rules ask for, so the words above are provisional, most of all the one for (m), which lies close to the line.

## 6. Against the main lane (written after sections 1 to 5 were fixed; their fingerprint is in `parts/numbers_fixed.sha256`)

Main fit, km/s. Line of agreement 5.

| row | this repeat | main lane | apart |
|---|---|---|---|
| canonical, stars and gas take it, 0.3 / 1 / 3 Gyr | 8.8 / 9.8 / 5.0 | 9.3 / 11.5 / 6.6 | 0.5 / 1.7 / 1.6 |
| canonical, never called back | 28.1 | 27.6 | 0.5 |
| alt, stars and gas take it, 0.3 / 3 Gyr | 9.1 / 7.1 | 10.2 / 7.0 | 1.1 / 0.1 |
| alt, never called back | 29.0 | 26.4 | 2.6 |
| canonical (c), 1 / 3 Gyr | 17.9 / 24.2 | 18.5 / 24.5 | 0.6 / 0.3 |
| canonical (g), 0.1 / 1 Gyr | 6.9 / 22.3 | 6.9 / 22.0 | 0.0 / 0.3 |
| **canonical (m), 0.1 Gyr** | **14.1** | **14.3** | **0.2** |
| tau_up | 5.15 Gyr | 5.15 Gyr | none |

**Every row computed here agrees.** So do the directions, to within 7 degrees for every row above 12 km/s. Part of my 2.6 on alt is that my three runs move outward 7 km/s too fast.

**tau_low.** Section 2 used no forecast error or my own guess, because I had not read SYN23's (4.1 / 4.9). The main lane also reads "nearest other measurement" as the one fewest errors away. That is the least exact one, 34.0 +- 10.6, and it puts the line of FAILS at 11.3 on canonical.
With both of these my rows give: (g) 0.19 Gyr against 0.21; main version above 3 against 7.2; (c) below 1 against 0.48; (m) at 0.1 STRAINED, as there. My 0.4 for (g) came from the other line and from having no row at 0.3.

**What I disagree with, or would say with more care**

1. **(m) at 0.1 Gyr is not a clear "does not fail".** The number is firm (two programs, 14.1 and 14.3). The word is not. It is 3.1 errors from the main measurement, and it is saved by a forecast error made for a drift of 27 and by the widest of the other measurements. With an error of a fifth of the drift it lies on the line, with none it FAILS, and by the plain fit it FAILS. The main page says most of this lower down. I would put it in the title: "strained, not ruled out" says more than "does not limit it".
2. **The title's "almost at once" rests on the row at 0.03 Gyr.** I did not repeat that row, nor (m) at any other time, nor (m) on alt.
3. **Who pays for the push inside R_3 is still a choice.** The adopted rules do not say that only the held part takes it. Version (j) gives 25.6 where (m) gives 14.3. The spread of the two, 14 to 26, is the honest range for form B at 0.1 Gyr.
4. **The change to (m) came after three rows of (j) had matched.** The page says so. The blind agreement here confirms the numbers, not the choice of version.
5. Departure D1 (the ordinary matter gets the expected change, not the drawn one) is harmless: this program uses the drawn one and agrees within 2 km/s.
6. Both programs use multipoles about each galaxy and the same halo tables. An error in either would be shared.

## 7. Two more rows at 0.03 Gyr, canonical (22 December 2026, evening; asked for after section 6)

| version, tau 0.03 Gyr | blind? | main fit | plain fit | line of sight | direction | off today's | n |
|---|---|---|---|---|---|---|---|
| (m): the push is taken only by the held part inside R_3 | **NO**, I had seen the main lane's 8.8 | **8.9 +- 0.2** | 5.8 | 12.1 | (-83, -69) | +1.9, -1.0 | 3 (1) |
| (j): as (m), but every tracer of the halo that stays takes the push, also outside R_3 | **YES**, the main lane had no number either. I had seen its (j) at 0.1, 0.3 and 1 Gyr | **26.5 +- 0.7** | 20.5 | 28.3 | (-71, -77) | +1.4, -0.4 | 3 (1) |

- (m) agrees with the main lane (8.8) and FAILS. (j) MATCHES 32 +- 4: 1.4 errors, even with no forecast error. By the plain fit it is STRAINED, right at the line with SYN23's forecast error of 4.1 (2.0 errors), clearly without it (2.9).
- **What it says.** With the holder acting almost at once inside R_3, the drift is 9 or 26 depending only on which part of the halo takes the push. So the statement "form B fails if its halo is held almost at once" holds for (m) and not for (j). The adopted rules do not say which of the two is right (objection 3 of section 6). At 0.03 Gyr that choice counts for more than the return time does.
- Checks: each version alone for 3 Gyr at 0.03 Gyr, drift 0.03 km/s, mass within 0.7 per cent: PASS. Momentum at most 0.36 per cent, centre of mass 0.20: PASS. Single runs scatter by 13 km/s outward, so the start is known to about 8. Reading at exactly today's speeds gives 8.8 and 26.5.
- Same programs, with (j) added to `rs_run.py`. Table: `parts/rs_table_section7.out`. `parts/runs.jsonl` has six rows more than its fingerprint covers.
- A correction to section 6's heading: after the numbers were fixed I put one line into section 3 (the versions programmed but not run). No number changed. The fingerprint of this file is of the text without that line.
