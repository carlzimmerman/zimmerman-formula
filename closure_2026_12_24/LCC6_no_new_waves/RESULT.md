# LCC6 result: the relativistic action has no waves but gravity waves, to first order, proved in Lean

2026-12-24. **Word: PROVED.** N1 to N5 hold exactly as [frozen](LCC6_Statement.lean) in 71ddc004e1, before any proof. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. No data were read.

**In plain words:** many theories that change gravity bring an extra wave of their own, and it is where they often break. This one brings none. Shake every field of the theory at once, a little and at will, on any of its universes, and ask that the action still does not change to first order. In an empty universe only the gravity waves of [LCC5](../LCC5_gravity_waves/RESULT.md) are left. In a universe with matter there is also what the matter itself does: fall together and stream. The clock, its number lam, the push and the calm charge start nothing of their own. **Ordinary gravity with cold matter has the same ripples and no others: the theory passes here, it does not win.**

## What is proved

"Allowed" means that the action stays stationary under every change of every field. "Names" are the coordinates: calling the same places and times otherwise changes the numbers and nothing real.

| | in words | file |
|---|---|---|
| **N1** | **the equations of every small ripple,** of any shape, in all ten parts of the metric and all other fields at once: allowed if and only if they hold | [N1](LCC6_N1.lean) |
| N2 | names cost nothing: a gravity wave under any other names is allowed. The clock's reading may be changed the same way everywhere; from place to place only if lam = 0, for with lam the clock is a real thing | [N2](LCC6_N2.lean) |
| **N3** | **empty universes,** still or driven by Lambda: a ripple of one wave number is allowed if and only if it is a gravity wave under other names | [N3](LCC6_N3.lean) |
| **N4** | **universes with matter,** any number of streams: two allowed ripples whose matter is alike at one single time differ at all times by a gravity wave and names, and by nothing else | [N4](LCC6_N4.lean) |
| N5 | swirls of any shape do not wave: the swirl of each stream's momentum never changes. And in still empty space the only frequency is light's own, \|q\| | [N3](LCC6_N3.lean), [N5](LCC6_N5.lean) |

**Five altered statements are proved false** ([Alter](LCC6_Alter.lean), [False](LCC6_False.lean)): N3 with the clock's reading always held, also for lam = 0; N2 with the clock's reading free from place to place for every lam; N3 without gravity waves; N4 without the condition that matter is alike (two streams set apart, one to the crests and one to the troughs, are allowed and are no name); N3 for the wave number 0 (a universe that begins to grow as a whole is allowed and is no wave).

## What this changes for RFM3's claim C6

- **C6 stands, to first order, and now covers more.** [RFM3](../../closure_2026_12_23/RFM3_relativistic_form_with_a_carried_state/RESULT.md) checked it by computer algebra on empty flat space and with a uniform charge held still, for density ripples and swirls apart. Here it is every universe of the theory, matter free to move, all fields at once.
- **RFM3's remark is borne out:** a free charge falls together under its own gravity as cold matter does. That is in N4 as part of the matter, and it is no wave.
- **C6's last words, "in the full equations too", are not proved.** They are about more than small ripples.
- With C5 (LCC5) and the second half of C8 ([LCC4](../LCC4_small_ripples/RESULT.md)), what RFM3 says about small ripples now rests on proofs, except that the pull of density ripples stays below the threshold (C8, its first half).

## Checks

- [build.py](build.py) compiled LCC1 to LCC6 from source in an empty folder: **ACCEPTED, 118 files, no `sorry`** ([build.out](build.out)).
- 12 of 12 printed theorems of this lane rest on Lean's three standard axioms alone.
- 6 of 6 wrong proofs refused, and a planted hole was seen ([MUTATE](LCC6_MUTATE.lean)).
- The frozen equations gave the known answers by other routes, 18 of 18 ([out](lcc6_known.out)); with two wrong numbers put in, 5 of 18 fail ([out](lcc6_known_MUTATE.out)).
- No departures from the criteria. The statement file is unchanged since it was committed.

## What this does not say

- **Not that the theory is right.** Nothing here touches kappa, 5.41, the threshold, eps, K, q or 900 km/s, or the Milky Way, the satellites and the galaxies in clusters, where the calm-charge form fails.
- **Nothing new comes out.** That a term lam theta^2 alone adds no wave is known from work on other theories with a clock (cuscuton, khronometric gravity).
- **Small means infinitely small,** to first order. The push meets a ripple only at higher order, and there P and y do work. Whether anything waves there is open.
- **One wave number at a time** in N3, N4 and the second half of N5. Sums follow by adding; a ripple of any other shape is an endless sum, and that last step is not written. N1, N2 and the swirls hold for every shape.
- **The universe is uniform** apart from the ripple and below the threshold. Around a galaxy, where the push works, ripples are not covered, and an extra wave there is not ruled out. (Added later the same day: there is one, and it grows. [EWG1](../EWG1_extra_wave_around_a_galaxy/RESULT.md), by computation, not in Lean. What is proved here stands.)
- **Matter is dust** without random motion, and there is no radiation.
- For lam = 0 the slices are free, so N4 then asks for one thing more at the starting time, the lengthwise shear of the slice. That it is needed is not shown. N3 leaves out 1 + 3 lam/2 = 0, where the expansion law itself breaks.
- **Lean checks the proofs, not the reading.** The action in the statement was written by hand from RFM3's; LCC3's X1 ties it to LCC2's.

**Added 2026-12-25:** the proof is about RFM3's action. Since today another one is on record, with one term changed ([decision](../FTC2_the_whole_theory/CARLS_DECISION_2026-12-25_ANOTHER_ACTION_ON_RECORD.md)); for it this rests on computer algebra and work by hand ([STA1](../../closure_2026_12_25/STA1_a_push_that_redshifts/RESULT.md)), not on Lean. **Added 2026-12-26:** since then it is proved in Lean for the action now on record, with the even clock and without lam: [LCC12](../../closure_2026_12_26/LCC12_the_open_proofs_for_the_action_on_record/RESULT.md), E10 and E14.

Termination line: LCC6; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
