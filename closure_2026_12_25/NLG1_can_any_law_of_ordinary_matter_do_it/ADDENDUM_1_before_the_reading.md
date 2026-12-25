# NLG1 addendum 1, after the controls and before any real speed was put through the reading

Controls 1 and 3 pass: 0 of 654 true skies read below 1 in 1,000 (class 1: 0 of 327, class 2: 0 of 327), and no pair out of 100,000 breaks the class 1 rule. **Control 2 fails:** with the dwarfs' speeds tripled, class 1 reads below 1 in 1,000 in 4 of 30 sets, class 2 in 0 of 30 (`nlg1_controls.out`). The room given to the laws, a factor 1.68 in speed for every pair, swallows most of what is planted.

Two consequences, fixed now:

1. **What a failed control 2 may do.** The page lets any failed control turn the word into CANNOT TELL. A test that is weak can miss a real breach; it cannot make one up. So a failed control 2 turns **HOLDS** into CANNOT TELL, in either class, and leaves RULED OUT alone. A failed control 1 or 3 still turns every word into CANNOT TELL. This is a change of the page's letter, made knowing the controls and not the reading.
2. **A second reading with half the room** (0.15 dex in mass, 0.05 in size, 0.025 in distance: a factor 1.30 in speed), beside the first and never in its place. The words come from the full room only. The half room is reported with its own controls, and counts only if they give no more than 1 false alarm in 100.

One more control for both rooms, closer to what earlier lanes reported: clusters on Newton, dwarfs at twice the law's speed.

The first line of `nlg1_controls.out` says 22 clusters have speeds but no table row. In truth 21 of them have fewer than 15 measured stars; the last is Sgr 2 (23 stars), which the parameter table calls Sagittarius II. The page asks for it, so the program now takes it in (131 clusters); the controls were run without it.
