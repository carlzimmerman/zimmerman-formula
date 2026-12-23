# WFI19 amendment A2, 2026-12-22, 23:36. Before any combined fit. WFI15 to WFI18 have reported; of WFI14 the commit messages and its fit output have been seen, its report not

WFI15 hands in ranges whose middle is not where UniverseMachine stands: gas at half of Simba's effect (light -0.13 -0.14 -0.15 in ln, pull about -0.10, numbers 0) and sigma_8 0.811 for 0.823. The criteria say "added as errors" and did not foresee this.

1. **Main fit: the box is moved by those middles, and the ranges round them are added as errors** (gas 0.35, sigma_8 0.02, order of halos 0.25, as in `wfi15_ranges.json`). A real sky has gas; leaving it out would be the odd choice. Row: box not moved, errors about zero, gas error 0.61 of the full effect.
2. Left out, to count nothing twice: WFI15's scatter (WFI14 is in), its orphans (their share is free), its concentrations (WFI17's factor holds a halo-shape correction; a row puts them in).
3. **Star-mass error: WFI14's own boxes are used,** made with its measured error distribution on DESI's mass scale, not this lane's round 0.1 and 0.2 dex. Low end: DESI's own error. High end: with its generous shared part. **Middle: half way between the two chi-squares,** as this program already does between boxes. All three are shown side by side; the word comes from the middle, as the criteria say.
4. What I have seen: WFI14's fit without the other causes stays below 0.05 at both ends on both skies; WFI15's preview with 0.16 to 0.20 dex and every knob free has DESI's sky failing and the fresh sky fitting. So the expected word is PARTLY EXPLAINED (0.65), ALLOWED or RESOLVED (0.2), NOT RESOLVED (0.15).
5. The heading of A1 says 23:36; it was committed at 23:33:56. The commit time holds.

Termination line: WFI19 A2; information only; adopts nothing; changes no gate word.
