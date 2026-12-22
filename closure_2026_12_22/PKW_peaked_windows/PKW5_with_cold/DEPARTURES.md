# PKW5 DEPARTURES

- **D1, before any row.** CANDIDATES.md says phi (the slope of u^2 e) should rise with u, "checked first". It does not: it rises to 0.316 (m = 4: 0.337) at u = 0.14 (0.12), then sinks to a plateau of 0.271 (0.289). So a window can open at u1 and close again at u2. The bracket, Lb and Q now run over the open stretch u1 to min(u, u2). The energies and the variations are the same formulas; the checks compare pull and energy.
- **D2, before any row.** The coordinator's table of e(u) is not held by its fit above u of about 1000 (its phi climbs to 33 at u = 1e6; true value flat, PKW4). phi is held flat from u = 30. A point mass then gives the law within 0.0011 dex.
- **D3, wrong guess of mine.** CANDIDATES.md section 3 says J2's reaction pulls the outskirts of a halo harder than Newton. It does so window by window, but the sum over windows is a slight push outward everywhere to 3 R200 (RESULT.md).
- **D4, rows without the mean, on the coordinator's word, after the first lens numbers.** The first run had "means counted" and "both left out". Added: only the ordinary mean left out, and the law without any cold part with and without its mean. The word uses the rows with the means counted, as frozen. The first run's rows did not change.
- **D5, stop rule.** J2 fails SPARC, so groups, X-COP, discs and soundness were not run for it. J0 and J1 fail SPARC too, so no candidate could change the word and those rows were not run at all. `pkw5_round.py` has the part `hot` ready, not run.
- **D6, MUTATE of growth.** e times 2/3 cannot trip a row that is silent. The first try left out J2's reaction; it did not trip either (force on all matter 1.036 instead of 1.000 at z 0). It now takes the weight away (w = 1), and growth must fail.
- **D7, added at the coordinator's wish, after the word:** `pkw5_shape.py`, the shape of a red galaxy's halo. Information only.
- SPARC's own grid is coarser than quick_look's (step 0.15 in ln width); its control without a cold part agrees within 0.0004 in rms.

Tried in all: six candidates (J0, J1, J2 times m = 3, 4), three treatments of the mean on the lenses.
