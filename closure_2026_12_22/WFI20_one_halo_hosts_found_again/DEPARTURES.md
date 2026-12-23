# WFI20 departures and choices not in the frozen file

- **D1 (before the fit).** Two slips of file handling in `wfi20_light.py` and one unfinished line in `wfi20_fit.py` were put right; no formula changed. The fit was split so that both skies run side by side.
- **D2 (before).** Way C takes neighbours out with one random draw per draw of the box; hosts themselves are always kept, since taking hosts out at random changes no mean.
- **D3 (before).** Below the range where star masses are matched by number, WFI7's simulation puts galaxies aside. Raised hosts need some of them; there the scale goes on one to one.
- **D4 (part 2).** WFI19's rule compares with the chi-squares of "nothing put in". This lane's own are used there, not WFI10's.
- **D5 (after the fit, post hoc, no vote): strictly lone hosts, `wfi20_strict.py`.** In the frozen ways the raised hosts are less and less alone: the share that are satellites of something heavier climbs from 3 to 5 per cent at u = 0 to 7 to 18 (way A) and 14 to 23 (way C) at u = 0.55, because their neighbours are not raised (A) or are taken out at random (C). In S2 the lone rule sees every galaxy raised alike and none taken out; companions are raised and thinned as in C. The share then stays at 1 to 5 per cent. S1 (the same rule, companions not raised) is not a consistent world: the rule leaves almost no room between the survey's limit and the heaviest companion allowed. It is printed and not used.
- **D6 (after).** Part 2 was read for ways C and S2 too; only way A is the frozen one.
- **D7 (after).** `wfi20_old_way.py` reads the same two numbers from WFI10's own tables, for a like-for-like comparison.
