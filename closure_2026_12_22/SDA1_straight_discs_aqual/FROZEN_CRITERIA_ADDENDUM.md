# SDA1 addendum: the disc sizes were wrong; rules for the corrected fit

2026-12-22. Committed before the corrected fit is run. **Not blind:** the first fit is known, and a critical reader of the draft has already tried corrected sizes and reports about 8 to 13 errors in place of 16.8. Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

**The error.** SYN14 took R_d = TH50/0.941 and SYN15 and SDA1 kept it. 0.941 is the distance along the long axis that holds half the light of an edge-on exponential disc when all heights are counted. TH50 is something else: the half-light semi-major axis of a flattened Sersic fit (axis ratio 0.15 for every disc here). `sda1_size.py` fits that model to an edge-on exponential disc with the typical blur: TH50 = 1.332, 1.569, 1.708 R_d for heights 0.1, 0.2, 0.3. So the discs were taken 1.4 to 1.8 times too large. Smaller discs are stiffer: the forecast bends shrink.

**The corrected fit** (`sda1_fit2.py`), everything else as in the first rules:
1. R_d = TH50/k(h) with these k; q, the ring periods and the cut on strong neighbours follow. The window of the measurement is 3 TH50 = 3 k(h) R_d, in the forecast too.
2. Same six cases per curve (three heights, two starts); the kindest counts. Same lines: at least 0.55 needed; RULED OUT at 5 errors, STRAINED at 3. The stress rows and the reported rows use the kindest case of the simple curve.
3. **Chance errors are now part of the verdict.** `sda1_scatter.py` is repeated with the corrected sizes; 0.55 is lowered by the factor it finds. **The lane word is the weaker of the two**, and the paper's headline gives the smaller distance beside the larger.
4. Reported, no word: sizes 0.8 times again; the disc's own mass x 2; every pull x 0.7 and x 0.5; size 0.8, own mass 2 and pull 0.7 at once; a fit that does not know the sign of any disc; the share of the weight in the strongest tenth.
5. Mocks (0 and 1, all at once, 100 each) before the real fit; MUTATE after it.

The first numbers stay on record as "sizes as first used". SYN14 and SYN15 carry the same error; their words are not regraded here.

Expected: RULED OUT without chance errors 0.95; with them 0.75, STRAINED 0.2.

Termination line: SDA1 addendum; information only; changes no gate word.
