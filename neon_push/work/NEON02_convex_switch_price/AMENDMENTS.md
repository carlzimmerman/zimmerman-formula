# NEON02 amendments

## A1, POST HOC (2026-11-29, after the lane was committed and pushed; prompted by Neon's second reply)

**What was wrong.** Part 2 of `CRITERIA.md` set the zero-point shift per cell, h_s = D(0), each cell's own depth.
But h_s is a constant of the post-switch dust function K_after, which is one function for every system. A shift that
differs from galaxy to galaxy has to be read off something local that tracks the galaxy's depth. That is a key on the
potential depth, closed on the record (`../../02_RULED_OUT.md` 2.6, item 7). The per-cell reading was therefore a
closed key in disguise. Gemini's Neon raised this in its second reply. In its words, a turn-over high enough to keep
massive spirals inert is unaffordable in a dwarf.

**What A1 does.** `neon02_A1_posthoc.py` (`neon02_A1.out`, `.json`) takes one global h_s per footing and regrades
Part 2 on CKC1's 16 cells by the frozen line, which is payable in at least 1 of 8 cells. It uses three choices of the
deepest system that must stay inert:

- G1: the deepest of CKC1's own cells;
- G2: the record's deepest slow cell, log M_b 11.5 from MDF1;
- G3: a system at v*(0), the end of rule 6's slow branch, with the 11.5 cell's depth per v_f^2.

**Result (POST HOC).**

| global h_s | canonical | alt |
|---|---|---|
| G1, CKC1's deepest cell, (437 / 462 km/s)^2 | price 0.97-12.4 x KE_max; 1 / 8 payable (that cell itself) | 1.09-13.8 x; 0 / 8 |
| G2, log M_b 11.5, (605 / 640 km/s)^2 | 1.87-23.7 x; **0 / 8: SHORT** | 2.09-26.5 x; **0 / 8: SHORT** |
| G3, a system at v*, (1616 / 1969 km/s)^2 | 13.3-169 x; 0 / 8; U1 / price 0.33-0.97 | 19.8-251 x; 0 / 8; U1 / price 0.42-1.23 |

**How it is read.** The frozen words stand as computed and are reported first. Under A1 with G2, the smallest
requirement that covers the record's own cells, Part 2 is ZERO-POINT SWITCH SHORT on both footings. The lane word
becomes SOFTENING PRICE IS A THEOREM; THE WALL WEAKENS AND STANDS on both. With G3 the zero-point switch is no
cheaper than softening: the price wall stands at full height. Part 1 (the theorem) and Part 3 (the tolerance) are
unchanged.
