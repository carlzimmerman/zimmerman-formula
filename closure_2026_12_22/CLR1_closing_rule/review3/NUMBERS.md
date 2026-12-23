# Addendum 2, check of the numbers

2026-12-23, files as of about 07:45 EST. Program `recheck.py`, output `recheck.out`. Pairs: canonical / alt.

**In short:** the main sum and the tables of sections 2 and 3 come back. One sentence is false (N1); two claims do not hold as cited (N2, N3).

| | draft | source | do |
|---|---|---|---|
| **N1** s. 1 | "Without lone pairs only n = 1 was counted" | False. Clusters and heavy galaxies, n = 1, 1.5, 2, 3: 5.45, 2.95, 1.71, 0.76 / 5.89, 3.26, 1.77, 0.71 (`lhl2_shapes.out`). The Bullet lets n = 3 through in one case (CXC2) | Print them; "closed" covers n = 1 only |
| **N2** s. 4 | clusters want 0.35 to 0.5 Mpc (OFC1) | OFC1's best edges: 0.25 to 0.69, one per cluster (`ofc1_a1_real.out`) | Give that, or a source |
| **N3** answer 3, s. 7 | 6 to 10 per Mpc strained | At 10: 6.2 / 5.6 plain, shut by the page's own line | "6.3 to 8" |
| **N4** answer 2 | 1.8; 2.7 to 3.3 | Main reading alone against all readings | canonical 1.8 to 2.6 |
| **N5** s. 2 | 4.6 / 5.1 (OFC2) | Right, but from LHL1 `REVIEW_1.md` | Change source |
| **N6** s. 3 | 300 to 2,100 less | 300 to 2,089, by energy from one control, not run (CXC4 review M3) | Say so |
| **N7** s. 7 | light alone 3.0 to 4.2 | Theta 0.5 only (2.99 to 4.23 / 3.52 to 4.17); all thetas 1.5 to 5.4 / 0.9 to 5.1 | Add "theta 0.5" |
| **N8** s. 1 | TNG300's own pairs, alt "on the line" | The output prints CLOSED AS FAR AS THE DATA GO (3.32, 3.09, 3.02); "on the line" is TNG1's prose | Give both |
| **N9** s. 5, alt | gas simulations: not closed | Main readings only; stripped galaxies (3.25) read closed | Add it |
| **N10** s. 3 | with lone pairs, 6.1 / 6.0 (4.8 / 4.7) and the rest | Come back with six numbers; no output prints them; theta 0.5 only, without 7 per Mpc | Store it |
| **N11** s. 8, CXC3 | 0.46 to 0.89 | Maps of 100 kpc; 50 kpc give 0.24 to 0.54. Frozen words: WINDOW; with the Bullet SHUT, FRAGILE | Add |
| **N12** s. 6 | control missed by 0.03 | The blind program's missed by 0.22 / 0.34 | Add |

**Main sum, squares (plain):**

| | canonical | alt |
|---|---|---|
| every pass | 5.32 (4.16) | 5.43 (4.28) |
| up to 300 kpc off | 6.28 (5.20) | 5.94 (4.84) |
| with the start speed | 6.55 (5.29) | 6.26 (**4.98**) |
| Milky Way to 273 kpc | 5.83 (4.72) | 5.94 (4.83) |

As in the draft. Alt with the start speed is just under 5.

**Sentences asked about, true:** at most down to 3.5 (TNG1); neither alone reaches 4 (light, clusters: 2.99, 3.64 / 3.60, 3.44); all but one at 4,667 or more; 18 / 22 (18.5 / 22.4); 4 to 6 times (4.2, 6.4 / 3.7, 5.6, over the law's halo).

**Checked:** the answer and sections 1 to 8. Not opened: raw outputs of KWH1 and HSF1B, the figure's points. CXC4's RESULT.md still has alt, 5 per Mpc, 600 kpc off as 41 SHUT; the draft follows the newer `cxc4_fast.out` (36.4, CANNOT TELL).

Information only; adopts nothing; changes no gate word.
