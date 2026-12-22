# RDS1 frozen criteria: the edge-on discs against a law that pulls ordinary matter only, with the right disc sizes and with chance errors counted

2026-12-22, on Carl's request. Committed alone, before any program or number of this lane. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) graded apart, never pooled. No new download: Desmond and Ferreira 2026 (arXiv:2610.24618, Zenodo 23343105, CC BY 4.0) and SYN14's tables, all on disk.

**Not blind.** SYN14 found no bend in these discs (15.9 / 15.8 errors). SDA1 then found that SYN14 took the discs 1.4 to 1.8 times too large and did not count chance errors, and that for another law (AQUAL) the two repairs bring 17 errors down to about 6. What is not known: what they do to SYN14's own case. SYN14's page is not edited by this lane's program; a dated note is added there at the end.

## 1. The question

The law reads ordinary matter only (QUMOND form, NWT26's range term, n = 8 and 10) and the cold halo falls the Newtonian way. Stars and gas then feel an extra pull from their neighbours that the halo does not, and the disc bends inside its halo. Do 3,968 real discs still speak against that, once sizes are right and chance errors are counted? This is also the written theory of TTG1, whose paper draft has an open place for the answer.

## 2. What is kept and what changes

Kept from SYN14: the measured shapes (r band, matched filter), the neighbours, the stored pulls dA of each disc (24 draws; they do not depend on the disc's size), the image step, the sign rule, the likelihood, the 0.55, the lines at 5 and 3 errors, the rule that a disc is left out when its median dA is above half the largest pull of its halo (judged anew with the new sizes).

Changed:
1. **Sizes.** R_d = TH50/k(h), k = 1.332, 1.569, 1.708 for heights h = 0.1, 0.2, 0.3 R_d (`../SDA1_straight_discs_aqual/sda1_size.out`). The window of the measurement is 3 TH50 = 3 k R_d in the forecast too. The disc's stiffness is computed for the same height.
2. **Two live halos** (SYN14's and its blind second one) and the rigid one, all with the new sizes. All three count in the word.
3. **Noise widths** go by the strength of the forecast (lower 75 per cent, to 95, to 99, top 1), as SDA1 had to do; no sign enters. The strengths come from one fixed forecast (n 8, slope 0.5, h 0.2, first live halo).
4. **Chance errors.** The made-up observer of SDA1 (`sda1_scatter.py`), here with the range term (n 8): neighbours' masses 0.3 dex, own mass 0.2, size 0.1, 30 per cent of the neighbours missing; added here: halo mass 0.2 dex and halo scale radius 0.1 dex at fixed star mass. The factor L is the share of a true A = 1 that such an observer finds. The smallest L over heights, slopes and halo kinds used is taken, one per footing.

## 3. Two words, per footing

z1 = (0.55 - A)/error and z2 = (0.55 L - A)/error; the error is the larger of likelihood and 1,000 sign flips. In every word the case kindest to the theory counts, and **the weaker of z1 and z2 decides**.

- **Word 1, SYN14's test again:** the halo of Desmond and Ferreira's table, share 1. Cases: n 8, 10; h 0.1, 0.2, 0.3; inner slope 0.5, 1; rigid, live 1, live 2.
- **Word 2, the written theory of TTG1:** the counted halo of `../ALL17_one_candidate/all17_discs.py` (mass, size, concentration) times TTG1's five factors inside 0.25 Mpc (its DEPARTURES D20): canonical 1, 0.77, 0.61, 0.53, 0.32; alt 1, 0.67, 0.59, 0.50, 0.30, at unchanged size. Same cases without the rigid halo. One word per amount. **The theory's word is the kindest of the five.**

Words: **RULED OUT BY THE DISCS** at 5 or more; **STRAINED** from 3 to 5; **SEEN** if A/error is at least 5 and A lies between 0.55 L and 1.8 (not to be believed before an independent repeat); **NO POWER** if 0.55 L/error is below 3; else **NOT DECIDED**. A case with fewer than 500 discs held is NO POWER.
**FRAGILE** is added if the word changes, in its kindest case, with the strongest 1 per cent of forecasts out or in the i band.

## 4. Checks

Before the real fit is opened:
- the new programs at the old sizes, height 0.2 and old noise bins give back SYN14's stored bends (within 1 per cent at the median, 5 per cent for 95 per cent of discs) and its fits (A and error within 0.01);
- the second live halo at the old sizes gives back the blind program's stored ratio live over rigid (median within 3 per cent);
- the stiffness from SYN12's series and from the blind program's mesh agree at each height within 10 per cent in the bend per pull (median); if the series fails at h 0.1, the mesh is used and it is said;
- balance of the halo's pull within 5 per cent, or the disc is left out and counted;
- mocks: A = 0 and 1 put in, 100 each, both footings, for live 1 and live 2 with both halos: back within the larger of one stated error and 3 errors of the mean, scatter within 20 per cent of the stated error, else mended first.

With the real fit: forecasts along the disc (90 degrees) and forecasts handed to the wrong disc give nothing. MUTATE: a bend of size 1 added to the measured shapes must change the words, exit 1. A second program, written blind by an independent agent from a brief, must give A of one named case (word 1, n 8, h 0.2, slope 0.5, live) within one error of ours and an error within 25 per cent, before a word is reported as final.

Reported, no word: discs alone, pairs to 4, groups of 5 or more; no close neighbour on the sky; strongest 10 per cent out; sizes 0.8 times again; own mass x 2 at kept pulls; pulls x 0.7; no range term; a fit that does not know the signs; shares 0.7, 0.5, 0.35 of the table's halo at unchanged size.

**Left out, said beforehand:** neighbours that move (SDA1: it cost AQUAL's case about 1.5 errors), discs that are not exponential, and discs that have not settled.

## 5. Expected

Word 1: RULED OUT 0.35, STRAINED 0.45, less 0.2. Word 2 (kindest amount): RULED OUT 0.3, STRAINED 0.4, less 0.3. No bend seen: 0.97.

Whatever comes out goes into the paper draft in place of its open remark, with the weaker number. It changes no gate word: no gate reads the discs.

Termination line: RDS1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
