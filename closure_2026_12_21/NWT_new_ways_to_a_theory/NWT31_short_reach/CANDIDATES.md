# NWT31 CANDIDATES (committed alone, before any script or number of this lane)

Spec: `../FROZEN_CRITERIA_NWT31.md` (f2ea2ef6c9). Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 9.3603e-11) / alt (1.1312e-10 m/s^2), never pooled. No network.

## 0. Record check: a short law plus an ordinary halo

No tracked lane grades this specification. Nearest, with what differs:

| on record | what it was | result | what differs here |
|---|---|---|---|
| NWT28R, attack items 9, 10, 14 | the same idea, post hoc | G10a passes (0.0590 / 0.0630 at 20 kpc, half the lump); lenses a near miss | one common setting on seven rows, contraction, three rulers, a solved fade, the no-law side with equal care |
| CFG340 (and CFG4's T5) | g = g_N + max(law's extra, cold), cold = the original baryons' share, compact | FAIL on SPARC and KiDS at the smallest cold share | our second arm is nearly this rule; there the cold had another profile and amount, and no concentration or contraction freedom |
| QX28, QXA1 (superfluid, two phases) | law below 240 km/s on top of a pressure core, cold tracing baryons above | FAILS (X-COP +0.12, groups, growth, Cassini) | there the law ran to the edge of the galaxy; here it ends inside it and the cold is an ordinary halo at all masses |
| CFG122; RVL1's superfluid row | Berezhiani-Khoury: phonon force in a core, normal halo outside. The published idea nearest to ours | CFG122 a scoped no-go for the mechanism; RVL1: law passes G10a 0.0553, G10c fails, G11a inherited from a plain halo | nobody graded core plus envelope as one profile on lenses, groups and clusters |
| CFG4, CFG398 | law with an outer edge at 0.3 to 0.5 r_ta | KiDS wanted the law out there, because nothing else was there | 10 to 30 times shorter reach |
| NWT7, NWT27 | law everywhere, cold capped or switched by speed | fail G11a, groups, G13a | cold uncapped, law cut |
| NWT26, NWT26R | range term with a reach of 1 Mpc | growth escape on a corrected number | the same term at 1/50 of the length |

## 1. What was known before this file

NWT28R's numbers above. NWT27: no-law hot rows with the fair share 5.41 M_b give X-COP -0.007, groups +0.132 (fail), G13a +3.6 (fail), and no one share fits all three; with the gas-scaled halo -0.032, -0.006, Z -1.09, all pass.
The counted lump with no law: G10a 0.0688, KRR 506, raw 132. So the hot rows want s near 1 with the gas-scaled halo, discs with a short law want less, and KRR misses by a lot without a law. A pass on any of these is no news.

## 2. The model

**Law.** M_law(r) - M_b = sqrt(M_b^2/4 + a0 r^2 M_b/G) - M_b/2 =: E(r).
**Lump.** M_c = s x 0.844 x M_200 x NFW, cut at R200, c = cf x Duffy, s and cf common to all systems.
- Galaxies: M_200(M_b) from `nwt28_budget.json` (a); beside it NWT28R's `blind_budget.json`. Held constant in ratio outside each table, as NWT28 did.
- **Groups and clusters:** the table ends at lg M_b 11.5. **Reading H sets the word**: M_200 from the gas-scaled halo (LFX1's relation, NWT27's `haloH`), because in galaxies too the lump is counted, not given by the baryons held. The relation was fitted to the same 20 groups, so at s = 1 **the group row
  passes by construction and is no evidence**; X-COP and G13a are other data. Reading L (5.41 M_b inside R200, NWT27's own word reading) stands beside it. If L gives another word, RESULT.md says so in its first lines.
- **Contraction, on (sets the word):** Cautun et al. 2020, M_dm = M_dm0 [0.45 + 0.38 (eta + 1.16)^0.53], eta = M_b(<r) / (baryons the lump would have had inside r). From memory, PROVISIONAL; checked against the pinned implicit form of the same paper in LFL1. Off stands beside it.
- **Outskirts:** the lump is cut at R200 as NWT28 cut it (sets the word). Beside it the same NFW carried on to 4 R200 (no new number; about twice the mass, like PD1's mass inside turnaround). If it changes a word, the first lines say so.

**Arm F (freeze):** extra weight E(min(r, R)). **Arm D (decay):** NWT26's static equation solved for a point mass, lap phi = 4 pi G rho_b + eta/L^2, grad eta = W grad phi, matter feels Newton of everything plus eta. It has one shape number, (r_M/L)^2; the solved ratio T of extra pull with and without
the term multiplies E(r) in discs and clusters (an approximation for spread sources). "Reach" is then L.
**Rulers**, each one number: R = length; R = n r_M with r_M = sqrt(G M_b/a0); R where the mean density of baryons + cold inside R falls to w rho_crit0; R where their Newtonian pull falls (last crossing) to g_c. Both forms of the third ruler are run.
**Arm M:** g = max(law on baryons, baryons + cold). No reach.
**Arm N (step 2):** no law; baryons + cold, with a core: M_c x tanh(r/r_c) (Read et al. form, power 1; PROVISIONAL), r_c by three rulers (length; share of r_s; n r_M), or the cold capped at a mean density w rho_crit0 (NWT7's core). Four rulers against four. "No core" is included.

**Fitted numbers.** F and D: reach, s, cf, and kappa: 4. M: s, cf, kappa: 3. N with core: core number, s, cf: 3; without: 2. s = 1 and cf = 1 would each remove one. SPARC's stellar mass per galaxy is free in all.

## 3. Scan

- s: 0.36, 0.40, 0.45, ... in steps of 0.05 to 1.2, then 1.3, 1.4, 1.6, 1.8, 2.1, 2.5. cf: 0.67, 0.8, 1.
- Lengths 5, 7, 10, 14, 20, 30, 40, 60 kpc; n 0.5, 1, 1.5, 2, 3, 4, 6, 10; w 3e3, 1e4, 2e4, 5e4, 1e5, 2e5, 5e5, 1.5e6; g_c/a0 0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2.5.
- Cores: 0.5, 1, 2, 3, 5, 8, 12, 20 kpc; 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5 r_s; 0.1, 0.2, 0.4, 0.7, 1, 1.5, 2.5, 4 r_M (a0 of the footing, only as a ruler); cap w the same list as above.
- Then one refinement: around the best cell of each arm and ruler, half steps in all numbers. Everything is counted.

## 4. Rows and lines

G10a <= 0.0660. G11a KRR <= 73.68 sets the row; raw D7 <= 68.71 beside. **RESULT.md also gives both words with raw D7 in KRR's place.** Li et al.: p >= 0.01 on 15 bins (mass case A). X-COP |mean| <= 0.05. Groups: FLP1's word FOLLOW. G13a: |Z| <= 2 in both h cells at f* 0.034.
Milky Way: G12's rule on the three published papers, model curve = sealed baryons + model; the row passes unless the rule reads FAILS. NOT DECIDED is not a fail and not a success; V(20 kpc) in sigma is printed.
The Milky Way is one galaxy: its own lump may differ by the count's scatter (0.2 dex). Graded with the common s; the s it alone would need is printed.

**Order of best.** Fewest failed rows of the seven, then the smallest sum over failed rows of (value/line - 1); for Li chi2 against 30.58 (p 0.01 on 15), for groups the excess of |median| over the larger of 0.10 and 2 sigma, in units of 0.10.
G13a (slow) and the Milky Way are run on the best cells of the five fast rows for each arm and ruler, and along s there; a cell that fails G13a is replaced by the next in order until one passes or the number of failed fast rows rises by one.
**Words** as frozen. "PARTLY" names the failed rows. "NO SETTING" if more than half (four or more) of the seven fail at the best setting.

**Word two, made exact.** Let P be the rows the law's best setting passes.
- LAW NEEDED: no setting of arm N passes all of P, and the best N is worse by at least 9 in chi-square (KRR) or by 10 per cent in rms on G10a, taken at the N setting that fails fewest of P. Since N has at most 3 fitted numbers against 4, the comparison is also made with the law's cf held at 1 (3 against 3).
- LAW NOT NEEDED: some N setting passes all of P and is not worse by 10 per cent in G10a rms and not by 9 in KRR.
- UNDECIDED otherwise.

## 5. Checks

Controls: law alone on every row (0.0541 / 0.0537; 127.03 / 95.08; raw 84.61 / 85.09; Li 74.0 / 58.7; X-COP +0.4675 / +0.4345; groups; G13a +4.759 / +3.987; MW -6.11 / +2.02 and G12's word); the lump alone at 0.844 and whole-baryon form 0.0688 and 506.3; NWT28R's 20 kpc numbers by its own rule at the last data point.
The matrix copy of G11a (NWT29's cache, rebuilt by NWT14's and NWT29's scripts) is compared with the harness itself at the best settings. The decay table is compared with NWT26's solver.
MUTATE: a0 x 4; exit 1. Step 3 only as frozen.
Hand estimate, beside the frozen one: G11a fails, because lens bins want different shares; contraction makes discs want less cold.
Termination line: NWT31; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
