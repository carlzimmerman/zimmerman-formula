# OPR8B PLAN: a blind second program for OPR8 (how galaxies fall if the clock is soft inside halos and stiff outside)

2026-12-22. Committed alone, before any program or number of mine. Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical and alt, never pooled. Cold dark energy, never a particle.

**Read:** OPR8's `FROZEN_CRITERIA.md` only; pages, programs and data of CLF3, CLF4, MGP1, WGH1, LVM1, MSS1, MSS2 (part B output). **Not read:** anything else of OPR8, OPR6, OPR7, commit messages. So I know the sources' results, as OPR8 does.

## 1. How each step is done, and how it differs from the sources
1. **Halo and far amplitude.** The term's equations derived again from its energy w = u^2/2 - J + eta. The outside is integrated inward with an adaptive solver in ln x and ln S (CLF3: fixed steps in x). amp = A/Q.
2. **Two galaxies.** Triangular finite elements in the half space before the mid-plane, the energy minimised by Newton steps on a mesh refined round the galaxy (CLF3 has no two-body solver). Force three ways: pressure on the mid-plane; flux through shells of different size round the galaxy; change of the least energy with distance.
3. **Replay of the pairs.** My own table of simulated pairs from the raw simulation and MSS1's masses, area 2,680; my own leapfrog, projection and width fit; other random directions.
4. **Score.** WGH1's stored ratios D (13 draws), my forecasts. Third reading: MGP1's blind program with its own pairs and data, only its push replaced by mine.
5. **Companions.** Stored speeds and lens sums of the corrected data (LVM1's own steps make the speeds). My own Jeans integral and my own sums for the light; CLF4's file is not used for them.

## 2. Readings where the criteria leave a choice
- R1. amp is a function of the held charge and theta alone; it holds for halos smaller than the largest too.
- R2. C is tabled for the largest halo with that charge. If it reaches past d/2, the charge beyond d/2 is taken away, and the force is still divided by the formula with the full charge. Row: charge kept and squeezed into d/2.
- R3. Source: held part = min(m b, light's halo inside d) times amp, the rest times 1. With amp = C = 1 this is WGH1's push.
- R4. "held 3": m = 3 on both, no other cap, as in MGP1; amp and C at that charge.
- R5. Halo edge for the overlap test: where a galaxy with ordinary mass b on the law holds m b.
- R6. Overlap runs: no push; or MGP1's push with (1 + mu d) exp(-mu d) = amp = C = 1. The rule is applied to each data row's score as graded (milder of published draw and mean of twelve).
- R7. mu_out = infinity: pairs feel no push. Beside it: rule 6's halos, push of R6 when d < R_1 + R_2.
- R8. Companions: h = clock pull of the host over G (M_b + M_tau)/r^2, as CLF4 (row: over the law's pull). Companion's mass = the data's mean mass ratio times the host's. Host's soft zone = out to where the stiffness sets in, u = u1(S) (row: only to the halo's edge).
- R9. The third reading has the rows WGH1 gave it; the row with halos times alpha is run at every mu_out here.
- R10. Words over the evaluable grid values; a value that is NOT EVALUABLE is named beside the word.

## 3. Checks before any grade
(a) to (f) of the criteria, with these lines for me: Yukawa 3 per cent; flux through shells 1 per cent and A e 2 per cent; forces three ways 5 per cent; half mesh 3 per cent. For (e) my directions are other random ones, so: forecasts at 0, 2, 3.5 within 0.05 of WGH1's stored ones per ring (mean of draws), scores within 0.35; companions within 0.02 in L and 0.15 in score.
Plain fall: mu_out = 1000 gives p = 1 within 0.005. CLF3's blind table of halos within 1 per cent.
**Sabotage:** the push turned round, separate output `*_sabotage*`; must change a word for the pairs, and for the companions or they are called blind.

## 4. Tolerances for the later comparison, fixed now
| Quantity | Agree if within |
|---|---|
| Halo edge, held charge | 2 per cent |
| amp | 3 per cent |
| C, where the halos do not overlap | 5 per cent |
| Forecast p per ring | 0.07 (MGP1's own line) |
| Score of the pairs | 0.5 |
| L of the companions / their score | 0.03 / 0.3 |
| Words | the same |
A word that differs while its score agrees is reported as "on the line", not as an error.

## 5. What I expect, written now
Pairs, mildest theta: 2 RULED OUT 0.75; 3.5 RULED OUT 0.4; 6.3 ALLOWED 0.55; 10 ALLOWED 0.8. Companions ALLOWED from 3.5 0.7.

OPR8B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
