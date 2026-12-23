# SHD1 frozen criteria: halos that settle onto the law, on the discs of THQ1

2026-12-22. Committed alone, before any program or number of this lane. Carl's request (2026-12-22): test the version where halos can be off the law. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) / alt (1.1312e-10 m/s^2), never pooled. Cold dark energy is a field component, never a particle.

## 1. The version, and why it is new
Form B says: charge that falls freely is cold dust (rule 3), so it gathers as an ordinary cold halo; where the clock stands, the halo is the law's own (rules 4 and 6). Nothing in the rules says how fast a halo goes from the first state to the second. SYN24 gave that one number, the return time tau. The record's window is 0.7 to 3.5 Gyr (CFG763, from tidal dwarfs and old discs). THQ1 asked the law as if every halo had arrived. Here a halo may be on its way.
**Not new:** AGE1 (2026-12-09) let the law's halo build up from nothing with one time and tried it on 91 gas-rich diffuse galaxies: NO / NO. SYN24 and SYN25 followed the settling itself, with no discs. Searched and not found: halos between an ordinary one and the law's, against discs.

## 2. The model
Pull on a disc at the ring of its line width:
    g = (1 - u) g_law(ordinary matter) + u g_sky,    g_sky = pull of ordinary matter plus an ordinary halo (THQ1's Simba)
    u = (tau / 2t) (1 - exp(-2t / tau))
u is the share of the charge that has not settled, for charge that came in at a steady rate over a time 2t, mean age t. tau = 0 is the law, tau without end is Simba.
**t** is the mean star age of the simulated galaxy whose halo is drawn (Simba's own list, by mass), so halo, gas share and age hang together as they do there. That is a stand-in: halos gather earlier than stars form, so real u should be smaller than this at given tau. It is the kinder choice for gas-rich discs. Known before this page: these ages are about 6 Gyr for gas-poor and 2.4 to 3.9 for gas-rich centrals of the masses asked here. No forecast of speeds with them has been made.
**tau tried:** 0, 0.7, 1.2, 2, 3.5, 7, 15, 50 Gyr, without end. One tau for all discs. The window is 0.7 to 3.5.

## 3. Discs, measures, unknowns
All as in THQ1's criteria (f5765d27df): the same 7,904 discs, eight steps, level, spread and slope with gas share, the same unknowns and penalties, the same floor. The halo unknowns (mass, concentration) stay as there and act on g_sky only.
**One change, learned from THQ1 and so not blind:** line widths scatter more than listed (0.026 to 0.040 dex between two telescopes). Every model, law and Simba too, may add x = 0, 0.02 or 0.04 dex to the width error and takes its best. Spread is charged from both sides.

## 4. Not blind to
THQ1's two ends and their dependence on x (law 98 / 111 at 0.03 and 75 / 84 at 0.045; Simba 37 and 36), GSH1, SBL1. Nothing between the ends has been computed.

## 5. Words, per footing
C_w = least misfit with tau in the window; C_all = least over all tau; C_law, C_sim the ends. Made-up samples (40 each, x = 0.02): tau 2 true, Simba true, law true.

| word | when |
|---|---|
| **SETTLING HALOS BEAT BOTH** | C_all, at a tau that is neither end, lies more than 10 below both ends, and further below each end than in 97.5 per cent of the samples with that end true. The page says whether that tau is in the window |
| **SETTLING HALOS KEEP UP** | not the above; C_w - C_sim is at most +10, C_law - C_w more than 10, and C_w inside its own 99.9 per cent limit |
| **THE DISCS WANT HALOS THAT HAVE NOT SETTLED** | C_w - C_sim above +10 and above 97.5 per cent of the samples with tau 2 true |
| **CANNOT TELL** | else |

**FRAGILE** if a row gives another word. Rows (tau 0, 0.7, 1.5, 3.5, 8, without end; x = the main count's best): r1 lean of the width rule not applied; r2 WALLABY's lean; r3 x = 0; r4 x = 0.06; r5 above 10^10; r6 signal to noise 30; r7 ALFALFA alone; r8 u = exp(-t/tau); r9 t twice as long; r10 the settled part follows the law of the matter that was there a time tau ago, M (1 - tau/2t), not below a quarter.
**Printed, no word:** one share u for all discs, 0 to 1, no ages; what each question adds; what the unknowns take; the age test of section 7.

## 6. Controls before the real count
1. tau = 0 and tau without end give THQ1's own misfits at x = 0 within 3.
2. Made-up discs with tau 2 true: the least misfit falls at 0.7 to 7 in at least 34 of 40; C_w inside its 99 per cent limit in at least 38 of 40.
3. Ages shuffled among simulated galaxies of like star mass (MUTATE): with tau 2, the forecast slope with gas share must move by more than 0.01 dex toward that of one share for all in at least four of the eight steps, or the page says that ages play no part. The program exits 1.

## 7. Second program
Blind, from this page, on top of THQ1's own second program (`second_program/thq1b.py`), without reading this lane's program, results or commits. The word counts if both agree; if not, the milder stands. From harsh to mild for form B: WANT NOT SETTLED, CANNOT TELL, KEEP UP, BEAT BOTH; "milder" is the one nearer CANNOT TELL.

## 8. What each ending means, fixed now
- **BEAT BOTH:** the first sign on discs for form B's own way of working. tau becomes a third fitted number. It then has to foretell something not used here: at equal star and gas mass, discs with older stars nearer the law. Only then more is said.
- **KEEP UP:** on discs, form B with settling halos does as well as ordinary halos, at the price of one more number. No evidence for it. The law is then a state halos tend to, not a rule discs obey.
- **WANT NOT SETTLED:** discs accept form B only where its halos are ordinary ones. The return time from discs then lies above the window that tidal dwarfs and old discs gave, and those two readings of form B do not fit together.
- **CANNOT TELL:** speeds of discs are used up for this question too.
In every case the off-law halo is borrowed from Simba, which bends light too much (SBL1, FRAGILE). No ending is a complete theory.

## 9. Odds, written first
BEAT BOTH 0.10, KEEP UP 0.35, WANT NOT SETTLED 0.40, CANNOT TELL 0.15.
