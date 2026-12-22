# OVL1 audit (independent, sceptical)

2026-12-22. Information only; changes no word and no gate. kappa = 1/2, 5.41 and L* are FITTED. Pairs are canonical / alt, never pooled.
Own code: `a1_static_and_fork.py`, `a2_growth.py`, `a3_rows.py`, `a4_discs.py`, `fork_total.lean`, each with its output beside it. "h" = height of 0.55 in errors.

**In short.** The equation, its threshold, its growth numbers and the rows I repeated are right. Three claims on the page are not: the fork is stated more strongly than it is proved, "as well as anything on record" is false, and the disc word hangs on a few discs and on the halo count, which the page does not say.

| claim | verdict | evidence |
|---|---|---|
| static state, any directions (y along N, u along P, lock at \|P\| <= F'(\|N\|) + s) | CONFIRMED | 6000 random 3D cases, no trial state lies lower |
| max(law(b - s), b + c) for parallel pulls | CONFIRMED | own grid descent, both equations, within 7e-8 |
| s = (1 - sqrt(1 - f))^2 = 0.00661 is the least threshold | CONFIRMED | 0.00661110 by scan, at 0.0885 a0 |
| Lean file compiles, standard axioms only | CONFIRMED | recompiled, output identical; no theorem found with premises that cannot hold. The altered copies were not recompiled |
| fork: "no galaxy outskirts can feel the law" | OVERSTATED | Lean bounds u (pull beyond the cold part's), not the total pull. Counterexample proved: `total_not_bounded` |
| first equation, growth +0.67 at k 0.05 and 0.2 | CONFIRMED | own 3D solver: responses within 0.1 per cent on the same web; own web, alt: +0.67 |
| growth, total matter "+0.67 at most" | WRONG as worded | their own table: k 1 and 3 today +3.1, +3.8 / +3.9, +5.1 per cent |
| second equation, growth exactly standard | CONFIRMED | follows from the lock when ordinary matter follows the total with share f or less; lagging boxes show 3e-15 |
| G10a, X-COP | CONFIRMED | 0.0549 / 0.0581, second 0.0545 / 0.0560; X-COP +0.002 (35 clusters) |
| "as well as anything on record on the rows" | WRONG | G11a 171 / 148 against 146 / 123 (NWT31), 127 / 95 (law alone); NWT31 also meets the groups row |
| isolated lenses 17.0 to 27.5 against 33.7 to 96.2 | matches the .out; NOT RECOMPUTED | see error 5 for what is left out |
| discs STRAINED | OVERSTATED (not firm) | without the strongest 1 per cent of forecasts 0.5 / 1.4 errors; own halo +0.1 dex 1.3 / 2.6, -0.1 dex 4.0 / 4.8 |
| second equation not better, by the frozen rule | CONFIRMED, reason misleading | only the missed E1 blocks it, not the lenses |
| the other numbers in RESULT.md | CONFIRMED | compared with the .out files; mismatches are listed below |

## Errors, in order of weight

**1. The fork is overstated.** `RESULT.md` verdict 6 and section "The fork"; `OVL1.lean` header item 7 and the comments of `share_fork` and `fork_price`.
- What is proved: if the mix has u = 0 at N, a smaller share has u.N <= 0 at that N. u is what ordinary matter feels **beyond the cold part**. The total pull is y + u, and y is not bounded.
- Counterexample (`fork_total.lean`): one local energy, mix exactly Newton at N (y = N, u = 0), share 0.04 picks y = 3 N, u = -0.2 N. Ordinary matter feels 2.8 N at the same pull.
- Asking for Newton in the mix at **every** pull does not restore the words either. The total can still exceed Newton's by the fraction (f - p)/(2(1 - f)): 7.0 per cent for p = 0.038, 4.5 for 0.08. States that reach this are in `a1_static_and_fork.out`.
- What can be said (`total_bound`, proved): if the mix is Newton's from N up to N(1 - p)/(1 - f), the total for share p is at most N (1 + (f - p)/(2(1 - f))). The law asks for 1.2 to 5 times N there, so **the physical conclusion survives with this extra premise**.
- The premise "u = 0" is also not "left to Newton": a law that reads the sum has u = 0 everywhere and boosts the mix 6.3 times at 0.03 a0.
- Not covered, and to be named: energies that change with cosmic time (an evolving a0); further local fields with sources of their own; ordinary matter's pull not parallel to the total; and places without symmetry, where the local fluxes differ from Newton's pulls by a curl. `fork_price`'s comment on growth is an inference, not part of the theorem.
- Write instead: "If a local field energy leaves well mixed matter to Newton at every pull, matter with a smaller ordinary share feels at most about 7 per cent more than Newton at the same pull and the same cosmic time (parallel pulls)."

**2. "With nothing tuned it does as well as anything on record on the rows"** (`RESULT.md` verdict 2). False, see the table. By the lane's own word it fails two rows; NWT31's rule misses only G11a. The page never says that G11a is worse than with the law alone (127 / 95).
Write: "With nothing tuned it passes G10a, X-COP and G13a. It fails G11a, by more than the law alone or NWT31's tuned rule, and does not reach FOLLOW on groups."

**3. The disc word is not firm** (`RESULT.md` verdict 3, words table, "What is weak"). Kindest case, my loops on the lane's own chain (`a4_discs.out`):

| | canonical | alt |
|---|---|---|
| as in the lane | 2.6 (h 3.8) | 3.8 (h 4.5) |
| strongest 1 per cent of forecasts out (SYN14's own check) | 0.5 (h 1.9) | 1.4 (h 2.5) |
| own halo +0.1 dex | 1.3 (h 2.4) | 2.6 (h 3.5) |
| own halo -0.1 dex | 4.0 | 4.8 |

- So the word runs from SURVIVES without power to RULED OUT inside a plausible error of the halo count. STRAINED is fair as the middle, but only with that sentence beside it.
- 0.55 is applied the right way (same likelihood, kindest case). But it was set for pulls from ordinary matter (SYN12's factor 1.8). Here the push comes mostly from the neighbours' **halos**, and the bend is one median disc's, rescaled. Neither error is in the 0.55.

**4. A word chosen after the first result reads as the frozen one.** `DEPARTURES.md` D18 says "the reported words stay those of the frozen test".
- For the first equation the rule fixed beforehand (D3) gave **SURVIVES** on canonical and STRAINED on alt (`ovl1_discs.out`, "FIRST WORD"). STRAINED on canonical comes from the harder version, written after that word was known (D5 says so itself).
- `RESULT.md` does not mention the first word. Write: "first word SURVIVES / STRAINED; a harder version, post hoc, STRAINED / STRAINED". Correct D18.

**5. The lens paragraph leaves out what speaks against it** (`RESULT.md`, below "Numbers").
- "The one place where the first equation does clearly better" than halos alone contradicts the table: G11a is 171 / 148 against 429.
- That G11a lead **reverses** in the set-up the script calls most realistic: 242 / 282 against 226 for halos alone (`ovl1_lens.out`). With lenses 0.1 dex lighter it returns (153 / 167 against 229). Both belong on the page.

**6. Growth row** (`RESULT.md`, "Numbers"). Write "+0.67 at most at k 0.05 and 0.2, the graded scales; +3 to +5 per cent at k 1 and 3 today, not graded". Ordinary matter alone is up 22 to 34 per cent there, and the tables do not feed that back into the pull.

**7. Why the second equation is not better** (`RESULT.md` verdict 5). The sentence follows "lensing gets much worse". G11a already failed for the first equation, so it cannot block. What blocks is E1, which the page itself says "tells nothing". Say so.

**8. xi of the second equation is a hand-chosen number.** The frozen rule asks for this if any xi from 30 to 30000 fails, and 30 does (D15 agrees). `RESULT.md` marks only the first equation "by hand", and "any xi above about 36" was tried only up to 30000.

**9. Smaller points**
- Verdict 2 calls groups "undecided"; the frozen word is FAILS (groups R2500). Use one word.
- "Less than the cosmic share outside about 50 kpc (0.04 to 0.08), at 0.07 to 0.004 a0" holds for 1e10 Msun. At 6e10 Msun the share at 50 kpc is 0.151, about cosmic (`ovl1_fork.out`).
- In the law zone cold dark energy does not feel ordinary matter's Newton pull at all (y = a0 c/(a0 - c)). That is a strong statement and is only implicit on the page.
- Attack D4: the shells pack the halo more than the formula used in the rows, 1.72 against 1.46 inside 10 kpc and 2.34 against 1.60 inside 5 (6e10, canonical; the Newton twin does the same). `RESULT.md` does not report it.
- `ovl1_growth_threshold.out` prints "law open in 0.83 per cent of space" at z 30, where the rule keeps everything locked and the pull is Newton's to 1e-15. It is a leftover of the split variables, not space with the law on.
- A1 (weak field from the action) is checked in sympy only; the criteria ask for sympy and then Lean. Not logged.
- `one_solution` is stated for the first energy only; for the second there is strict convexity (`energyT_strictConvex`) but no such theorem.
- `ovl1_exact.out` names a theorem `energy_forced`; it is `energy_fixed`.

## Not checked

- G13a, G11a, the groups, the Milky Way and the isolated lenses: read against the .out files, not recomputed.
- The wave count (T1), the lapse identity, T3, T5, T8, T9, the action's weak-field limit (A1), the static disc solver, the shells and the two star clusters: outputs read, no second method.
- The bend solver (`ovl1_bend.py`): read, not repeated. In `a4_discs.py` the outside field, bend tables and likelihood are the lane's own.
- The nine papers; T6, T7 and "without the screen the Solar System fails" (carried from SYN11A).
- The growth check uses the same linear web model and the same range-term numbers as the lane.
