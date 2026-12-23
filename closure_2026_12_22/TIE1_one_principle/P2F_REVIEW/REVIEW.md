**UPHELD WITH CORRECTIONS.** NO SELECTION stands on both footings, but the lane's general sentence is too wide in three places: "far too small" is true only of the law's own share, a rule that removes every constant does not remove kappa, and the third branch is weaker than the page says.

2026-12-22. Independent review of `../P2F/`. Information only; adopts nothing; kappa = 1/2 stays FITTED. Footings never pooled; pairs are canonical / alt. Programs: `review.py` (passes; altered copy fails four checks), `Rev.lean`, `P2F_as_found.lean` (the page's file, unchanged). V is in units a0^2/(8 pi G).

## What I derived again, and what holds

| rule | my leftover | does V a0^2 drop out? |
|---|---|---|
| action over volume; action averaging to zero | <T>/2 - <L>, sign and factor as on the page | yes, exactly |
| sequestering, law on matter's side | <T>/4 | yes, exactly |
| sequestering, 2016 form | the square of the total is set by a flux and by differences such as <T^2> - <T>^2 | yes, exactly |
| self-tuning vacuum | zero at balance. If a0 depends on q, a0 is tied to the *other* constants and the total is still zero | yes, at balance |
| trace-free, fixed volume | one free number | V is absorbed in it |
| Barrow and Shaw | only the total enters; its size comes from the age and the curvature | V is absorbed in it |
| degravitation | the sum, made smaller by one factor | **no**: V shrinks with everything else |

The law's two leftover functions, the share 1 - n/4, the page's table and its program all reproduce.

## Corrections

1. **"What is left is far too small" is wrong as a general statement.** The page's table holds only the law's own share. The volume rule also leaves matter's: +<rho_m>/2 if matter's Lagrangian is -rho, -<rho_m>/2 if it is zero (Carroll and Remmen's reading; also a cold field with L = P). With history cut today that is 0.82 of the dark energy, over 1000 times every entry in the table. SHO34 has this case (R1: 0.613 / 0.507, and A2: negative). Barrow and Shaw's leftover also has the right size. Trace-free gravity allows any size.
   *Wanted, section (b):* "The volume rule also leaves half the average matter density, with a sign that depends on how matter's Lagrangian is written. It can have the right size if history ends about now (SHO34, R1). a0 is not in it. The table is the law's own share alone."
   *Wanted, for the lane:* "what the law itself leaves is far too small".

2. **Removing V from the leftover does not remove kappa.** `blind_hides` says that the leftover contains no V. It does not say that kappa has no value. A rule can see only the sum, be blind to every constant, leave a fixed positive energy, keep a0 fixed and carry any kappa (`blind_and_tied` in `Rev.lean`). This happens when a0 is made of the leftover itself (see "A fourth branch").
   *Wanted, section (d), in place of "In words":* "A rule that forbids every constant takes the law's own constant out of the leftover. Kappa is then a number only if a0 is tied to that leftover by a second statement, and the factor in it is put in."

3. **`fork` is weaker than the text around it.**
   - It does not use the sum-only premise. It is about functions of one variable.
   - The page's third branch lies *inside* its first alternative when matter's constant is the thing added (`third_in_fork`). So `fork` does not separate the branches.
   - *Wanted:* "`fork` says only this: with one kappa for all, either the leftover does not change, or a0 does. The third branch is in the first case."

4. **The third branch is worse off than "open".**
   - *Global form (2013):* a constant, positive V a0^2 that is the dark energy we see makes the volume endless. By the authors' own condition all particle masses are then zero. So the two cannot both hold, unless something else ends the expansion later. P6 is a **fail**, not open.
   - *Local form (2015):* an endless universe is allowed, but the total is (share) x V a0^2 **plus a free flux ratio**. That is two free numbers for one measured one. "V needed" (100.5 / 68.9, 201 / 138) then holds only if the flux ratio is set to zero by hand.
   - *Wanted:* add both points to the list under the table in (c). TRADE stays.

5. **"The repair closes the door" is right as algebra, but it is not forced.** In the 2016 form V a0^2 does drop out. One may still keep the 2015 form and accept that loops with gravitons are not cancelled.
   *Wanted:* "The door is closed for anyone who adopts the 2016 form. It is not a proof against the 2015 form."

6. **The averages are today's space, not space-time.**
   - 0.013 a0 is not an average over space either. VAC1 review A has it as the typical pull behind a drift of 620 km/s.
   - Weighted over space-time up to today, the mean pull is 1.5 times larger. Up to a = 5 it is 8 times smaller. No verdict changes.
   - The bound "above 44 / 36" is not valid for case C, where the total pull is 0.12 a0. There it is 14 / 12 today. The program's check leaves case C out without saying so.
   - Leftovers are zero in an endless universe, and a positive constant of the measured size makes it endless. So the table's assumption, "if the leftover were all dark energy", contradicts itself.
   - *Wanted:* "In these rules kappa has no value at all. The table only shows how far off the most generous reading is. It uses a typical pull of today. Lowest bound over all cases, history ending today or later: 14 / 11."

7. **Barrow and Shaw's miss is conditional.** The -0.0055 uses zeta_b = 1/2, a model of the baryon, and the curvature goes as zeta_b. Below zeta_b = 0.28 Planck's 2 errors are met.
   *Wanted:* "3.3 errors away for their choice zeta_b = 1/2". In the P6 row, not a fail by itself.

8. **The premise "sees only the sum" does not make degravitation blind.** It makes every constant smaller; it forbids none. *Wanted:* take it out of the P2 "pass" and say so.

9. **"Never exactly 1/2" can be stated more widely, and matters less.** With H from the dark energy alone, pi being transcendental, a0 = q c H misses 1/2 on canonical for q = (algebraic number) x pi^s with any rational s except -1/2. Lean has only q rational and q rational over pi. On alt, with the same H, the measured share 0.685 comes in, 1/2 is met at q = 0.209, and the theorem says nothing. The data (12 per cent) cannot tell "exactly 1/2" from 0.461.
   *Wanted:* "This is a remark about numbers. It excludes no theory." It should not be in the lane's headline.

## A fourth branch: generous first, then strict

| idea | what it gives | why it fails |
|---|---|---|
| **a0 tied to the average curvature**, one rigid number: a0^2 = s c^4 <R> | blind to every constant, the law's too; at once everywhere; any kappa. 1/2 needs s = 0.00249 / 0.00363; s = 1 gives 10.0 / 8.3 | s is put in. The same kind of tie as K594. TRADE |
| **self-tuning vacuum pushed off balance**: a0 in proportion to the push, leftover to its square | kappa does not depend on the push. New next to K208, which has a0 in proportion to q itself | needs a stiffness of 100.5 / 68.9 in all, put in. A new constant above about (3 TeV)^4 moves a0 by more than 10 per cent, at Planck stiffness. Left alone it swings and acts like cold matter, not dark energy. TRADE at best |
| **a rate**: leftover = B (a0^2/8 pi G)(a0/cH)^m | a0 = q c H with q^(m+2) = 3/B. B = 1, m = -1, 1, 2: 8.7, 4.2, 3.8 / 7.2, 3.5, 3.2 | misses, and B is free. It falls back into "a0 follows the total" |
| **the law's logarithm set to zero at the Planck acceleration** | V = -284 / -284 | negative: no kappa (sign ignored: 0.297 / 0.246) |
| symmetry or topology that spares only V | scale weight is the page's third branch; a flux gives a free ratio (K208, K279, K303) | no further one found. This is not a proof |

So there is a fourth reading: *the rule is blind, and a0 is tied to what is left*. It belongs under "a0 follows the total" only if "total" means the leftover, not the constants added.

## Lean

The page's file compiles unchanged: ten theorems, no sorry, standard axioms. The page's own list of what Lean does not certify is honest.

| theorem | what it certifies |
|---|---|
| `blind_hides` | a function of a sum that ignores shifts is constant. One line of logic |
| `fork` | see correction 3 |
| `scale_share` | two given equations give 1 - n/4. The equations are typed in, not derived from an action |
| `third_branch`, `not_sum` | arithmetic on a formula, `left`, that is **defined** as the answer. V is defined as 8 pi/kappa^2. Sequestering is not in them |
| `leftover_nonneg`, `leftover_le`, `kappa_large` | true bounds on the law's share in the volume rule only. Not sequestering, not matter's term |
| `never_half`, `half_possible` | true; canonical relation only |

*Wanted:* the header "sequestering with the law on gravity's side removes every matter constant" should read "the formula that sequestering gives, taken as the definition". The headline should not be called a theorem.

## The strongest general statement that is safe

Premises: (a) the law is form B with a constant a0 and a rest energy V a0^2/(8 pi G); (b) the rule acts on gravity's equation only through the sum of all constant energies; (c) adding any constant to that sum changes nothing that can be measured. **Then what the rule leaves as vacuum energy does not contain V, so the law's own constant cannot set kappa. In the volume and sequestering rules the law's share of what is left is an average over its pulls, thousands of times too small or more, and zero in an endless universe. Kappa can then be a number only through a second statement that ties a0 to what is left, and in every such tie looked at the factor is free or misses.** A rule that breaks premise (b), such as sequestering with the law on gravity's side, can keep V, but V stays free, and in the forms published so far it meets either massless particles, or a second free number, or its own removal. This covers the rules listed. It is not a proof that no other rule exists, and the part about "every tie looked at" is a record of trials, not a theorem.

## Not checked

- Tseytlin's paper, Lombriser's, and the degravitation papers at source. I read parts of Carroll and Remmen, Barrow and Shaw, Klinkhamer and Volovik 2008, and the three sequestering papers.
- The law's full equations inside any rule. Matter's averages in 2 use today's expansion history, so their sizes are indicative.
- That the pushed vacuum swings is my own estimate for a simple spring, not a solution of the authors' equations.
- `review.py` computes 32 values of kappa, most of them bounds. None is offered as evidence.
