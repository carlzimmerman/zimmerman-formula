# HEQ2 RESULT: a conserved charge of size one with signs cannot make halos that sit on the law. SHUT, on canonical and on alt

2026-12-22. Criteria alone first (a232fba425). Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. No footing enters the proofs: a0 is any positive number. Footings never pooled. Cold dark energy, never a particle. Not blind: worked by hand first, and SHUT was expected.
A second reader worked it out alone first, then tried ten ways round it: CONFIRMED WITH CORRECTIONS, all taken in (`review/`). SHUT holds for the equation frozen on the criteria page: cold kinds, conserved charge of size one, a push of unlimited reach.

## In plain words

- **The question.** SYN25's equation keeps the law with form B's own push, but only by a rule: each halo has a push of its own and loose cold dark energy has none. Can a charge of size one, plus or minus, do that by itself? Matter at large would be an even mix and push nothing; each halo would be of one sign.
- **The answer is no.** The share of one sign decides two things, and they pull opposite ways. Matter gathers on time only if its share is well below 1. A halo sits on the law only if its share is 1. The charge is conserved, and while both signs are cold and stirred alike nothing makes them part.
- **Inner directions instead of signs** do not help either.
- **What stays open** is listed below. The main road left is a push whose strength depends on the state of the matter.

## The argument, step by step (`HEQ2.lean`, standard axioms only)

| proved | meaning |
|---|---|
| T1 `one_kind` | two kinds at rest together have the same charge |
| T2 `law_needs_full_share` | a round halo of share f that moves as one obeys the law at every pull if and only if f = 1 |
| T3 `share_growth`, `full_share_no_growth` | if both signs move together, in the matter age an unevenness grows as t^p with p^2 + p/3 = (2/3)(1 - f^2); at f = 1 it does not grow |
| T4 `charge_mode_swings`, `difference_bounded` | in an even mix that starts at rest, the difference between the signs swings and never grows, for any expansion. In the matter age it fades slowly, as t^(-1/6) (by hand) |
| T5 `all_alike` | a halo built of N pieces of charge size one has share 1 only if all N charges are the same |
| T6 `smaller_first` | an added attraction between like charges parts the smallest regions first. The rate law is assumed here, not derived from the equation |
| *added after freezing:* `push_at_least` | for a round body at rest the push is at least f^2 times its own cold pull, however strong the pull |
| *added after freezing:* `low_share_sinks` | a halo of share f < 1 can rest only where the pull is at least a0 (1/f - f) |
| *added after the review:* `one_pull` | already at one single pull the law forces f = 1 |
| *added after the review:* `loose_signs` | if the signs are free to part, whatever grows does so at sqrt(1 - f^2) in place of 1 - f^2 |

How they join:
1. The nearer the share of a region is to one, the less it gathers (T3, `loose_signs`). At one, only ordinary matter pulls it, and that is 12 times too little (more if ordinary matter starts smooth).
2. In an even mix no share builds up while matter is still smooth (T4). If like charges are made to attract, the smallest pieces part first (T6), and a galaxy made of many pieces of both signs has a small share again (T5).
3. A region that gathers on time therefore has a share well below one. If its signs are locked together, its halo cannot rest where the law is seen (T2, `low_share_sinks`). If they are loose, they cannot rest at one place at all (T1), and it is an ordinary halo of crossing streams.

## Numbers (`heq2_numbers.py`, no vote)

Ordinary matter is a sixth of the whole and always pulls. How far an unevenness is behind an even mix at redshift 1, starting at 1100:

| share f of the region | signs locked | signs free | its halo rests only above |
|---|---|---|---|
| 0.1 | 1.03 times | 1.01 | 9.9 a0 |
| 0.5 | 2.0 | 1.5 | 1.5 a0 |
| 0.9 | 8 | 5 | 0.21 a0 |
| 0.95 | 10 | 8 | 0.10 a0 |
| 0.995 | 12 | 11 | 0.01 a0 |
| 1 | 12 | 12 | anywhere: the law |

- Below a share of 0.95 a halo cannot rest at a tenth of a0 at all. To need no more than 10 per cent less ordinary matter than the law says there, the share must be at least 0.995.
- Ten pieces with signs drawn at random have a typical share of 0.32. All ten are alike once in 500 times.
- **In formed halos** (second reader, round shells, 3000 of each sign, both stirred alike): an even mix keeps an even core. Signs shifted by 13 per cent, or a core of one sign inside a shell of the other, mix down to a share below 0.1.

## What it does not cover

- **A push that depends on the state of the matter** (held or loose, one stream or many). SYN25 does it by rule. OPR7 did it with a soft clock and fails at the light round lone galaxies, as ordinary halos do too. KWH1, with the whole halo, is ONLY STRAINED by galaxies (FRAGILE on canonical) and SHUT, FRAGILE with clusters.
- **Many clocks without signs.** Lane SYN26 works on that now.
- **Charges whose size is not one, or unequal charge per mass.** Open. An uneven mix can then be neutral at large, and it would have to be locked together later.
- **One sign stirred more than the other.** In the second reader's shells the core then keeps a share of 0.55 to 0.78, not 1. Stirring made late is open.
- **A push of finite reach.** That needs no signs; it is OPR5's lane.
- **A charge that is not conserved.** Then something must say when it is made, which is a switch again.
- **One-sign patches laid down at the start.** Inside such a patch the cold part does not gather by its own pull, and opposite patches that fall together mix. A patch per halo would also be a number per halo.
- Sideways and out-of-round motion, and light. No data were used.

## Lesson for the halo equation

Three results point the same way. In form B's equation loose cold dark energy pushes too (OPR10). Form B's clock (n = 1) misses the Bullet Cluster's masses (CXC2: SHUT, FRAGILE; a clock with n = 3 passes in one fast case). A signed charge of size one does not do it either (here). Of the roads tried so far, the one left standing is a push that knows that matter is held. HEQ1 shows the other side: with no push at all halos form (taken from standard simulations), and the law is not in the equation.

## What was wrong on the way

My first draft moved both signs as one body when they gather. Free signs gather faster, at sqrt(1 - f^2); the second reader found it. The word did not change, because at the share the law needs both are 8 to 12 times behind.

## Files

`HEQ2.lean`, `HEQ2_MUTATE.lean` (four altered statements, refused), `HEQ2_FALSE.lean` (two of them proved false), `compile.sh`, `compile.txt`, `compile_MUTATE.txt`, `heq2_numbers.py`, `heq2_numbers.out`; `review/`.

Termination line: HEQ2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
