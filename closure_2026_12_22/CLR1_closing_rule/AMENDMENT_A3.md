# CLR1_closing_rule, amendment A3: a halo that was cut too short, and one more test for the second line

2026-12-22, about 19:55 EST. Written before OPR7's word, OPR8's word, KWH1's word or any number of CXC1 was in. Information only; adopts nothing. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled.

**Not blind.** Told to this session by the sessions that run them, as unchecked: OPR8's pairs so far read, for the mildest theta on both footings, 2 RULED OUT, 3.5 and 6.3 STRAINED, 10 ALLOWED; OPR7's lensing gate with the own halo failed at every stiffness before its code was edited and restarted. OPR7's addendum page (read) says the same. So it is known that OPR7 may well read FAILS AT G5 or G6. On disk and not opened when this page was committed: `opr7_lensing.json` (19:39) and `opr8_grade.json` (19:28).

## 1. Part A2: when a failure hangs on a halo that ends too early

OPR7's gates G5 to G8 use CLF3's halo, which stops where the stiffness sets in. The session that built it points out that the same equations also let charge rest farther out, behind an empty gap. Its lane KWH1 (criteria f74a9e5985) counts again with the whole halo. By the rule of amendment A2, a later test may soften a SHUT and never make one:
- OPR7 fails at G1 to G4 first: KWH1 changes nothing.
- OPR7 fails at G5 to G8 first, and KWH1's word for galaxies is STAYS SHUT, NOT EVALUABLE or NOT IN: OPR7's word stands.
- KWH1 reads ONLY STRAINED, or OPEN AGAIN with [ROTATION CURVES AGAINST]: A2 reads CANNOT TELL, marked [WHOLE HALO].
- KWH1 reads OPEN AGAIN without that mark: A2 reads WINDOW if OPR8 leaves at least one mu_out up to 10 not ruled out, else CANNOT TELL, marked [WHOLE HALO].
- OPR8 ruling out every mu_out to 10 still shuts A2.

KWH1's word with the clusters (ONE WINDOW, STRAINED, SHUT) is printed beside, whatever it is. The page also prints A2 without KWH1. The milder of KWH1's two programs counts.

## 2. The second line gets CXC1

CXC1_clocks_cannot_cross (criteria 02ae6bb91c, 19:47:35) asks part A3's question of colliding clusters: can the invisible mass be one clock, at any stiffness? It was designed after OFC1's first results, so it does not vote on the first line. On the second line ("if the later tests were allowed to vote", Carl's decision) CXC1 reading SHUT for form B's own clock, n = 1, makes A3 SHUT there, even if OFC1 reads WINDOW: a halo has to pass both, standing still and colliding. Any other word of CXC1 changes nothing. The page says which other shapes of the clock CXC1 leaves open.

OPR9 (be1455ba83: ONLY STRAINED LEFT on both footings, FRAGILE on alt) and KWH1's cluster word are listed beside and have no vote on either line.

## 3. The program

`clr1_rule.py` does this. Checked: with KWH1 NOT IN it gives the word of the program of amendment A2 in every combination; no later test can shut anything on the first line; no added SHUT opens anything; the wrong twin is caught, exit 1 (`clr1_rule_test_A3.out`, `clr1_rule_test_A3_MUTATE.out`).

Termination line: CLR1_closing_rule amendment A3; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
