# LCC26: departures from the frozen page

The frozen page is unchanged (sha256 in [FREEZE_STAMP.txt](FREEZE_STAMP.txt), compared at every run of `check.py`).

## 1. T1 is false to the letter. What was repaired

The frozen page expected this (odds 0.02 for the letter). It is now proved.

- **The bit at rest where nothing pulls.** It stays there for ever, so (A) ties it to no other bit. The test "held only if at rest where nothing pulls, and W < 0" meets (A), (B) and (C) as they were given and is wrong for every bound bit that moves or is pulled (`as_given_is_false`, for real round halos `as_given_is_false_even_balls`). Repair: the first half of (C), "a bit at rest inside is held", is asked at a place where something pulls. And this one bit is left out of the conclusion; that is needed by itself (`rest_stays_free`).
- **"Flies by far away" at W = 0.** In halos with gravity alone W is below nil at every place. There "false at W = 0" asks nothing, and the test "held if W < 0" passes (`flies_by_at_nil_asks_nothing`). Repair for these halos: some speed s such that bits with that speed, at W and g as near to nil as one likes, are let fly. For halos with a push of their own W = 0 occurs, and this half of (C) stays as it was given.
- **Energy nil** was left out in the statement as given. It has to be: "at or below nil" passes too (`zero_energy_stays_free`).

## 2. Less is asked than the page asked for (each makes the theorem stronger)

- (A): one single round halo of any shape, and only bits that fall straight through its middle. The page hoped for all even balls.
- (B): only for s >= 0 and g >= 0. In the form "only of what (A) leaves over" it is asked of energies, not of states. Then one halo is not enough (seen on paper, not in Lean): one shape in every size is used, with middles as deep as one likes.
- (C): in the theorem on one halo it is asked at pulls that occur in that halo, and the conclusion holds at those pulls.

## 3. More than the page asked for

- **Tests that read a fourth number at the place.** Found on the way, not on the frozen page. A test that also reads the density, or the direction of the motion against the pull, can meet all demands on single even balls and not be the rule (`a_fourth_number_breaks_it`, `the_direction_breaks_it`). The door is shut again when (A) is asked of a few more steady fields. For a test that reads all five numbers: single even balls with their outside, and fields with three curvatures about a middle, as inside an even ellipsoid (`T1_all_five`). For the density only, real round halos do: two even balls, one inside the other (`T1_with_density`). For the direction only, wells squashed along one axis do (`T1_with_direction`); no class of round halos would. By section 3 of the frozen page a theorem with wells would count as weakened for T1 itself. These are additions and carry no word of their own.
- T1: lone points of charge are not enough, the inside of the halos is needed (`points_are_not_enough`). One ball decides all pulls up to the one at its surface (`one_ball_is_enough`).
- T2: the work of all other pulls (`halo_energy_rate`), and that every other factor in front of H fails on a real fall (`wrong_factor_fails`).
- T3: no colour ever holds more than the larger of the two halos had (`larger_halo_is_the_cap`); a halo of one colour stays one (`one_colour_stays`); two different colours never become one, at right angles or not (`two_colours_never_one`). Sites and energy may change with time.
- T4: all nine ends of a touch, for heights of any sign (`touch_table`), and the largest speed at which two broken bits fly apart (`speed_apart`, `speed_apart_reached`).

## 4. T4: two ends were missing in the list

"One goes over while the other breaks" was not on the list. It needs a height that is not negative, like "one breaks alone" (`first_over_second_breaks`, `second_over_first_breaks`). The conclusion for negative heights stands as it was given. "One goes over alone" and "both in the same halo" are the same two ends.

## 5. Order of work, and the sabotage

- The attack by numbers was run before the first Lean file, in its parts on T1 to T4 as they stand on the frozen page. The part on a fourth number was added after its two Lean files, as a check from another side. [attack.out](attack.out) is from a run at the end; the numbers of the first part are the same as in the first run.
- The altered statements named on the frozen page are all there. Those that are FALSE are proved false in `LCC26_FalseVariants.lean`. That Lean refuses altered copies of the proofs is a weaker sign, and it is kept apart in [mutate.out](mutate.out).

LCC26; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
