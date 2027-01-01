Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.

# LCC28 departures from the frozen page

[FROZEN_CRITERIA.md](FROZEN_CRITERIA.md) is unchanged since its stamp. No target was dropped or made weaker. The route had no wrong step. What is different:

## Where the theorem asks less than planned

1. **H7 is not needed, nor is the second line of H5** (`u` near `f - r`). **Nothing depends on `delta`.** The route adds up the unsteadiness `N` at all places beyond `rho l` where `ga < 2`, and needs H7 so that a ray cannot come back to the last light. It is enough to look beyond the **last** place `a` of the ray where `ga >= 2`:
   - there `q = 0`, so `1 - q` at r is at most `1 = 1 - q` at `a`; what happens between r and `a` does not matter;
   - beyond `a` the slice leans little all the way, so `u` falls at a rate of at least 1/10 for ever. It passes nil once at most, and it is at least a tenth of the distance from there;
   - so the sum of `N` beyond `a` is at most `28 C / r^(1/6)`, for every slice and every far time (`settles_last`).

   The route's own way is proved too, with H7 and with a logarithm (`frame_sum`, `frameBound_log`, `frameBound_zero`). It is target T2. The final theorem does not use it.
2. **The first line of H4 is not needed.** H1 (spacelike) gives `abs(df/dr) <= 1.1`, and that is enough (`ray_slope_le`).
3. **T3 and T4 hold for all slices at once.** With 1, the scale `l = max(T, r1)` and the condition `f < r/2 beyond l` fall away. There is one distance, given by the far zone alone, beyond which every slice of every far time has `f < r/2` (`always_low`). So the end needs no two cases.
4. The final theorem is given twice: as asked, with H1 to H8 (`no_late_even_slice`), and with what it really uses (`no_late_slice`, structure `EvenEnough`). The first follows from the second.

## Where a hypothesis is written more exactly than on the frozen page

5. **H2 asks two things more in Lean:** `m >= 0`, and that `(8 nu^2 + ka^2 v^2) m` has a finite sum over r > R1. Without the second, "at most 16 pi E" would say nothing, because Lean gives an integral that does not exist the value 0.
6. `N` is not asked to be measurable. Its sum along a ray is taken from above, by a function that can be summed (`Unsteady`, `Settles`). If `N` can be summed, this is its sum (`unsteady_of_sum`).
7. `f` has two slopes at each place. The second slopes are not asked to be continuous. `abs(A - A0) <= C r^(-1/2)` is meant number by number.

## Other ways to the same statement

8. **T1.** In place of the inequality of Cauchy and Schwarz a split with a free number (`best_split`): if `x <= a s + b/s + c` for every s > 0, then `x^2 <= 8 a b + 2 c^2`. The constant is `6912 pi`; on the ECS2 page it is `400 pi`.
9. **T4.** Patches of directions in place of balls. A patch of radius 1/5 holds at least one part in 8000 of all directions, wherever it lies (`patch`). Compared are the radii `r` and `20 r`.
10. **T5.** A simpler floor, `4/5 T (1 - sqrt(T/r))`. It starts at r = T and stands at `2/5 T` at r = 4T. It holds from `T >= (200 C)^2` on. In flat space its bending is between 0.09 and 0.2 times `T^(3/2) r^(-5/2)`, the same power as the first part of `B`. The route's own floor is not used. Its numbers were worked out again and are right: w(4) = 0.45000, largest slope 0.4220, w(infinity) = 0.950.
11. **T6.** Compared are the radii `T/20` and `4T`. One smallness, 1/40000, serves everywhere, and `om <= 1/120000`.

## Added

12. **None of H2, H3, H4, H5, H6, H8 can be dropped** (`each_is_needed`). The frozen page asked this of H2 and H6 only. For H8 the example is a wide flat hollow, `f = T r^2/(r^2 + L^2)`, a spacelike slice of flat space that is not even; its bending is written a little too large. For H3, H4, H5 it is the hanging slice of T8 with false entries: its bending written as nil (H3), its bending and its lean written as nil (H4), its bending blamed on the far frame (H5). Those three are not true slices.
13. **T8 (b) also as a statement on `T*`:** no time serves for all energies (`no_time_for_all_energies`). And `T*` is never below R1 (`Tstar_ge`).
14. **T9** takes the first of the two ways offered: H3 and H4 from special relativity's form and the product rule. What it starts from is written in the structure `Seen`. That such a view exists, also of a slice that leans, is shown for the hanging slice (`hang_seen`).
15. **T10.** The explicit time is correct and far too large to be of use as a number: about `4.5e71 (E + 784 C^2)^3`. No care was taken to make it small.

## On the work itself

16. `check.py` has no separate run for things that are wrong on purpose. T8 and point 12 do that as theorems. Its self-test offers five short proofs. Four must be refused, one of them the theorem with nothing but H6 taken out.
17. Drafts of single files failed to compile many times, as usual. No statement was changed because of it, and no limit was raised. After the first full chain was proved by the route, the chain from T3 on was rewritten for points 1 to 4.
18. **The odds of the frozen page** were 0.93 to 0.97 for T1 to T8, 0.7 for T9 and 0.75 for T10. All ten came out PROVED.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
