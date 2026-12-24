# PART-051, Shifted copies whose potentials cancel: DEAD
What survives the cancelling has no positive resting value, and the force the row calls a push pulls like charge together.

**The chain.** One copy: V(t) = c_0 + Sum c_n cos(n t), t the angle. N copies, each turned by 2 pi/N:
- plain sum: Sum_k V(t + 2 pi k/N) = N c_0 + N (c_N cos N t + c_2N cos 2N t + ...). Exact. (The idea is Hook's, 1802.10093; its harmonic statement was checked in a web search, the sum is done here.)
- signs alternating (N even): the mean c_0 goes, and the leading harmonic that stays is N/2, not N: N (c_{N/2} cos(N t/2) + c_{3N/2} cos(3N t/2) + ...).

**Quick kills.**
1. *The mean.* In the plain sum it is N c_0, far larger than the rest. So the plain version has no small energy at all.
2. *The sign of what is left.* Without the mean, the remainder averages to zero over the angle. Its lowest point, where a field rests, is therefore **negative**. It is positive only near a hilltop, where the field rolls off.
3. *A constant.* Gravity also sees the constant of its own (Lambda). The turning symmetry says nothing about it: it is not mentioned, not forbidden. Alternating signs would need copies with the opposite sign of energy, and the row gives no reason for them.
4. *The push (step 3).* Let calm charge of density n change one copy: E(n) = min over t of [V_N(t) + n f(t)]. A minimum of straight lines in n always bends downward, so E'' <= 0 and the pressure n E' - E <= 0 (E counted from empty space). Like charge **attracts**. A push needs E'' > 0. This step is false, and no choice of N or shape mends it.
5. *Integer N.* True as said: only a list of ratios. For a pure cosine there is not even that; every plain sum from N = 2 on is exactly zero.

**Repair tried.** Alternating signs do remove the mean with nothing left over. The sign of the energy and the pull of step 4 stay. A push would need a second, vector-like field, which the row does not have.

**The number, had the push worked.** Step 4 of the row says remainder and slope share one prefactor. They do, but the remainder is smaller by z^N. Take the push energy as the largest slope S of one whole copy per radian, so s = height/S. Then for **any** shape:
- plain: the sum differs from its mean by at most N x S x (2 pi/N)/4, so s <= pi/2 and kappa >= 2.828 / 2.338 (canonical / alt);
- alternating: N/2 neighbour pairs, each differing by at most S x 2 pi/N, so s <= pi and kappa >= 2.000 / 1.653.

Both are reached by a triangle wave, checked in the program; 300 random shapes stay below. The usual axion shape (z = 0.48, quoted from memory) gives with alternating signs 2.51 / 2.07 at N = 2 and 5.25 / 4.34 at N = 4, and more for larger N. Direct sums and harmonics agree.

**Second reading.** The charge need not switch off a whole copy. Any fraction may be taken: with 1/16 at the ceiling, kappa = 1/2. That is choosing. The width f of the angle also stays free, and with it the range of the force.

**The large number.** N could supply it, but N is a hand-set integer, and it moves kappa the wrong way: the more copies, the larger kappa.

**What carries the row.** That a charge which upsets the balance of the copies is pushed apart by the slope it uncovers; the opposite is true.
