# MATH-021, Monster symmetry fixes gravity's ground level: DEAD

With positive vacuum energy this kind of gravity has no holes, so there is no "first hole" whose pull could be a0. Where the holes do exist, with negative vacuum energy, the number is kappa = 2.9, or anything below that for the other allowed theories.

**The idea.** In a world with two dimensions of space, the simplest gravity may be a rigid theory without a free number. Its list of states is a famous function, 1/q + 196884 q + ..., tied to the largest exceptional symmetry, the Monster. The ground level should give dark energy and the lightest hole should give a0.

**The chain, where the theory exists** (l = radius of curved space, G3 = Newton's constant there).
1. The theory's one number is the central charge 3 l/(2 G3) = 24 k, with k = 1, 2, 3, ... So l = 16 k G3.
2. Empty space has the energy -2k/l. The first hole, for every k, has the energy +2/l.
3. A hole with energy M has the radius r with r^2/l^2 = 8 G3 M, so r = l/sqrt(k). The pull at its horizon is c^2 r/l^2.
4. If l stands for c/H: a0/(c H) = 1/sqrt(k), and kappa = 2.894/sqrt(k). The Monster is k = 1: **kappa = 2.89**.

The second way counts states. The 196883 lightest states in each half of the theory give the entropy 2 ln 196883, hence r = 0.970 l and kappa = 2.81. For k up to 40 the exact count and the energy agree within 3 per cent ([program](MATH-021.py), [output](MATH-021.out), B).

**Where it breaks.**
- **The sign.** All this needs negative vacuum energy. Ours is positive. There the horizon function is 1 - 8 G3 M - r^2/l^2. It has one root, the outer horizon, and none that belongs to a hole. At the energy step from the ground to the first hole (8 G3 M = 2) there is no horizon of any kind (D). The central charge also becomes imaginary, and 24i is not on the list.
- **"The symmetry forbids an added constant" is not so.** The function keeps its symmetry whatever number is added to it (checked for -744, 0 and 1000). The 744 is dropped because one wants no light states. It also counts states and is not an energy. The true vacuum energy sits in k, and every whole k is allowed.
- **k is a choice.** kappa lies between 0.29 and 0.83 for every k from 13 to 99, and is 0.50 at k = 33 or 34. Nothing selects those, and they have no Monster. If k is taken from the entropy of our own horizon (about 1e122), kappa is about 1e-60.
- It was never settled whether the theory exists at all for k above 1, or whether k = 1 really is gravity.

**Second readings at k = 1:**

| what is read | kappa | with the curvature of the largest hole in our space (l^2 = c^2/(3 H^2)) |
|---|---|---|
| energy of the first hole | 2.89 | 5.01 |
| count, both halves | 2.81 | 4.86 |
| count, one ln 196883 for the whole hole, as the row's to-do says | 1.40 | 2.43 |

None is near 1/2. That would need about 77 states in place of 196883. The large number does not help, because only its logarithm, 12.2, enters, and that is divided by 8 pi.

**Also missing:** the step from three dimensions to ours, and any link between a hole's pull and the push of calm charge. The row gives neither.

**What carries the row:** that a theory which needs negative vacuum energy goes over to positive vacuum energy with its first hole intact. It does not.
