# PART-053, Geometric series from a rescaling anomaly: DEAD
The rescaling gives a logarithm, not the fraction E/(1 + E); and the energy that comes with it is exactly zero.

**The chain, written out** (a = N g^2/(8 pi^2), gauge group SU(N), no matter)
1. The holomorphic coupling runs at one loop only: 1/a_h changes by 3 per unit of ln(scale). Holds.
2. Rescaling the fields to standard size: 1/a_h = 1/a + ln a (Arkani-Hamed and Murayama, [hep-th/9707133](https://arxiv.org/abs/hep-th/9707133), eq. 2.10; looked up, rewritten in a, up to a constant C).
3. Together: da/d ln(scale) = -3 a^2/(1 - a), the known exact running (eq. 2.12). Checked by differences in the program.
4. The row: so D = E/(1 + E), with E = a and D = a_h. **This is where it breaks.**

**Why step 4 is false.** The denominator 1 - a sits in the *rate of running*. The relation between the two couplings, which is what must match D(E), is
D = E/(1 + E ln E + C E).
- With C = 0, D is larger than E for every E < 1. Then g_N = a0 (E - D) < 0: ordinary matter would weigh less than nothing in every weak-pull region. At E = 0.1 it gives -0.030 where the law has +0.009.
- D peaks at E = 1 and then falls; the law rises to 1.
- A constant C only moves the change of sign to E = exp(-C), and the logarithm stays.

**The row's quickest kill (sign).** It can be dodged: turned round, the law reads E = D/(1 - D), which has the minus sign. The row does not fail for that reason.

**Repair, once.** The law does come out if the logarithm is dropped and C = 1 kept: 1/D = 1/E + 1. But that is plain one-loop running over a chosen stretch, with no rescaling in it, the opposite of the row's idea. Nothing says why a coupling should be the pull of a halo. The stretch goes into the unit of a0. So the shape can be copied and a0 stays free.

**The energy, step 5 of the chain.** In rigid supersymmetry a constant is indeed forbidden, because V is a sum of squares. But for the same reason V = 0 exactly in the states with a gaugino condensate; the condensate itself is not an energy (standard, from memory). So s = 0 and no kappa exists. With gravity the part from the condensate is -3 |W|^2/M_P^2, negative, and constants are allowed again. A mass for the gaugino gives an energy proportional to that mass, which is free. No version gives a fixed positive rho_DE.

**A trap to name.** Calling 8 pi^2/N the number s gives kappa = sqrt(N/(2 pi)) = 0.399 / 0.330 for N = 1, 0.564 / 0.466 for N = 2, 0.691 / 0.571 for N = 3, 0.798 / 0.659 for N = 4. All are in the window, but no step leads there: the energy is not a0^2/(4 pi G) times a coupling. N is chosen too, N = 1 has no such running at all, and exactly 1/2 would need N = 1.57.

**Other tests.** *Does the vacuum push?* The condensate fills empty space and has nothing to do with calm charge. *Units:* a is pure, E is g/a0, so the match E = c g^2 brings in a0 by hand.

**The large number.** 8 pi^2 = 79 is truly there in the coupling. It cancels as soon as E is matched to N g^2/(8 pi^2), and does not reach the energy, which is zero.

**What carries the row.** The assumption that a denominator in the rate of running is the same thing as a denominator in the relation between two couplings.

Numbers: PART-053.py, PART-053.out.
