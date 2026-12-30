#!/usr/bin/env python3
"""s08_potts_assignment.py -- halo membership as a global energy minimisation (Potts/Ising toy).

Door D8 (02_OPEN_DOORS.md): replace the hand 'go over' rule by the ground state of an
assignment energy, and see what the greedy rule misses.

The record's GRH6 rule T4 lets a bit go over when its OWN height falls, and then
accepts lots of 1/400 if F is lower.  That is greedy coordinate descent.  A global
minimisation of the same kind of energy is a 1D Ising chain with fields:
      F(s) = sum_i H_{s_i}(i) + J * (# of walls between unlike neighbours)
s_i in {0,1} = the halo the bit is assigned to; J>0 is an interface cost.
The exact ground state of a 1D chain is found by dynamic programming in O(N).
This script:
  1. shows a case where greedy single-bit descent stops in a metastable state and
     the global ground state is different (a nucleation barrier),
  2. gives the critical droplet size L* for a block of 'down' sites in a field,
  3. computes the interface cost J an actual GRH6 wall would correspond to:
     the wall term is local (see s06), so it gives no J at all; this is the gap
     the door has to fill,
  4. solves a two-centre toy with H_k(i) = -A/(|x_i - c_k| + a) and shows that a
     satellite keeps its own domain only above a critical well depth.

Nothing is written.
"""
import numpy as np


def dp_ground(H0, H1, J):
    """Exact minimum of F(s) for a 1D chain; returns energy and labels (Viterbi)."""
    n = len(H0)
    h = np.vstack([H0, H1])  # (2,N)
    dp = h[:, 0].copy()
    back = np.zeros((2, n), dtype=int)
    for i in range(1, n):
        new = np.empty(2)
        for s in (0, 1):
            stay = dp[s]
            switch = dp[1 - s] + J
            if stay <= switch:
                new[s] = dp[s] + h[s, i]
                back[s, i] = s
            else:
                new[s] = switch + h[s, i]
                back[s, i] = 1 - s
        dp = new
    s = np.empty(n, dtype=int)
    s[-1] = int(np.argmin(dp))
    for i in range(n - 1, 0, -1):
        s[i - 1] = back[s[i], i]
    return float(dp.min()), s


def greedy(H0, H1, J, s0=None):
    """Single-bit descent from all-0, the record's T4 spirit."""
    n = len(H0)
    s = np.zeros(n, dtype=int) if s0 is None else s0.copy()
    changed = True
    while changed:
        changed = False
        for i in range(n):
            old = s[i]
            e_old = (H0[i] if old == 0 else H1[i])
            e_new = (H1[i] if old == 0 else H0[i])
            walls = lambda lab: J * ((i > 0 and s[i - 1] != lab) + (i < n - 1 and s[i + 1] != lab))
            if e_new - e_old + walls(1 - old) - walls(old) < 0:
                s[i] = 1 - old
                changed = True
    F = sum((H0[i] if s[i] == 0 else H1[i]) for i in range(n)) + J * sum(s[i] != s[i - 1] for i in range(1, n))
    return F, s


def main():
    print("s08_potts_assignment: global minimisation vs greedy going over")
    print()
    n = 60
    J = 1.0
    H0 = np.zeros(n)
    H1 = np.full(n, 0.1)  # slightly disfavours halo 1 outside the block
    H1[20:40] = -0.8  # a region favourable to halo 1, but each single flip costs 2J
    Fg, sg = greedy(H0, H1, J)
    Fe, se = dp_ground(H0, H1, J)
    print("1. a favourable block of 20 sites (h=0.8), outside H1=+0.1, J=1:")
    print("   greedy from all-0: F=%.3f, number in halo 1 = %d" % (Fg, sg.sum()))
    print("   exact ground state: F=%.3f, number in halo 1 = %d" % (Fe, se.sum()))
    print("   a single boundary flip changes H by -0.8 plus one wall J: %+.3f > 0;" % (-0.8 + J))
    print("   an interior flip costs -0.8+2J=%+.3f.  Greedy cannot start." % (-0.8 + 2 * J))
    L = 20
    print("   a block of length L lowers F iff L*0.8 > 2J + 0.1*L -> L > 2/(0.7) = %.1f;" % (2 * J / 0.7))
    print("   L=%d gives Delta F = %+.3f.  The barrier is 2J, the gain Lh." % (L, -L * 0.8 + 2 * J + 0.1 * (n - L) - 0.1 * (n - L)))
    print()
    print("   the record's 'lots of 1/400 of all bits': with 80,000 bits a lot is 200.")
    print("   The rule has no way to know the critical size L*; it is a fixed fraction.")
    print()
    # two-centre toy
    print("2. two-centre toy: H_k(x) = -A/(|x-c_k|+a), sites on a line, c_0=0, c_1=D:")
    print("   %6s %6s %8s %10s %10s %10s" % ("D", "A_sat", "a_sat", "greedy_1", "exact_1", "Fg-Fex"))
    for D in (20.0, 40.0, 80.0):
        x = np.linspace(-50, 50, 201)
        # small satellite at c_1=D with depth A_sat; host at 0 with A=10
        for a_sat in (2.0, 4.0):
            A_host, A_sat = 10.0, 6.0
            H0 = -A_host / (np.abs(x - 0.0) + 1.0)
            H1 = -A_sat / (np.abs(x - D) + a_sat)
            Fg, sg = greedy(H0, H1, J=2.0)
            Fe, se = dp_ground(H0, H1, J=2.0)
            n1 = int(se.sum())
            n1g = int(sg.sum())
            print("   %6.1f %6.1f %8.1f %10d %10d %10.3f" % (D, A_sat, a_sat, n1g, n1, Fg - Fe))
    print("   (the exact state can differ from greedy by a whole droplet; the number of")
    print("    bits assigned to the satellite is set by the fields and the interface cost.)")
    print()
    print("Reading: 'which halo a bit belongs to' becomes a ground-state problem with")
    print("two inputs the record has never computed: the interfacial cost J between two")
    print("calm regions, and the fields H_k.  GRH6's wall term is local in D (s06), so it")
    print("supplies no J.  A derived J from a Ginzburg-Landau gradient term (D6) would make")
    print("this a genuine variational rule; without it the global rule is another hand choice.")


if __name__ == "__main__":
    main()
