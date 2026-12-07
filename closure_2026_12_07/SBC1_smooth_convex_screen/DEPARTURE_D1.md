# SBC1 departure D1 (method; committed alone before the graded run, no word printed)

**What happened.** Building item 5a's radial BVP (`sbc1.py`, `sun_bvp`), scipy's `solve_bvp` on the frozen domain
0.05 AU to 1e4 pc stops at its mesh cap ("maximum number of mesh nodes exceeded", status 1) for the candidate on b2 and
for RTS1's blend (control K3) on b1. The nodes pile up beyond the screen (r >~ 10 pc), where the linearised system has
modes of length L_eff(r) << r: a stiff boundary layer, not the region the items read.

**Seen before writing this (development runs, canonical only; disclosed):** the run outputs for RTS1's blend on b1 and
for the candidate on b2 at r_out = 100, 1e3 and 1e4 pc, printed as Y0 = p L*^2/(G Msun) and Y1 = w r/(G Msun) at
1.524 AU, 9.537 AU, 1e4 AU and 2e5 AU. b2 read 0.999994 / 0.99246 / 70.15 / 744.4 (Y0) and 0.999998 / 0.99999 /
0.989 / 0.785 (Y1) at every r_out; the blend read 1.000000 at 1.524 and 9.537 AU at r_out 1e3 and 1e4 pc. No Q2, no
r*, no SPARC number, no 1b or item 2 output and no word has been computed.

**The change.** A status-1 solution is accepted for a graded quantity iff that quantity agrees between r_out = 1e3 pc
and r_out = 1e4 pc (max_nodes 1.5e6 each) within 1e-3 relative: w r/(GM) at 1 and 10 AU, p at Mars and Saturn,
L_eff at Saturn and r* (5c, b2), and K3's / K4's read-outs. The word uses the r_out = 1e4 pc value. A quantity that
fails the rule reads NOT EVALUABLE (BOUNDARY), and so does the item word that needs it. K3's "converged" clause is
replaced by the same rule. Nothing else moves: no line, no threshold, no word definition, no domain point read.

kappa = 1/2 FITTED. Adopts nothing.
