# GLR1 amendments

## A1 (written before any GLR1 script or number; not post hoc)

The frozen PI table interpolates log10 Qbar and clips points outside the table to its edge. Below the table (log10 c0 y < -3)
that clip is wrong in kind: in the deep limit Qbar scales with sqrt(c0 y), so a clipped Qbar would be too large. Change:
the table stores and interpolates **log10 (Qbar / Q_NR)**, with Q_NR = the law phantom of the settled baryons inside R12
(the pre-loss charge there); P is then built from Qbar = ratio x Q_NR at the draw's own c0 y. Outside the table the ratio
(not Qbar) is held at the edge value, and the count of such draws is printed. Added known answer **KA-T2**: direct runs at
log10 c0 y = -3.0, -3.5, -4.0 (f = 0.1 and 0.01) give log10 (Qbar / Q_NR) within 0.01 dex of each other (deep-limit
self-similarity), else the clipped draws are flagged in RESULT. Also stated: "g(R12)" in T = 40 sqrt(R12 / g(R12)) is the
total field at R12 at t = 0 just after the loss (kept baryons + the standing charge).

## A2 (POST HOC: written after probe runs of the shell code; no table, gate or Part B number had been seen)

Probe numbers seen before this amendment: one impulsive ratio Qbar / Q_NR = 0.075 (log c0 y -3, f 0.1), the step counts,
and the energy drifts of a few KA-S2 cells. What failed: the frozen "exact discrete push" A_i = r_i^2 [w(s_out) - w(s_in)]/dQ_i
cannot be placed in equilibrium once a shell's own charge dQ_i / r_i^2 exceeds the gap 1 - s (Newtonian centres, y_loc >~ 10,
where the law has s -> 1 - 1/y): s_out would pass 1 (the set-up stopped with "equilibrium not bracketed" at log c0 y >= 0).
Change: the push is the continuum A = s_mid / (1 - s_mid), s_mid = (Q_below + dQ_i / 2) / r_i^2 (D2's A at the shell's
midpoint charge); the clip is s_mid <= 0.999999 (0.999 would cap the push below the law's own Newtonian-centre balance and
break KA-S1). The energy of D3 (with E_W integrated exactly between shells) is then conserved to O(dQ^2), not exactly;
KA-S2 keeps its frozen line.

## A3 (POST HOC: diagnostics added after the probes; reported, never a word)

The probes showed energy conserved to ~1e-6 until the first moment some shell's s reaches the clip, and violated after it.
The clip is ACT2's solvability edge (C4: the held constraint is solvable iff s < 1). It is reached only after shells cross,
when charge from outside falls inward (a shell whose enclosed charge drops loses its push: in the deep regime the net
self-push is ~ s^2 while baryon gravity is unchanged). Shell crossing is a caustic of the clock flow, past which ACT2 fixes
nothing (its equal-weight sharing of one P is a stated choice; CPF1: the clock past the fold). Added, reported per cell:
time of the first shell crossing / Tdyn, the charge inside R12 at that time / Q_PF, time of the first clip / Tdyn, and the
energy drift before the first clip. Added to the derivation (reported): the single-shell unbinding threshold under
instantaneous loss at fixed enclosed charge (sympy): the shell at rest at r_eq is unbound iff f < f_crit(X),
f_crit = sqrt(X (1 + X)) sqrt(X) atanh(1/sqrt(1 + X)) - X (point-mass baryons), with limits 0 (X -> 0) and 1/3 (X -> oo).

## A4 (POST HOC: the first full run printed KA-S1 FAIL; no table or gate number had been seen)

KA-S1 at f = 1 kept every shell at its place to 1e-14 but read Qbar / Q_NR - 1 = -0.029 to -0.037: the charge inside R12
was counted shell by shell (a shell is all in or all out), a counting granularity of the 300-shell grid, not a dynamics
error. Change: the charge inside R12 is read by log-log interpolation of the cumulative charge at the shell centres
(Q_below + dQ/2, the charge each shell balances against in equilibrium). KA-S1's Qbar line is relaxed from 1e-6 to 1e-3
(post hoc); the position line stays 1e-6. The frozen 1e-6 verdict on Qbar is printed beside it.

## A5 (POST HOC, lead, 2026-11-22, after the lead re-run; no word changes) -- two RESULT.md statements corrected
- RESULT.md section 3 says energy is conserved "to 1e-7 to 1e-4" before the first clip. glr1_shells.out lines 7-14 give
  6.3e-8 to 5.7e-3 over the eight KA-S2 cells (5.7e-3 at log c0y +4, f 0.01). The correct range is 6.3e-8 to 5.7e-3.
- RESULT.md section 3 says "s reaches 1 only after shells cross". In the log c0y +4, f 0.01 cell the first clip comes at
  0.523 Tdyn and the first crossing at 0.526 Tdyn (line 14), so in that cell the clip comes first by 0.003 Tdyn. The
  other clipped cells cross first. The fast edge stays NOT DERIVABLE past that point either way; KA-S2 already FAILS.
- Neither statement is quoted in the v1.1 note (deposit_v1_1). RESULT.md is left as written; this amendment governs.
