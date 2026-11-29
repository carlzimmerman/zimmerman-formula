# GCR1 AMENDMENT A2 (POST HOC: written after the first graded execution's diagnostics were read, before any label)

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.

**What was seen first (first graded execution, kept as `runs_first/`).** KA6 as frozen: the |A|/g part passes in every
run (max 4.3e-9 against 1e-6); the u^3 part fails in every run (u^3 = 1.5 to 9.9e4 at the smallest frozen xi,
10^-2.1). The coarse U = -lap(n_s)/(mu^2 rho_d0) reaches 9e-3 to 0.37, mostly on [3 eps, r_M]. I also read: the first
fold's R_min x xi = 5.6e4 to 2.3e6 (canonical runs), the global fold minimum, the ejection checks and step counts. No
label, no S3 or S4-2 number, and no MUTATE number had been computed.

**Frozen consequence, kept as the headline.** FROZEN_CRITERIA section 2 and KA6: every graded run is NO VERDICT
(numerical limit). The frozen labels are therefore NO VERDICT on both footings; RESULT.md leads with that.

**Why the frozen line was the wrong proxy.** u^3 <= 1e-6 (u <= 0.01) was meant to show that the gate does not change the
dust-branch dynamics. What enters the dynamics is the stiffness force with the gate in it, A_S = -(K/mu^2) grad(n/S),
and the total charge gravitates the same whether it sits as dust or as polarization (Poisson with N). Where u < 0.874,
S'' < 0 (the dust branch is self-consistent and coercive) and 1/S <= e^0.668 = 1.95. A coarse point that reaches
u >= 0.874 is not a failure of the integrator: it is a band entry, which S2-3 grades, and after it the dynamics there
are not computed.

**A2 reading (reported beside the frozen label, never replacing it).**
1. KA6 is replaced, per frozen xi, by: on the coarse flow, |A|/g / S_min(u < 0.874) <= 1e-6 with a gradient-of-S
   allowance of x10 (that is, max |A|/g <= 5e-8), and certification of a run ends at the first snapshot (or pre-fold
   check) where u >= 0.874 anywhere on [3 eps, 60 r_M].
2. A row is certified if everything it is read from comes before the end of certification: S2-1 by the coarse flow at
   every fold check before the first fold (stored in a re-execution, item 4); S1-0, S2-2, S3 and S4-2 by the whole run
   to z = 0; S2-3 by the snapshots up to and including the first band entry (the entry itself is the row).
   An uncertified row reads NO VERDICT; a FAIL in any certified row kills that xi (frozen label rule unchanged).
3. Everything else is as frozen (rows, lines, the per-xi / per-z_i / best-xi label rule, MUTATE).
4. Re-execution: the graded runs are executed once more with added diagnostics only: the coarse U and |A|/g maxima at
   every pre-fold check, the minimum of U on [r_M, 10 r_M], and the fold-layer constant c_pol from KA5 (it was left at 0
   in the first execution, so the fold polarization share read 0 there). The dynamics are not touched; shared outputs
   must agree with `runs_first/` (checked and reported).
