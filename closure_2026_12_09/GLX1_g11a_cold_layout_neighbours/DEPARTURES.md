# GLX1 departures from FROZEN_CRITERIA.md (written before RESULT.md)

**D1. K0's bare-law line first missed by 4.6e-7 (my constant, not the record).** The first core run rebuilt EGA1's
BLAWPT with KRR1's rounded Mpc (3.0857e22 m) instead of EGA1's 3.0856775814913673e22 m. Its CENTRAL chi2 was
113.7363789 against EGA1's 113.7364313 (rel 4.6e-7, line 1e-9), so K0 failed. The record line (199.1117588282) was
exact. I fixed the constant to EGA1's and re-ran the whole core once; the first run's log is kept in
`first_run_k0_constant/run_core.txt`. No layout number had been printed when it was stopped (it was still in the
canonical ladder).

**D2. Post-hoc layout C6, information only, never in the word.** The first run's ladder showed that the record's
counted-once fix carries most of the 199: with the neighbours inside r_ta at their full layout (rung D5) the record's
layout scores 118.0, and with them as bare baryon points (the record, D6) 199.1. Read with rule 5 ("A halo is made of
the charge its region brought"), the fix drops the charge that the neighbours' baryons brought into the lens's region.
C6 keeps their baryons as points and puts the charge they brought, X per galaxy baryon, into the lens-centred layout,
i.e. the lens's cold layout x (1 + f_in), f_in = the excess neighbour M_b inside r_ta over the lens's M_b (ISO1's own
inside-r_ta sum with each corner's mass inputs). C6 was not enumerated before the freeze, so it is graded and reported
beside the frozen set and cannot raise any word. It was added before any frozen layout (C1-C5) had been graded.

**D3. MUTATE (ii) "X x 0.5" is the whole cold layout scaled by 0.5.** The junction's constants (C_in, CR_s, t) are
functions of X; scaling X alone would break the junction's continuity. Scaling the layout halves the share at every
radius, which is what the control needs.

**D4. FAVOURABLE corners for C4a / C4b hold their neighbour term fixed.** The criteria grade every layout "in full"
with the record's corners. KRR1's FAVOURABLE corner picks between a1 and a2; for C4a (a2 replaces a1) and C4b (a1 + a2)
that choice is the layout itself, so their FAVOURABLE corner varies only c (none / top) and c_F (0.005 / 0.024).

**D5. G11c's scaled re-read uses B21's radii 0.08-0.31 Mpc.** The criteria say R <= 0.31 Mpc; the grader's points start
at 0.08 Mpc. The ratio is the inverse-variance mean of model(C5x) / model(C0) at those points (CENTRAL inputs, no
neighbour term).
