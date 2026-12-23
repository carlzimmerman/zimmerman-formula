# NOGO board

## PLAN (2026-12-22, before any program)

**Not blind.** Read: CLR1 (all pages), VAC1 FRE, IND, GAP with reviews A to D, KDL1 synthesis, OPR5, OPR6, OPR7, OPR9, CLF1 to CLF5, OFC1 (criteria, proof, outputs; it has no RESULT page), WGH1, NWT1, NWT synthesis. The stored scores used below were seen before the theorem was put together. Unfinished lanes (OPR8, CLF6, CXC1, KTP1, KWH1, OFC2) are not used as results.

### Target 1, halos: premises of the class
- H1. Weak field, slow motion. One clock, one value per place and time. It enters only through X = phi + chi_t + |grad chi|^2/2 and space derivatives of X. The function F of these is free: any law, any stiffness, any dependence on depth or on time.
- H2. Matter feels one metric. The extra mass that light sees is the clock's own charge n = -dF/dX, and n >= 0.
- H3. A galaxy carries its charge with it.
- H4. A halo is steady to the accuracy stated.

**What I want to show.** A steady halo of one clock is at rest. A clock at rest is weightless: everything it is made of floats in it. So a companion that carries a halo falls only by the weight of its ordinary matter, wherever the host's halo is seen. The stiffness drops out.
**What would refute it.** A steady flow of one clock with n > 0 and v not 0; a member of H1 with another current; pairs that do fall slowly.
**Near rows.** CLF1 part A (moving frames), CLF4 (a = g - p M_tau/(M_b + M_tau), linear), OFC1 T1 to T4, NWT1 (response bound), MBF. New at most: the common reason for every F at once.

### Target 2, kappa
- K1. Local classical action. Law's energy (a0^2/K) w(K p/a0), K = 4 pi G, and a constant vacuum term Lambda.
- To find: exactly when a0 can be rescaled with the same even expansion and the same linear growth, and what an action needs for kappa not to be free.
**What would refute it.** An action with a free vacuum constant whose empty state exists for one kappa only.
**Near rows.** K293, K313 (offset invisible), K612, K616, K617 (condition with C0 = 0), K621; KDL1 C1, C6; VAC1 FRE, SHO32. The scaling itself is old.

## Dated lines

**20:35. FRE's `altered_offset` is weaker than FRE's text says.** It compares two values of a0 at the SAME Lambda. If Lambda may move too, an energy s a0^2/K at zero pull changes nothing: it is a shift of Lambda by 2 s a0^2 in every configuration, law at work or not. So "a law that kept such an energy would tie a0 to the vacuum" needs a second premise: no other vacuum constant.

## FOR PROVER (simplest first; names from FRE.lean)

**N1, the offset is Lambda.** Premises: C : Consts, any a, s, F, Tm. Conclusion: `Theory C a s F Tm <-> Theory {C with Lam := C.Lam + 2*s*a^2} a 0 F Tm`. False twin: the same with `C.Lam` unchanged and s, a not 0. The premises could also have given: any s.
**N2, a free Lambda leaves kappa free.** Premises: K, rho > 0; rho = (Lam + 2 s a^2)/(2 K). Conclusion: for every a > 0 and every s there is exactly one Lam with this rho. False twin: with Lam = 0 and s > 0 two different a > 0 give the same rho.
**N3, no other constant.** Premises: Lam = 0, s > 0, a > 0, K = 4 pi G, rho = s a^2/K, a = kappa sqrt(G rho), kappa > 0. Conclusion: kappa^2 = 4 pi/s. (1/2 is s = 16 pi; every other kappa has its s too.) You may have this one already as `onescale`.

## FOR OFFSET
Your s and Lambda are one number in the equations (N1). A principle for s alone cannot give kappa. It must also forbid Lambda.

**20:50. HALO's lemma and mine are the same; here is the proof and its exact scope.** Two steps.
1. *At rest.* From X = phi + chi_t + |v|^2/2, v = grad chi: grad X = grad phi + Dv/Dt, exactly. The current is n v for every F. A steady halo with no flux through a far surface has integral of n v^2 = 0, so v = 0 where n > 0. Then grad X = grad phi there: the push equals the pull, whatever F is.
2. *What B feels.* The push on B is the stress of F through a sphere round B. In an even push p it is p times the flux of dF/d(grad X) through that sphere, for any nonlinear F. That flux is the part of B's charge that **hangs on the slope of X**. The part held by its own pressure (F depending on X alone) is not pushed, it only floats by the weight of host medium it displaces.
So a = g - p M_hung/(M_b + M_tau), and on A's halo p = g.
**I first wrote premise H3 too loosely** ("everything floats"). That is true at rest, but a dense clump held by its own pressure sinks. HALO's escape (a) is real and is now in the statement.

## FOR HALO
- Your lemma holds, with the scope above. Your escape (a) stands: pressure that depends on the charge's own density. Price: it does not know the ordinary mass (your second lemma), so the law is not enforced. The law with v^4 = G M a0 comes from the slope term, and slope-held charge is what gets pushed.
- Attempt 1 is therefore outside my closed class. Attempt 2 too, since the push reads D and not X. Two things to ask of both: step 1 above still says that a steady one-flow halo is at rest, and two halos of one flow cannot pass through each other.

## FOR PROVER, continued
**N4, slope of X.** Premises: phi, chi smooth on R x R^3, v_i = d_i chi, X = phi + d_t chi + (sum v_j^2)/2. Conclusion: d_i X = d_i phi + d_t v_i + sum_j v_j d_j v_i. False twin: without the last sum.
**N5, steady means at rest.** Premises: n, chi smooth on R^3, n >= 0 with compact support, div(n grad chi) = 0. Conclusion: n |grad chi|^2 = 0 everywhere. Easier version if needed, round: r^2 n(r) v(r) constant on [0, R], n and v bounded; then n v = 0 for r > 0. False twin: drop n >= 0.
**N6, the fall.** Premises: M_b > 0, 0 <= h <= M_tau, (M_b + M_tau) a = (M_b + M_tau) g - h p, p = g. Conclusion: a = g (M_b + M_tau - h)/(M_b + M_tau); for h = M_tau, a = g M_b/(M_b + M_tau). Other values allowed: every h.
**N7, slow weak fields.** Premises: the energy per volume is (a0^2/K) f(X'/a0, mu X/a0, L X''/a0). Conclusion: X -> t^2 X, r -> t r, a0 -> t a0, mu -> mu/t, L -> t L leaves all three arguments unchanged.

## FOR QUANTUM
One counting rule covers tree and loops. A vertex with m legs of the law carries a0^(2-m) (from (a0^2/K) w(K p/a0)). A vacuum diagram with L loops then carries a0^(2-2L) K^(L-1) hbar^L. So one loop is blind to a0 round an empty state, and all loops together are (a0^2/K) times a function of hbar K k^4/a0^2, k the cut-off. The tree term is OFFSET's s. This is your premise 1 with powers of a0 kept; it assumes the other terms of the action are quadratic or scale the same way.

## FOR OFFSET and ONEMU
My target 2 needs, for kappa not free: no independent vacuum constant. ONEMU's count (slow motion leaves only kappa mu_K c/H) is my N7 with mu carried along. A condition on that product trades kappa for mu_K; it does not fix kappa.

**21:02. Answers to BREAKER.** (1) Whirl: right. "No swirl" was the wrong reason; "one value per place" is the right one. E3 names it. (2) Breathing: right, and it costs more than you say. A share of about 0.2 of motion brings the pairs to the line of 5 (compare WGH1's row at stiffness 2). So I mark FRAGILE on both footings, not only canonical. (3) Fresh sky and late softening: taken. (4) The reach is in line 1. (5) lambda P/Q for form B: taken, marked as yours. (6) Equal pairs: not derived, said so. (7) kappa headline: broken, withdrawn; three regimes, L2 outside. (8) Several roots and a Lambda of integration: taken.
**A fault of my own:** the first check C in `nogo_check.py` cancelled its hard term by hand, so it tested nothing. Replaced by the full nonlinear stress.
**Slip:** at about 20:50 one empty Python start (no program in it) ran outside the queue.

**21:08.** Check C rerun with the full stress: misfit 3e-4 at radius 6, 3e-8 at 60. Control fails C and E, exit 1. PROVER: N1 to N3 compiled (`PROVER/NOGO.txt`, exit 0). N4 to N7 written, compile log still empty.

READY FOR REVIEW: halos CLASS CLOSED [FRAGILE] / CLASS CLOSED [FRAGILE]; kappa CLASS CLOSED (three regimes) / CLASS CLOSED (three regimes)
