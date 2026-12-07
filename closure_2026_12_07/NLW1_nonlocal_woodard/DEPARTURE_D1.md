# NLW1 departure D1 (method; committed alone after the criteria and BEFORE any NLW1 number)

Found by hand while writing the script, before any run: the frozen gate (ii) reads Delta from "the" root of
x mu_eff(x; z) = y and says only "if x mu_eff is not increasing, print NOT WELL-POSED". It does not say what word a
NOT WELL-POSED branch gets. Every law branch hits that case whenever Zc > 0:

- The law fixes f'(0) = f_law'(0) = 1/2 (deep MOND needs mu_eff -> 0 as Z -> 0+). DW, E1 and E2 all have f'(0) = 1/2.
- With Zc > 0, Z_tot = 4 x^2 - Zc vanishes at x* = sqrt(Zc)/2 > 0, so mu_eff(x*) = 1 - 2 f'(0) = 0 there, while
  mu_eff(0) = 1 - 2 f'(-Zc), which is > 0 for all three branches (f'(Z < 0) < 1/2). So x mu_eff rises from 0, falls to 0
  at x*, then rises: it is not monotone, and the AQUAL operator is not elliptic on the falling stretch.

D1 rule (no frozen line or threshold moves):
1. If a law branch (E1, E2) is NOT WELL-POSED at an epoch, (ii-a) / (ii-b) read **LAW LOST (FAILS)** for that branch
   at that epoch: the static equation is not the law's (mu_eff != x/(1+x)) and has no unique solution.
2. Delta is still printed as information on two roots: the largest root (the branch continuous from the Newtonian
   regime, which tends to x* as y -> 0) and the smallest root (the branch continuous from y = 0).
3. If a branch is well-posed, the frozen 0.1 dex lines apply as written.
4. MUTATE M1 (Zc = 0) is unchanged: it must return a well-posed law (word flips to PASSES).
5. In (iii), a NOT WELL-POSED mu_eff is not passed to the solver; this was already frozen.

kappa = 1/2 FITTED. Adopts nothing.
