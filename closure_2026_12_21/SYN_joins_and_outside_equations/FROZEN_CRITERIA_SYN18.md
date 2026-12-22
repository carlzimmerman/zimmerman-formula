# FROZEN CRITERIA, SYN18: an action for the galaxy law with no outside pull built in

2026-12-22. Committed alone, before any program of this lane is committed and before any measured number is read by it.
Information only. Adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Canonical (a0 = 9.3603e-11) and alt
(1.1312e-10 m/s^2) are never pooled. "Cold dark energy" is a gravitating field, never a particle.

## 1. Why this lane
Form B's rules say a galaxy feels no outside pull in its law (PAPER72, EFR1, EFH1). The static field of form B's action does feel one, and
3,968 real discs rule that field out (SYN15). Taking every outside pull out costs no gate (SYN17). So what is missing is an action that has the
rule in it. The record's earlier no-gos (CFG179, CFG191, CFG230/231, Lean `noEFE_continuousLinear`) say that no law that reads the pull at one
point can do it. They leave laws that are not local open.

## 2. The candidate
Write the pull at each size l separately: g_l = P_l grad(phi), with P_l the filter w(kl) = sqrt(2) (kl)^2 exp(-(kl)^2/2), for which
int dk/k w^2 = 1. Let the law act on each g_l by itself and add the sizes up with dl/l, from L* upward.

- **Form A** (one potential): L = -(1/8 pi G) { |grad phi|^2 - int_{L*} dl/l a0^2 H(|g_l|/a0) } - rho phi, that is
  div{ grad phi - int_{L*} dl/l P_l [(1 - mu_s(|g_l|/a0)) g_l] } = 4 pi G rho.
- **Form Q** (two potentials, two linear steps): lap phi = 4 pi G rho + div int_{L*} dl/l P_l [(nu_s(|g_l|/a0) - 1) g_l], g_l = P_l g_N.

mu_s and nu_s are not free: each is fixed by asking for g^2/(a0 + g) = g_N around a point mass, for L* = 0. The one length is L*, where form B already
has one: sizes below L* carry no law. There is no new number. **The shape of the filter is a choice** (a free function in principle); the one
above is the simplest smooth filter that kills a uniform pull and a uniform tide. A second one, w ~ (kl)^4 exp(-(kl)^2/2), is run as information.

**Seen before this freeze** (scratch, no data): mu_s and nu_s exist to 1e-4; x mu_s(x) rises at every x; ideal exponential discs in form Q
differ from the round relation by -0.05 to -0.02 dex in speed at 1 length, -0.02 to -0.01 at 2, and +0.01 to +0.017 at 5 to 8. No published
action of this kind was found (three searches; Milgrom arXiv:2305.01589 read in full: it names no theory without an outside pull). The body of
the 2026 white paper arXiv:2612.15663 could not be read. So: "not found", never "new".

## 3. Rows
**R1 Point mass.** Both forms return the law within 0.2 per cent of the extra pull for g_N/a0 from 1e-4 to 1e4, and x mu_s(x) rises everywhere
(form A strictly convex, so one solution and no static instability). PASS / FAIL.

**R2 No outside pull.** A point-like body m (softened) near a host M at distance D, with the host's Newtonian pull 0.1, 1 and 10 times the body's
own at r. PASS if the direction-averaged extra pull at r changes by at most 1 per cent for D >= 10 r in form Q while the same program's one-point law
(QUMOND) changes by more than 10 per cent in at least one case. The largest single-direction change is printed beside it.

**R3 A body falls as it should.** Force on a compact body m from a host M in form Q, for m/M = 1, 0.1, 0.01.
(a) At low pulls (g/a0 <= 1e-3) within 2 per cent of the two-body formula (2/3) sqrt(G a0) [(M+m)^1.5 - M^1.5 - m^1.5]/D.
(b) For m/M = 0.01 within 2 per cent of the test-body fall m g_law(M, D) at g_N/a0 = 0.01, 1 and 10, (a small correction from m itself is allowed for by (a)).
(c) Force on m plus force on M is zero within 1e-3 of either. PASS needs all three.

**R4 Real discs, gate G10a.** The record's exact grader (PD1's `sparc()`, FCG1's known answer), with the disc correction of the present field
replaced by form Q's. First the grader must return its stored rms. PASS on a footing: rms <= 0.0660 dex and the massive tail (Vflat >= 250) within
its own line. FAIL otherwise.
**R4b (does not vote):** the likelihood of SHO39 on its sets A and B together (both already opened by the record; nothing here is tuned on them):
-2 ln L of form Q against the round relation and against the action's own disc field, "clean" and "all". Words: BETTER THAN THE ACTION'S FIELD /
LEVEL (within 9) / WORSE, and the same against the round relation.
**R4c form A against form Q** on ideal exponential discs, y0 = 0.1, 1, 10: the difference in ln V beyond half a disc length. If it passes 0.03 dex
anywhere, R4 is repeated with the difference added.

**R5 The vertical pull.** K_z at the Sun, 1.1 kpc up, on RKZ2's four halo-free census rows, against 66.4 +- 2.2 (RKZ2's published value and
its distance rule). EXCLUDED if the nearest row is more than 3 errors away; else NOT EXCLUDED. The present exact field: 2.02 / 3.91 errors.

**R6 Star clusters.** D10's likelihood with the round isolated solution of form A and of form Q with the size cut at L*. Least L* (95 per cent)
in the new meaning of L*. PASS if at most 90 pc (SYN17's line), and then **R7**.

**R7 Dwarfs.** RB2's classes with the same solution at that least L*. PASS if no class word is worse than in SYN17's table at its own least L*.

**R8 The Sun's planets.** With the least L*: the stretch at the Sun from the Sun's own law and the Galaxy <= 5.2e-27 s^-2, and the extra steady pull
between Sun and Saturn <= the record's Saturn limit. PASS / FAIL.

**R9 Straight discs.** Follows from R2: SYN15's discs feel only Newton's tides. Not a separate vote; the size of the leftover bend from a halo's own
tide in form A is printed for a typical host.

**Theory notes, not votes:** (T1) why no local law with second-order equations can do it (hand proof, checked by computer algebra); (T2) the
relativistic form: the same filter on the clock's slices, in form B's action in place of W(P) and of the stiffness; its weak field, what the lensing
is, and what is NOT shown (time-dependent health, moving bodies, rules 5 and 6, growth of structure).

## 4. Words
- **ACTION FOUND (AT REST), on a footing:** R1, R2, R3, R4, R6, R7, R8 all PASS and R5 is NOT EXCLUDED.
- **ACTION FOUND (AT REST), FAILS A ROW:** R1, R2, R3 pass and at least one of R4 to R8 fails; the row is named in the word.
- **NO ACTION:** R1, R2 or R3 fails.
"At rest" is part of the word: nothing here shows the theory complete, and it does not touch the four failed gates (G0b, G2, G10c, G11a).
FRAGILE is added if a passing row passes by less than 10 per cent of its line, or the second filter changes the row's word.

## 5. Checks
- A second program, written blind from section 2 alone by another agent, repeats R1, R2, R3 and the ideal discs of R4c for form Q (line: 3 per
  cent of the extra pull), and R1 for form A.
- A MUTATE run, in which the host's pull at the body is added back to every g_l (what a filter that lets a uniform pull through would do),
  must fail R2.
- Grids twice as fine: extra pull moves by less than 1 per cent.
- Programs are committed before R4 to R7 are run on real data. Departures are written down with dates.
