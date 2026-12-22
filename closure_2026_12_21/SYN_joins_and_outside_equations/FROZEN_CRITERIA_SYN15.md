# SYN15 frozen criteria: does the law by itself, with no cold halo, bend real discs through outside pulls?

2026-12-22. Committed alone, before any bend forecast of this lane existed. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) graded separately, never pooled. Cold dark energy, never a particle. No download: SYN14's files on disk.

## 1. The question

SYN14 tested laws that pull stars and leave a normal cold halo behind. Its page says that every law that pulls both alike, form B included, and a law with little or no cold halo forecast no bend. **That sentence was not derived.** In a nonlinear law an outside pull does not reach a disc evenly. In the field equation
div[mu(|g|/a0) g] = -4 pi G rho_b, mu = x/(1+x) (AQUAL type: form B's static limit, `closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md` line 206), the outer rings feel less of it than the centre. The disc falls as one body, so its rim lags and the disc curves **away** from its neighbours. Banik et al.
2020 (arXiv:2011.12293, M33) name this and propose the test on edge-on discs; two searches found no such test done. Here it is done on SYN14's 3,968 discs.

**Seen before this freeze:** SYN14's fits: along ITS forecast (rim toward the neighbours, bend sized by a halo) the discs give A = 0 within 0.007 to 0.036. The new forecast points along the same line, so its fit will very likely be near 0 too. **What is open is its size: does the test have power?** Also seen: a scoping run without data (round mass, weak outside pull):
the pull 5 disc lengths out is 0.70 to 0.87 of the pull at 1 length. SYN12's solver for the other form of the law (extra pull = curl-free part of W(g_N) g_N, QUMOND type) gives an even push within 1 per cent at an outside field of 1e-4 a0, so there little power is expected. **Not seen:** any ring stiffness of the AQUAL type, any w1 forecast without a halo.

## 2. The forecast

1. **Outside pull on each disc:** SYN14's, unchanged (`fc_far.npz`: no limit on the reach; `fc_main.npz`: NWT26's reach, n 8 and 10), 24 draws each. Newton's part of the pull is left out (it is about 1 per cent; kind to the theory).
2. **Ring model without a halo.** Exponential disc, thickness sech^2 with scale h. The isolated field is solved in full; the answer to a small outside pull and to lifted rings is the linear one about it. Push on ring i, stiffness S_ij on SYN12's twelve ring functions. Condition: every ring has the same acceleration as the whole disc. Heights to w1
   by SYN14's edge-on projection, matched filter and seeing loss for each disc. w1 per unit pull is a function of q = G M_b/(a0 R_d^2) only, times size and footing scale.
3. **Graded cases:** h = 0.1, 0.2, 0.3 R_d. No cold halo. Printed without a word: 0.08 of the disc paper's halo added.
4. **Taken out and counted:** discs whose median outside pull exceeds 0.2 of the law's own pull at 3 R_d (there the linear answer is not safe).
5. **Two forms:** AQUAL type (the main one) and QUMOND type (SYN12's operators, outside field as strong as each disc's own, not a fixed 1e-4).

## 3. The fit

SYN14's program, unchanged: w1 = A x forecast + b + noise; error of A the larger of likelihood and 1,000 sign flips. The theory says A = 1. As in SYN14 it is given 0.55 (a factor 1.8 for the masses, distances and pulls).
**Before the real fit:** mocks on sign-flipped data with A = 0 and A = 1 put in must come back within their error, and the stated error must hold within 20 per cent.

## 4. Words, per form and footing, in the kindest graded case

Two words: **no reach limit** (what form B's static equation says) and **reach of NWT26** (kinder of the two is not allowed: both n 8 and n 10 must hold).

- **NO POWER**: 0.55/error below 3 in the kindest case.
- **RULED OUT BY THE DISCS**: (0.55 - A)/error at least 5.
- **STRAINED**: 3 to 5.
- **SEEN**: A/error at least 5 and A from 0.55 to 1.8. Not to be believed before the i band, discs without a close neighbour on the sky, and the blind repeat agree.
- **NOT DECIDED**: anything else.

## 5. Controls

1. A round mass in the disc solver returns the one-dimensional answer within 2 per cent. 2. mu = 1 returns SYN12's Newtonian stiffness within 5 per cent and an even push within 1 per cent. 3. A rigid shift costs nothing (3 per cent of the stiffness scale); stiffness symmetric within 5 per cent.
4. The full nonlinear solution with a finite outside pull (0.02 a0) returns the linear ring pushes within 5 per cent of their spread, and the mean push equals the outside pull within 3 per cent (this theorem fixes the scale). 5. Finer grid: w1 within 5 per cent. 6. Forecast turned by 90 degrees and forecasts given to the wrong disc: no signal.
7. MUTATE: signal A = 1 added; the word must change, exit 1. 8. A second program by someone who has not read this one repeats w1 per unit pull (line: 15 per cent at q 0.3, 1, 3, 10) before any word is reported.
i band, top 1 per cent of forecasts out, lone discs, groups, no close neighbour: printed beside the word.

## 6. What each outcome means (written now)

- **RULED OUT, no limit:** with nothing but the law in a galaxy, outside pulls do not act on it the way an AQUAL-type equation without a reach limit says. That is the way form B's rows grade a body held at rest in its host. It does not reach form B's falling reading: inside the part of the held charge that falls with the galaxy the field is the isolated one
  (`../MBF_moving_body_form_b/MBF4_hosted_analytic/RESULT.md`, CF2), so no bend; MBF found that this part shrinks with time. It does not touch laws in which outside pulls do not enter.
- **RULED OUT with the reach too:** the escape SYN14 left open, a law with little or no cold halo in galaxies, then needs a law of another form than AQUAL.
- **SEEN:** direct evidence for the outside-field effect. Would need all repeats and Carl's reading before anyone says so.
- **NO POWER:** SYN14's page still needs its sentence corrected, with the size of the bend.
- In every case the page of SYN14 gets a dated correction of that sentence.

Expected, written now: AQUAL type, no limit: RULED OUT 0.7, STRAINED 0.1, NOT DECIDED or NO POWER 0.17, SEEN 0.03. With the reach: RULED OUT 0.5, STRAINED 0.15, NOT DECIDED or NO POWER 0.33, SEEN 0.02. QUMOND type: NO POWER 0.85.

Termination line: SYN15; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
