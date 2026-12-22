# Starting in the co-falling state (part A, phase 1): the lead's synthesis

Contract: `FROZEN_CRITERIA_START_AND_ISOLATED_ADDENDUM.md` part A (A1 to A4), its agreement lines and section L. Lanes:
MBF9 (open; `MBF9_cofalling_start/`, commits 6a2bad4f08 CANDIDATES alone, 5b86c288b6 programs and run records,
68660896db RESULT_PHASE1.md) and MBF10 (blind; `MBF10_cofalling_blind/`, commits ffb2099755 CANDIDATES alone,
057309d1fb programs and outputs, f16ac03eb0 RESULT_PHASE1.md). The layer check MBF15 (`MBF15_layer_jump/`) is compared
with part A here, as its own addendum allows only after both lanes report.

Standing conditions. Information only, for mu_K = 0. P9 is not evaluated. No gate word moves, and the hosted rows keep
their static grading. kappa = 1/2, 5.41 and L* are FITTED. The footings (canonical a0 = 9.3603e-11, alt 1.1312e-10
m/s^2) are never pooled. The charge is cold dark energy, never a particle. Nothing here says the data favour the
framework. Phase 2 (circular orbits) is not in this file.

## 0. The answer

**Part A word: NOT EVALUABLE, in both lanes, on both readings and both footings.** What is missing, in one line each:
- the wide binary has no co-falling start to run (section 2);
- for Pal 4 the blind lane's exact-law record ends at 0.7 to 0.9 of its own plunge time, when the negative half of the
  layer clumps, so no run reaches 10 t_f in the exact law there; the open lane's runs do reach 10 t_f, but past that
  point they rest on a grid that has no check for the clump (section 3);
- the SS reading and parts of the alt footing were not run in the open lane (MBF9 section 6).

**What both lanes support, and what it means.**
1. **The wide binary's co-falling state does not exist.** MBF10 shows it analytically: A2's layer would need the hold
   flux just outside to reach -1.31 a0 and +2.62 a0 at the two poles (canonical), and the law's hold flux is bounded
   by a0. MBF9 finds it numerically: there is no hold solution at t = 0 at either R, on either footing, on the coarser
   grid, with the smaller core, or with the layer scaled down to 0. The pole values are exactly MBF15's sourcing
   formula a0 x_e (1 - 3 cos theta)/(1 + x_e) at cos theta = +1 and -1. So the plunge's answer for the wide binary
   (S-REL: 0.13 to 0.24 of the static extra pull kept at 10 kAU) is not escaped by starting elsewhere: the start the
   escape needs is not a state of the law.
2. **Pal 4's co-falling state can be built and does not last.** Its edge loses its charge first: the share at R falls
   below one half within 15 to 20 Myr (MBF10 / MBF9). Inside r_h the share stays at 0.98 to 1.00 while both lanes
   have an exact-law record, and the two lanes agree there within the frozen lines (section 1). Neither lane shows
   COFALLING-PERSISTS; it is excluded on the record (f_rel(R) < 0.9 within 4 to 7 T, 4 to 9 Myr, in MBF10 and about 7 Myr in MBF9).
3. **No start that ran keeps f_EFE >= 0.5 where release from rest strips.** Slow release strips. Formation in free fall
   gathers nothing, except the open lane's wide-binary cloud that already carried its held charge (0.110 at 10 kAU,
   canonical, less than half of what release from rest keeps). A small displacement grows (UNSTABLE) in both lanes.
4. **So there is no gamma_pred (A4) and no sealed DR5 number.** None of the hosted words changes: wide binaries
   (H5a) stay as graded, clusters DOES-NOT-ORDER (H5c), dwarfs WORSE (H5d), L* REDUNDANT (SS) / CONTRADICTED (MS)
   (H5e). This does not say form B keeps or loses the law in motion; it says the co-falling start offers no way out of
   the hosted result for the systems that ran.

## 1. Checks and the agreement lines

**The lead's checks.** Every commit of both lanes touches only its own folder. Rerunning `mbf9_aggregate.py` and
`mbf9_aggregate.py mutate` gives outputs identical to the committed ones; rerunning `mbf10_tables.py` gives its committed
output. Both mutants (the +grad Xi force on the charge dropped) fail the held-at-rest check, as required.

**Controls.** S-REL reproduces each lane's reference with the same word. MBF9 against MBF5: 0.2373 / 0.2021 at 10 kAU
(MBF5 0.237 / 0.202) and 0.000 for the clusters. MBF10 against MBF6, compared by the lead: the largest difference in
the eight cells is 0.038 (wide binary, SS-HJ, canonical), inside the 0.05 line.

**The plunge time is defined differently in the two lanes.** The addendum says "plunge t_f" without one formula. MBF9
takes the larger of 2.3 sqrt(2 r / g_ext) and MBF5's measured time (Pal 4: 25.1 Myr canonical, 23.4 Myr alt); MBF10
takes the time its own S-REL run takes to fall below one half at r_h (48.6 and 45.9 Myr). The lead therefore compares
the two at the same physical time, not the same fraction of t_f.

**The frozen points** (wide binary at 10 kAU and Pal 4 at r_h; S-COF and S-REL; lines: 0.05 in f_rel and f_EFE, 15 per
cent in r_e*, the same word):

| point | reading, footing | MBF9 | MBF10 | lines |
|---|---|---|---|---|
| WB 10 kAU, S-REL | MS canonical | 0.2373 STRIPPED | 0.1997 STRIPPED | within (0.038); same word |
| WB 10 kAU, S-REL | MS alt | 0.2021 STRIPPED | 0.1987 STRIPPED | within (0.003); same word |
| WB 10 kAU, S-REL | SS | not run | 0.128 / 0.129 STRIPPED | no comparison |
| Pal 4 r_h, S-REL | MS both, SS canonical | -0.0001 STRIPPED | -0.0019 / -0.0020 STRIPPED | within; same word |
| WB 10 kAU, S-COF | all | not constructed (no hold solution) | not a state (flux bound) | same finding; no word |
| Pal 4 r_h, S-COF at r_t,law | MS canonical | to 35.1 Myr: f_EFE within 0.038, f_rel within 0.016 | (exact-law record ends at 37.8 Myr) | within on the shared stretch |
| Pal 4 r_h, S-COF at r_t,law | MS alt | to 31.0 Myr: 0.030 and 0.016 | (ends at 33.5 Myr) | within on the shared stretch |
| Pal 4 r_h, S-COF at r_t,law | SS canonical | within 0.049 to 37.8 Myr; 0.22 / 0.19 at 40.5 Myr | (ends at 43.2 Myr) | outside at MBF10's last exact-law point |
| Pal 4 r_h, S-COF at r_t,law | word | COFALLING-UNSTABLE | none (record ends) | different: NOT EVALUABLE |
| Pal 4 r_h, S-COF at r_t | MS canonical | within to about 8 Myr; 0.18 / 0.19 at 13.5 Myr | (ends at 14.9 Myr) | outside |

Where the lanes part:
- **At r_t (the second R)** the two constructions differ at the start: D holds 1.74 M_b in MBF9 and 2.08 M_b in MBF10,
  and at this R the layer sits at r_h itself, where the share is measured. The pair is NOT EVALUABLE.
- **At r_t,law** the open lane's word rests on the part of its run that comes after the blind lane's clump (section 3).
  The word is never averaged, so the pair is NOT EVALUABLE.
- **Information, not a frozen point:** the edge (R) erodes faster in MBF10 (below one half at about 15 Myr against
  20 Myr). R differs by 3 per cent (50.5 against 52.1 pc), D's charge by 5 per cent (9.54 against 10.04 M_b), and
  the layer is spread over two cells in MBF9.

## 2. The wide binary

| | MBF9 (open) | MBF10 (blind) | MBF15 (lead's layer check) |
|---|---|---|---|
| method | Newton solve of the hold equation for A2's state, continuation in the field | the flux jump the layer needs, against the law's bound | the jump identity and the sourcing bound, with Lean |
| result | no solution at t = 0 for any R, grid, core or layer scale tried; along the continuation the surface gradient grows 7.7 -> 673 and the solve is lost at x_e 1.1 to 1.65 (the wide binary sits at 1.57 alt, 1.90 canonical) | jump 3 mu_e a0 cos theta (1.97 / 1.83 a0 at the poles); outside flux -1.31 / +2.62 a0 (canonical) against the bound a0 | SOURCING-BOUND-BITES: 0.491 / 0.532 of the sphere cannot be sourced (canonical), 0.455 / 0.504 (alt) |

The three are one finding seen three ways. MBF9 states its result as numerical, not a proof. One case is open: on a
sphere of R_eff 1.25 r_M, larger than A2's R choices, the alt construction does solve (residual 2.9e-8) and was not
evolved, because A2 allows only r_t,law and r_t. MBF9's continuation solves past MBF15's sharp-sphere onset (x_e = 1/3).
The likely reason, not traced: its layer is spread over cells, and A2's construction places the outside charge without
requiring it to be held (MBF10's mean residual just outside R is -0.32 to -0.37 g_ext for Pal 4), so the bound shows as the steep
surface gradient rather than as a failed solve.

## 3. Pal 4 and Pal 3: what the co-falling start does

**Both lanes (bare law, r_t,law).** The body starts falling at about 0.09 g_ext, because D carries 9.5 to 11 M_b of
charge (U1 T3). The edge erodes first. The fall rate rises to about 0.18 to 0.19 g_ext.

**The clump (MBF10, section 3 of its RESULT).** The host-side half of A2's layer is negative charge. By the record's
dispersion (V3_FULL_PICTURE line 58, omega^2 = rho_tau [k^2/chi - 4 pi G]) negative charge is unstable on small scales.
MBF10 finds it falling inward and clumping at 28.6 to 34.1 T (33 to 41 Myr) at r_t,law and at about 11 T at r_t; the
exact law then loses its Xi there. Its check on 48 and 64 cells agrees within 0.002 before the clump, so MBF10 reads
the clump as a property of the start, not of the grid.

**MBF9's grid (79 radial by 24 polar cells) runs through** with hold residuals at or below 1e-10, no breakdown flag and
no clump check. Its share at r_h falls below one half only at 63 Myr (2.5 of its t_f), after the blind lane's clump.
So its word COFALLING-UNSTABLE for Pal 4 bare depends on a stretch the blind lane says the exact law does not reach.
One of MBF9's diagnostics, the body's own charge in the box, falls from +10.5 to -72 over the run; the lead has not
traced it. Both points are recorded as open, not as errors.

**Under L* (MBF9 only).** The relaxed stiffness state nowhere pulls as hard as g_ext, so D is empty at r_t,law and
S-COF is not constructible there. At R = r_t Pal 4 and Pal 3 are COFALLING-ERODES-TO-r, with r_e* = 0.64 to 0.78 r_M
(3 to 4 pc): only the stiffness core is left. These runs start far from equilibrium of their own equations (residual 11 to 16 g_ext
rms with the stiffness force, MBF9 section 3).

## 4. Slow release, formation, stability

| | MBF9 | MBF10 |
|---|---|---|
| S-SLOW, WB 10 kAU (MS) | 0.2377 / 0.2025 STRIPPED | 0.229 / 0.228 STRIPPED (SS-HJ 0.224 / 0.239) |
| S-SLOW, Pal 4 r_h | about 0 (canonical) | -0.002 (canonical) |
| S-FORM1 | EMPTY (WB both footings, Pal 4 bare and L*) | EMPTY (WB, Pal 4) |
| S-FORM2 | EMPTY, except WB bracket (ii) canonical: 0.110, FORMATION-PARTIAL | EMPTY (Pal 4 (i), (ii)); WB not run |
| p1 | UNSTABLE (Pal 4 bare and L*, canonical; differences end at 0, D5) | UNSTABLE (Pal 4, MS, both footings) |
| p2 | not run | not run |

The one non-empty formation result is a cloud that brought its held charge with it, and it keeps less than release
from rest. It was still rising by about 1e-4 per t_f at the end, and its coarse-grid check was not reached.

## 5. The layer claim against part A (MBF15's last step)

Frozen line (`FROZEN_CRITERIA_LAYER_CLAIM_ADDENDUM.md`): AGREES-WITH-PART-A if part A ends COFALLING-UNSTABLE or
COFALLING-ERODES on about the stripping time; DISAGREES if part A keeps the state for many stripping times.

**Word: AGREES-WITH-PART-A**, with what it rests on:
- Neither lane keeps the state. The edge loses half its charge within about a third of the release-from-rest
  stripping time (15 to 20 Myr against 46 to 49 Myr), in both lanes. The whole body goes (UNSTABLE) only in the open
  lane, after the blind lane's clump.
- The wide binary agrees more strongly than the claim asked: there is no state to keep (section 2).
- Part A adds a reason the claim did not give: the layer's negative half is itself unstable (the clump). It points the
  same way, so the claim's word LAYER-CLAIM-HOLDS (CO-FALLING-NOT-EQUILIBRIUM) stands.
- The comparison is with what ran, not with a lane word; both lane words are NOT EVALUABLE.

## 6. Phase 2

Not run; the lead's decision after MBF7 and MBF8 reported (`RESULT_CIRCULAR.md`). The plan gave phase 2 (S-COF on
circular orbits, p3, p4) to MBF9 and MBF10. It cannot change a part A word:
- the wide binary has no co-falling state to put on an orbit (section 2);
- Pal 4's exact-law record ends at 33 to 43 Myr, over which its orbit turns the push by about 0.07 rad; both circular
  lanes find the share even in Omega and equal to the plunge's to (Omega t_f)^2, so the change would be about 5e-3,
  below every line;
- p3 (the push turned by 30 degrees within 0.1 t_f) and p4 test a state that does not persist in the plunge.
It can be run later if Carl asks for it; nothing here depends on it.

## 7. Not run, and open

- MBF9: most of the SS reading; on alt, S-SLOW and S-FORM for the clusters, WB S-FORM2 and Pal 4 bare S-COF at r_t;
  Pal 3 L* S-SLOW and S-FORM on canonical; p2; the 30 t_f variants; the stream-on runs; the coarse-grid and core
  checks except for WB S-COF.
- MBF10: p2; the 30 t_f variants; WB S-FORM2; phase 2.
- Open: a clump check on MBF9's grid; MBF9's own-charge diagnostic; the alt R_eff 1.25 r_M construction that solves.
