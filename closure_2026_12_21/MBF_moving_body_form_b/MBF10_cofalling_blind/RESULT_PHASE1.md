# MBF10 co-falling start, blind lane (part A, phase 1): RESULT

Information only. It adopts nothing and moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings are never
pooled. The charge is cold dark energy.

- Plan: CANDIDATES.md, committed alone before any number (ffb2099755).
- Departures: DEPARTURES.md. Most were decided after numbers had been seen, and each item says so.
- Numbers: `mbf10_tables.out` / `.json` (from `mbf10_tables.py`) and the per-run `mbf10_dyn_*.out` / `.json`.
- Reading list: blind as set. A2 to A4 and L of the start addendum, V3 lines 25-60, FROZEN_CRITERIA section 1, the
  hosted addendum's H2, H3, H5 and H5a, and MBF6's folder.

Units:
- T is the body's time unit: wide binary 125.1 kyr (canonical) / 108.5 kyr (alt); Pal 4 1.257 Myr / 1.091 Myr.
- t_f is my own plunge time: the first time S-REL MS has f_EFE < 0.5 at the graded radius.
  - Wide binary: 1.639 T = 205 kyr (canonical), 1.920 T = 208 kyr (alt).
  - Pal 4: 38.68 T = 48.6 Myr (canonical), 42.06 T = 45.9 Myr (alt).
- "Exact-law record" means a run up to t_reg, the first diagnostic at which some cell with moved charge has x > 1e3
  (or the step collapses; DEPARTURES 3 and 20). Beyond t_reg the exact law has no Xi there, and the run rests on
  MBF6's eps = 1e-4 regularisation.

## 0. Answer in short

- **The wide binary's co-falling state is not a state of the theory.**
  - A2's layer asks the hold flux to jump by 3 mu_e a0 cos(theta) (1.97 a0 canonical, 1.83 alt, at the poles).
  - The exact law's hold flux is bounded by a0, so outside the layer the flux would have to be -1.31 / +2.62 a0 at the
    two poles (canonical, r_t,law).
  - Every R choice and footing gives the same.
  - S-COF for the wide binary is therefore NOT EVALUABLE.
- **Pal 4's co-falling state can be built, but it does not keep the law at its edge.**
  - The residual at release inside D is +0.07 g_ext (mean), 0.07 rms.
  - f_rel(R) falls below 0.5 at 12 to 13 T (0.3 t_f) on both footings and both readings.
  - Its inside holds: f_rel(r_h) is 0.98 to 0.99 (MS) until the host-side, negative half of the layer clumps.
  - The clump comes at 28.6 to 34.1 T (r_t,law; 0.74 to 0.84 t_f) and at 11.0 to 11.4 T (r_t; 0.3 t_f).
  - It falls inward, to 1.5 r_M with x 1.7e5 in the alt SS-HJ run, where it was located, and the exact law loses its
    Xi.
  - So no S-COF run reaches A3's 10 t_f in the exact law. **S-COF: NOT EVALUABLE** for Pal 4, in every reading, footing
    and R choice.
  - COFALLING-PERSISTS is already excluded on the record: f_rel(R) < 0.9 by 4 to 7 T.
- **Stability (MS, both footings): UNSTABLE.** p1 (D's charge moved by 0.1 R away from the host) meets the growth line
  on the exact-law record. Delta f_rel(R) reaches 0.49 (canonical) and 0.39 (alt) at 0.28 t_f: p1 delays the edge's
  erosion by 3 to 5 T. Delta f_rel(R/2) stays within 0.02, and delta f_rel(r_h) reaches 0.13 to 0.15. p2 was not run.
- **Slow release strips, on both systems (MS, and the wide binary in SS-HJ too).**
  - Wide binary at the end: f_EFE(10 kAU) is 0.229 (canonical) and 0.228 (alt) in MS, against S-REL's 0.200 and
    0.199; in SS-HJ it is 0.224 and 0.239.
  - Pal 4 canonical at the end: f_EFE(r_h) is -0.002. The share falls below 0.5 at 300 T, when the holding force is
    still 0.30 of full.
  - An eps = 1e-3 rerun moves f_EFE(r_h) by at most 0.006.
- **Formation in free fall gathers nothing: FORMATION-EMPTY** for the wide binary (S-FORM1) and for Pal 4 (S-FORM1,
  S-FORM2 (i) and (ii)), canonical MS, and Pal 4 S-FORM2 (ii) alt MS.
- **Lane words: NOT EVALUABLE** in every reading and footing. What is missing: an S-COF record to 10 t_f (no state
  for the wide binary; for Pal 4 the exact-law record ends at 0.3 to 0.9 t_f). No start that could be evaluated ends
  with f_EFE >= 0.5 where S-REL strips.
- **A4's gamma_pred is not computed**: no start keeps the law for the wide binary.

## 1. Controls and the mutation

- **Held at rest (CANDIDATES 8, line 1e-6).** Largest |f_EFE - 1| is 4.2e-13 for the wide binary (canonical, 1 T) and
  6.6e-12 for Pal 4 (canonical, 10 T). PASS. The static self-pulls on the grid, P_0 = -1.99e-3 (wide binary) and
  -4.1e-5 (Pal 4), match MBF6's.
- **MUTATE twin** (charge feels -grad phi only, `mbf10_mutate_*`). It fails the held check as required:
  - wide binary: largest |f_EFE - 1| = 0.236 at 0.05 T, first above 0.01 at 0.012 T (largest x 38 then);
  - Pal 4: 0.053 at 1 T, first above 0.01 at 0.44 T (x 0.3).
  So the +grad Xi force on the charge is what holds it.
- **S-REL against MBF6** (for the lead; MBF6's record beside mine):

| system, footing, reading | f_EFE at MBF6's end time | f_EFE at 30 T (Pal 4) | strip time (f_EFE < 0.5 at graded radius) | r_s near MBF6's end time | word |
|---|---|---|---|---|---|
| wide binary canonical MS (10 kAU, 10 T) | 0.2157 (MBF6 0.2246) | - | 205.1 kyr (212.7) | 4.19 kAU (4.871) | STRIPPED |
| wide binary alt MS | 0.2205 (0.2306) | - | 208.3 kyr (217.0) | 4.24 kAU (4.431) | STRIPPED |
| Pal 4 canonical MS (r_h, 100 T) | -0.0018 (-0.0017) | 0.5415 (0.5486) | 48.62 Myr (49.03) | 1.075 pc (1.148) | STRIPPED |
| Pal 4 alt MS | -0.0019 (-0.0019) | 0.5508 (0.5677) | 45.87 Myr (46.93) | 0.927 pc (1.044) | STRIPPED |
| Pal 4 canonical SS-HJ | -0.0018 (-0.0018) | 0.5282 (0.5404) | 38.76 Myr (39.02) | 1.075 pc (1.148) | STRIPPED |
| Pal 4 alt SS-HJ | -0.0019 (-0.0019) | 0.5906 (0.6186) | 35.90 Myr (37.12) | 0.927 pc (1.044) | STRIPPED |
| wide binary canonical SS-HJ (10 kAU, 6 T) | 0.1283 (0.1662) | - | 181.6 kyr (187.6) | 3.20 kAU (3.636) | STRIPPED |
| wide binary alt SS-HJ | 0.1570 (0.1700) | - | 182.2 kyr (188.8) | 3.42 kAU (3.828) | STRIPPED |
  - At the end of my wide-binary runs (11.4 to 11.5 t_f): f_EFE(10 kAU) is 0.1997 (canonical) and 0.1987 (alt).
    At 5 / 20 / 30 kAU it is 0.349 / 0.193 / 0.192 (canonical) and 0.356 / 0.191 / 0.190 (alt).
  - r_s is the first ladder radius (from 0.1 r_M) where f_EFE < 0.5, read from the ladder snapshot nearest MBF6's end
    time.
  - My runs strip earlier than MBF6's (canonical / alt): wide binary MS by 3.6 / 4.0 per cent, SS-HJ by 3.2 / 3.5;
    Pal 4 MS by 0.8 / 2.3, SS-HJ by 0.7 / 3.3.
  - In SS-HJ my wide-binary f_EFE(10 kAU) at 6 T is lower than MBF6's by 0.038 (canonical) and 0.013 (alt). With MBF6's
    step rule the canonical run gives the same: 0.1283 at 6 T and a strip time of 1.452 T in both (that run was
    stopped at 7.2 T).
  - Several things differ from MBF6's code: the held core's charge (wide binary 0.03733 against 0.03837; DEPARTURES
    6), its field force in the back-reaction (DEPARTURES 7), the chord Newton, and the step rule (DEPARTURES 2). Which
    of them moves the strip time was not isolated, except the step rule (next line).
  - With MBF6's step rule (tag `ruleall`) the Pal 4 canonical S-REL MS is identical to mine: f_EFE(r_h) agrees at every
    diagnostic, and the strip time is 38.68 T in both.
- **Fall rate in S-REL.** A/g_ext starts at 0.964 for the wide binary (the held core's inertia) and 1.000 for Pal 4.
  It ends at 0.999 / 0.977 (wide binary) and 1.005 / 1.007 (Pal 4).
  - Pal 4's rate dips to -0.14 (canonical) and -0.16 (alt). The stripped charge trails behind and pulls the stars back:
    Pal 4's held charge is large against its stars (Q_EFE within 52 pc is 7.1 M_b).
  - Pal 4 alt S-REL MS crosses x > 1e3 at 61.5 T (1.46 t_f), after f_EFE(r_h) had fallen to 0.08.

## 2. Building S-COF

**Wide binary (both footings, both R): no state.** From `mbf10_construct_check.out`:
- the exact hold flux (1 - mu)|grad Xi| = a0 x/(1 + x) is below a0;
- A2's layer needs a jump of 3 mu_e a0 cos(theta) on top of the isolated inner flux F_in;
- outside the layer the flux would have to be:

| footing, R | R (r_M) | F_in (a0) | jump at the poles (a0) | outer flux needed, host side / far side (a0) |
|---|---|---|---|---|
| canonical, r_t,law | 0.897 | 0.655 | 1.965 | -1.310 / +2.621 |
| canonical, r_t | 0.726 | 0.724 | 1.965 | -1.241 / +2.689 |
| alt, r_t,law | 1.020 | 0.611 | 1.834 | -1.222 / +2.445 |
| alt, r_t | 0.798 | 0.694 | 1.834 | -1.140 / +2.527 |

- With the layer, the largest x near R scales as 1/eps: 162, 1417, 14051 for eps = 1e-3, 1e-4, 1e-5 (canonical,
  r_t,law).
- Without it, x stays at 7.1 to 7.2 for every eps.
- For Pal 4 (x_e 0.092 / 0.084) every flux is within the bound (largest |F| 0.44 a0), and x is 0.3 to 0.5 for every eps.
- The regularised wide-binary S-COF was run only as information (section 6).

**Pal 4: built as A2 says** (layer cells weighted CIC in ln r; Q_COF(<r) within 0.47 per cent of the formula at every
ladder radius away from R's cell):

| footing, R | R | M_D (M_b) | Q_EFE(<R) | A(0)/g_ext: back-reaction vs A2's M_b/(M_b + M_D) | residual at release inside D: mean_z, rms (g_ext) | inside R/2 | R to 1.5 R | layer cells |
|---|---|---|---|---|---|---|---|---|
| canonical, r_t,law | 10.914 r_M = 52.10 pc | 10.036 | 7.101 | 0.0883 vs 0.0906 | +0.066, 0.074 | +0.063, 0.066 | -0.370, 0.245 | -0.476, 0.209 |
| alt, r_t,law | 11.902 r_M = 51.68 pc | 10.978 | 7.768 | 0.0858 vs 0.0835 | +0.064, 0.072 | +0.061, 0.063 | -0.319, 0.200 | -0.675, 0.215 |
| canonical, r_t | 3.297 r_M = 15.74 pc | 2.084 | 1.986 | 0.466 vs 0.324 | +0.016, 0.064 | -0.010, 0.040 | -0.384, 0.495 | -0.205, 0.493 |
| alt, r_t | 3.450 r_M = 14.98 pc | 2.136 | 2.038 | 0.491 vs 0.319 | -0.001, 0.059 | -0.023, 0.041 | -0.369, 0.447 | -0.328, 0.486 |

- The residual is the body-frame force per unit charge on the cell centres, as a fraction of g_ext.
- At R = r_t the mass share is not 1 - mu_e, so A2's balance is only approximate there. The back-reaction's A(0) is then
  1.4 to 1.5 times A2's value.
- The layer's host-side half is negative charge: sigma0 = -2.01e-2 (canonical) and -1.85e-2 (alt), in code units.

## 3. S-COF in free fall (Pal 4): what the exact-law record shows

- f_rel = Q(<r, t)/Q_COF(<r, 0), counting net charge: negative charge that moves inward lowers it.
- r_e is the radius beyond which f_rel < 0.5, up to R.
- "Clump" is the first time the stiffness step of a negative-density cell fell below 1e-3 of the step cap.

| footing, reading, R | f_rel(R) < 0.9 / < 0.5 | clump | t_reg | last exact-law diagnostic t (t_f) | f_rel r_h / 2 r_h / R/2 / R | f_EFE(r_h) | r_e | A/g_ext |
|---|---|---|---|---|---|---|---|---|
| canonical MS, r_t,law | 6.4 T / 12.0 T | 28.57 T | 30.06 T (0.78) | 27.89 T (0.72) | 0.990 / 0.524 / 0.734 / 0.219 | 1.034 | 32.8 pc = 0.63 R | -0.108 |
| alt MS, r_t,law | 7.1 T / 12.6 T | 29.90 T | 30.76 T (0.73) | 28.39 T (0.67) | 0.991 / 0.629 / 0.929 / 0.232 | 1.036 | 36.0 pc = 0.70 R | -0.067 |
| canonical SS-HJ, r_t,law | 6.4 T / 12.0 T | 32.50 T | 34.34 T (0.89) | 32.20 T (0.83) | 0.830 / 0.405 / 0.476 / 0.214 | 0.867 | 21.8 pc = 0.42 R | -0.179 |
| alt SS-HJ, r_t,law | 7.1 T / 12.6 T | 34.14 T | 34.23 T (0.81) | 33.14 T (0.79) | 0.984 / 0.465 / 0.632 / 0.223 | 1.029 | 30.2 pc = 0.59 R | -0.112 |
| canonical MS, r_t | 4.3 T / not before t_reg | 11.04 T | 11.82 T (0.31) | 10.73 T (0.28) | 0.883 / 0.849 / 0.892 / 0.884 | 0.921 | not below 0.5 at R | +0.339 |
| alt MS, r_t | 4.7 T / not before t_reg | 11.37 T | 11.84 T (0.28) | 9.48 T (0.23) | 0.844 / 0.930 / 0.810 / 0.852 | 0.881 | not below 0.5 at R | +0.364 |

**Order of events (r_t,law), the same on both footings and in both readings:**
1. The edge goes first: f_rel(R) < 0.5 at 0.3 t_f.
2. r_e moves inward at about 0.5 r_M per 2 T (from 10.7 to 6.9 r_M canonical MS, between 12.9 and 27.9 T).
3. The inside keeps its charge: f_rel(r_h) is 0.99 in MS; in SS-HJ it is 0.83 canonical and 0.98 alt.
4. The fall rate rises from 0.09 to 0.18 g_ext, then turns negative (-0.07 to -0.18 g_ext) as the eroded charge trails
   behind.
5. The host-side, negative half of the layer then falls inward and clumps. In the alt SS-HJ run, at the step collapse
   (34.23 T), the largest x is 1.7e5 at 1.50 r_M near the host-side axis, with 0.87 M_b of |charge| in cells above
   x = 1e3. At that diagnostic f_rel(r_h) drops from 0.98 to 0.64 as negative charge enters r_h.

**What the clump is.** By the record's dispersion, omega^2 = rho_tau [k^2/chi - 4 pi G] (V3 line 58), negative charge
density is unstable at every k. Its time hardly moves with the angular grid: 28.40 T (32 cells), 28.57 T (48),
28.67 T (64). The state at 27.89 T agrees within 0.002 between 48 and 64 cells. So the clump comes from the flow of
the negative layer, not from the grid; it is a property of the frozen start, which carries negative charge.

**After t_reg** the runs depend on eps and are information only:
- canonical MS at 40.8 T: f_rel(r_h) 0.72, A/g_ext 0.67;
- eps = 1e-3 rerun, at 32.2 T: f_rel(r_h) 0.858 against 0.956 with eps = 1e-4, and A/g_ext 0.07 against 0.14. Before
  the threshold the two agree within 0.005 in f_rel at r_h, 2 r_h, R/2 and R; the clump comes at 28.67 T against
  28.57 T.

**Words (A3):**
- **NOT EVALUABLE for every Pal 4 S-COF run.** No run has an exact-law record of 10 t_f; the longest is 0.89 t_f.
- What can be said on the record:
  - **COFALLING-PERSISTS is excluded**: f_rel(R) < 0.9 by 4 to 7 T, in every run.
  - **ERODES-TO-r is not settled**: r_e still moves inward when the record ends.
  - **UNSTABLE is not reached**: f_rel(r_h) >= 0.83 and f_rel(R/2) >= 0.48 on the record.
- For the lead's agreement points (Pal 4 at r_h): f_rel(r_h) and f_EFE(r_h) at the last exact-law diagnostic, as in the
  table. r_e* has no settled value.

## 4. Stability (p1, p2)

**p1, canonical MS, r_t,law.** D's charge (not the layer, not the core) is moved rigidly by -0.1 R z (away from the
host).
- The back-reaction gives A(0)/g_ext = -0.44. The run used A2's 0.091 at t = 0, and the rate is -0.34 g_ext at 2.2 T.
- Against the unperturbed run, up to 27.9 T (0.72 t_f; p1's own clump at 27.01 T, t_reg 27.90 T):
  - delta f_rel(R) starts at 0.013 and reaches 0.49 at 10.8 T (0.28 t_f). p1 delays the edge's erosion: f_rel(R) is
    first below 0.5 at 15.4 T, against 12.0 T. The delta then comes back to -0.03 at 25.8 T.
  - delta f_rel(R/2) starts at 0.018 and stays within 0.018.
  - delta f_rel(r_h) (information) starts at 0.052 and reaches 0.15 at 25.8 T.
- Class by the frozen rule: **UNSTABLE**. The change grew beyond max(0.1, initial) at R, and a met growth line is an
  event (DEPARTURES 18). It rests on R; at R/2 the change stayed below 0.02.

**p1, alt MS, r_t,law:** the same picture.
- The back-reaction gives A(0)/g_ext = -0.44, and the rate is -0.34 g_ext at 2.4 T.
- Against the unperturbed run up to 28.4 T (0.67 t_f; p1's clump at 28.36 T):
  - delta f_rel(R) starts at 0.015 and reaches 0.39 at 11.8 T (0.28 t_f); f_rel(R) is first below 0.5 at 17.4 T,
    against 12.6 T;
  - delta f_rel(R/2) stays within 0.018 (its initial size);
  - delta f_rel(r_h) (information) starts at 0.051 and reaches 0.13 at 26.0 T.
- Class: **UNSTABLE** by the frozen rule, again resting on R.

**p2: not run.**
- Pal 4: the pulse starts at 1 scheduled t_f, after the exact-law record ends (0.73 to 0.89 t_f). A canonical p2 run was started
  and stopped (DEPARTURES 5); it reproduced the unperturbed run up to its threshold, since the pulse had not begun.
- The class is the worse of p1 and p2, so UNSTABLE (MS, both footings) stands without p2.
- The wide binary has no S-COF state, so it has no p1 or p2.

## 5. Slow release (S-SLOW)

The body is held by F_ext = M_b g_ext (1 - t/T_r), with T_r = 10 scheduled t_f, and the run goes on to T_r + 5 t_f.

| system, footing, reading | f_EFE at the graded radius, end | t(f_EFE < 0.5) | holding force left then | A/g_ext then / end | S-REL end |
|---|---|---|---|---|---|
| wide binary canonical MS | 0.2292 (5 / 20 / 30 kAU: 0.398 / 0.222 / 0.222) | 8.40 T = 1.05 Myr | 0.55 | 0.39 / 0.94 | 0.1997 |
| wide binary alt MS | 0.2276 (0.403 / 0.219 / 0.219) | 10.01 T = 1.09 Myr | 0.55 | 0.38 / 0.92 | 0.1987 |
| Pal 4 canonical MS | -0.0023 | 299.7 T = 377 Myr | 0.30 | 0.29 / 1.00 | -0.0019 |
| Pal 4 alt MS | -0.0023 | 328.5 T = 358 Myr | 0.31 | 0.28 / 1.00 | -0.0020 |
| wide binary canonical SS-HJ | 0.2240 (0.395 / 0.216 / 0.215) | 8.14 T = 1.02 Myr | 0.56 | 0.34 / 0.92 | 0.1281 |
| wide binary alt SS-HJ | 0.2389 (0.425 / 0.229 / 0.228) | 9.69 T = 1.05 Myr | 0.56 | 0.36 / 0.91 | 0.1294 |

- A slow release strips as S-REL does. The share at the graded radius falls below 0.5 once the body falls at 0.28 to
  0.39 of g_ext, long before it is let go in full (holding force still 0.30 to 0.56 of full).
- In Pal 4, f_EFE(r_h) first rises to 1.04 (167 to 188 T) as the body starts to move, then falls.
- Pal 4 canonical crosses x > 1e3 at 116 T, by its running maximum.
- In the eps = 1e-3 rerun (which records x at each diagnostic) the largest x at the diagnostics stays between 0.09
  and 1.0, while its running maximum reaches 1.4e4. So the large x are brief spikes between diagnostics.
- The eps = 1e-3 rerun strips at 300.1 T (against 299.7 T) and differs by at most 0.006 in f_EFE(r_h) over the whole
  run, so the stripping does not rest on the regularisation.
- Pal 4 alt never crosses 1e3 (largest x 932).
- Words: as S-REL, the share at the graded radius ends below 0.5 in every S-SLOW run made.

## 6. Formation in free fall (S-FORM1, S-FORM2)

| run | f_EFE at the graded radius, end | largest during the run | word |
|---|---|---|---|
| wide binary canonical S-FORM1 MS | 0.0001 | 0.0012 | FORMATION-EMPTY |
| Pal 4 canonical S-FORM1 MS | 0.0000 | 0.0003 | FORMATION-EMPTY |
| Pal 4 canonical S-FORM2 (i) MS (host's standing charge only) | 0.0000 | 0.0003 | FORMATION-EMPTY |
| Pal 4 canonical S-FORM2 (ii) MS (diffuse cloud's own EFE charge) | -0.0001 | 0.0091 (at t = 0) | FORMATION-EMPTY |
| Pal 4 alt S-FORM2 (ii) MS | -0.0001 | 0.0089 (at t = 0) | FORMATION-EMPTY |

- **The bound (charge is conserved).** The host's standing charge inside the graded sphere is small against Q_EFE:
  - wide binary: 2.1e-5 M_b against Q_EFE(<10 kAU) = 0.364, a ratio of 5.7e-5 (rho_G 4.4e-21 kg/m^3);
  - Pal 4: 5.2e-5 M_b against 2.02 at r_h, a ratio of 2.6e-5 (rho_G 3.2e-24 kg/m^3).
- To reach 0.1, focusing would have to exceed about 1800 (wide binary) and 3900 (Pal 4). The stream passes the body
  at A t, about 39 code velocity units at T_g for Pal 4 and about 36 for the wide binary, against escape speeds near
  1. The body's mass grows only
  as t/T_g.
- This bound covers S-FORM1 and S-FORM2 (i) on both footings and in both readings. The SS-HJ merge conserves charge
  too, and rho_G changes between footings by less than a factor of 1.3.
- S-FORM2 (ii) starts with the cloud's own charge: 0.009 of Q_EFE(<r_h) at t = 0. It is left behind as the cloud falls,
  and is gone from r_h by 48 T.
- The box has no inflow (DEPARTURES 10). The host's stream crosses the body only until about 208 T (Pal 4) and
  32 T (wide binary, beyond the run's 28 T).

## 7. Lane words (A3), per reading and footing

| reading, footing | word | what is missing |
|---|---|---|
| MS canonical | NOT EVALUABLE | S-COF to 10 t_f: no state for the wide binary; Pal 4's exact-law record ends at 0.31 t_f (r_t) and 0.78 t_f (r_t,law) |
| MS alt | NOT EVALUABLE | the same (0.28 and 0.73 t_f) |
| SS-HJ canonical | NOT EVALUABLE | the same (0.89 t_f); in addition S-SLOW for Pal 4, S-COF at r_t and S-FORM2 (ii) were not run in SS-HJ |
| SS-HJ alt | NOT EVALUABLE | the same (0.81 t_f); in addition S-SLOW for Pal 4, S-COF at r_t and S-FORM2 (ii) were not run in SS-HJ |

- No start that could be evaluated ends with f_EFE >= 0.5 at a graded radius where S-REL strips, so START-DEPENDENT is
  not reached on anything run.
- START-INDEPENDENT-STRIPPED would need every start, S-COF included, to end below 0.5. Every S-REL, S-SLOW and S-FORM
  run does. S-COF has no end in the exact law (Pal 4) or no state at all (wide binary), so the word cannot be given.
- The wide binary's S-FORM1 in alt and in SS-HJ, and Pal 4's S-FORM1 and S-FORM2 (i) in those, rest on the
  conservation bound of section 6.
- Both named systems' static extra pull is above 10 per cent of Newton at their graded radii, so both count:
  - wide binary: A4's static band, 1.16 to 1.23 times Newton;
  - Pal 4: Q_EFE(<r_h) = 2.0 M_b against 0.5 M_b of stars inside r_h.

## 8. A4 (gamma_pred)

Not computed. No start keeps the law for the wide binary: S-SLOW and S-FORM1 end at f_EFE(10 kAU) = 0.23 and 0.0001,
and S-COF has no state.

## 9. Agreement points for the lead (MBF9 against MBF10)

The points are the wide binary at 10 kAU and Pal 4 at r_h, from S-REL and S-COF.

- **S-REL, f_EFE at the end** (wide binary 18.7 / 22.0 T; Pal 4 429 / 473 T). Wide binary: MS 0.1997 / 0.1987,
  SS-HJ 0.1281 / 0.1294. Pal 4: MS -0.0019 / -0.0020, SS-HJ -0.0019 / -0.0021. Word: STRIPPED in every case.
- **S-COF, wide binary:** NOT EVALUABLE (no state).
- **S-COF, Pal 4 (r_t,law), at the last exact-law diagnostic:**
  - f_rel(r_h): MS 0.990 / 0.991, SS-HJ 0.830 / 0.984;
  - f_EFE(r_h): MS 1.034 / 1.036, SS-HJ 0.867 / 1.029;
  - r_e: not settled;
  - word: NOT EVALUABLE.
- **S-COF, Pal 4 (r_t), at the last exact-law diagnostic:** f_rel(r_h) MS 0.883 / 0.844, f_EFE(r_h) 0.921 / 0.881.
- The times differ between the runs, so compare at matching times from the JSON histories.

## 10. Information runs (feed no word)

- **Angular grid of the clump** (DEPARTURES 16): the clump comes at 28.40, 28.57 and 28.67 T for 32, 48 and 64 cells.
- **eps check of S-SLOW** (DEPARTURES 19): Pal 4 canonical strips at 300.1 T with eps = 1e-3 and at 299.7 T with
  1e-4; the largest |delta f_EFE(r_h)| is 0.006.
- **eps check of S-COF** (Pal 4 canonical MS, r_t,law; eps = 1e-3; stopped at 32.2 T in its crawl, printed record
  `*_eps1e-3_STOPPED.out`):
  - before the threshold the two agree within 0.005 in f_rel, and the clump time moves by 0.1 T;
  - 2 T after it they differ by 0.10 in f_rel(r_h).
  So the exact-law record is sound, and what follows it is not.
- **MBF6's step rule** (DEPARTURES 2):
  - Pal 4 canonical S-REL MS: identical to my rule.
  - Wide binary canonical S-REL SS-HJ: the same to 0.0007 in f_EFE(10 kAU) up to 7.2 T, where it was stopped
    (printed record `*_ruleall_STOPPED.out`).
  So the step rule is not why my wide-binary SS-HJ share at 6 T sits 0.038 below MBF6's; that difference stays
  unexplained.
- **The wide binary's regularised S-COF** (DEPARTURES 17; canonical MS, r_t,law, eps = 1e-4):
  - R = 0.896 r_M = 8.74 kAU, M_D = 0.527; A(0)/g_ext 0.656 against A2's 0.655.
  - The residual at release inside D is +132 g_ext (mean), 265 rms: the start is far from balance.
  - f_rel(10 kAU) is 0.52 at 0.042 T; it turns negative (-0.15) by 0.36 T as negative charge comes in.
  - The step collapses at 0.365 T (0.22 t_f).
  It confirms section 2: there is no co-falling state to keep.

## 11. Not run

- Phase 2 (3-D circular orbit, p3, p4): not this lane's.
- Relaxed S-COF (P6).
- p2 on either footing (section 4).
- Pal 4 S-SLOW in SS-HJ; S-FORM1 and S-FORM2 (i) beyond canonical MS (covered by the bound); S-FORM2 (ii) in SS-HJ.
- Pal 4 with the adopted L* screen (bare law only, as MBF6).
- Any run long enough for an orbital period.

## 12. Files

- Code (MBF6's copied under new names and extended; MBF6's files untouched): `mbf10_core.py`, `mbf10_dyn.py`,
  `mbf10_mw_rho.py`, `mbf10_tables.py`, `mbf10_construct_check.py`.
- Outputs:
  - `mbf10_construct_check.out` / `.json`;
  - per run, `mbf10_dyn_<system>_<footing>_<start>_<reading>[_tag].out` / `.json`;
  - mutation runs, `mbf10_mutate_*`;
  - `mbf10_tables.out` / `.json`;
  - four stopped records, `*_nth32_STOPPED.out`, `*_nth64_STOPPED.out`, `*_eps1e-3_STOPPED.out` and
    `*_ruleall_STOPPED.out`.
- `CANDIDATES.md` (frozen plan), `DEPARTURES.md`, and this file.
- Job logs and queue files are not tracked.
