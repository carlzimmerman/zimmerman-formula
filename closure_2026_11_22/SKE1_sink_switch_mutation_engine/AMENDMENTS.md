# SKE1 AMENDMENTS

## A1 (2026-11-22, after 130 of 612 screening runs at N_sh 200 were seen; before any word was computed)
Resolution. At N_sh 200 one dust shell carries ~0.7-1 M_b, so D_k jumps by ~0.05-0.15 when a single shell sits inside or
outside x_k (seen: dust_inside_xk quantised at 1.33 / 2.36 / 3.36), and the clip fraction (s > 1) runs 1e-2 to 1e-1, so
G-HEALTH is set by shell granularity. Run time is set by the step count, not N_sh (a 200-shell run took ~120 s, a 500-shell
KA1 run 40-67 s), so the coarse screen bought nothing. Change: screening and full cells at N_sh 500 (STP1's resolution);
confirmation (S3) at N_sh 1000. Gates, cells, grammar, amplitudes and words unchanged. The 130 runs at N_sh 200 stay in
results.jsonl (keyed by N_sh) and are not used for any word.

## A2 (2026-11-22, POST HOC: added after reading the 200-shell partials; its words are labelled POST HOC)
Grammar extension k = 1 for W in {apo, peri} (all sinks F1-F10, A grid, screening cells, then the same S2/S3 path).
Reason, read from the partial runs and STP1 pc: every sink with A >= 0.3 stops the held charge, and the misses are amount
and layout. Under k = 2/3 the charge still on its first orbits (1-3 M_b inside x_k) is dust; the held charge builds the law
around baryons PLUS that dust (static balance s/(1-s) = y + s + d), so g_obs at R_k rises ~0.2 dex for d ~ 1.5 M_b. A
halo on the law therefore needs conversion near the first passage. CSK1 reports k = 1 FAILS AT H7 (forest f = 1.0 vs 0.722)
in its shell model; this arm tests only whether first-passage conversion FORMS the galaxy halo in this harness, i.e.
whether the RAR side and the forest side of the record genuinely conflict. Not counted in the frozen LOW POWER fraction
(which stays over the 60 frozen families).
A2 detail: RRG1 has no k = 1 rows. The k = 1 arm uses the k = 2 rows (x_ta and X_s are k-independent; the grading
aperture is R_2, the same physical radius the k = 2 arm is graded at), so the two arms are compared at one aperture.

## Post hoc diagnostic D1 (ske1_diag_dust.py, run before any engine word; apo, F1, A 1, N_sh 500, canonical 9.4 / 10.9, k 2 / 3)
At 0.5-0.7 x_k the simulated enclosed charge matches the static held balance solved for baryons PLUS the measured dust to
within ~10 % (e.g. 15.14 vs 17.06, 14.62 vs 16.20, 16.32 vs 16.18), while the law for baryons alone is 30-80 % low.
Residual dust inside x_k 0.5-2.8 M_b; RAR offset log10(g_obs / g_law(g_bar)) +0.11 to +0.23 dex at 0.5-1 x_k. Beyond x_k the
static balance does not hold (outer held shells supply-limited). Reading: under the count switch the held charge builds the
law around baryons + in-transit dust; D_k at x_k can land in band only by an inner over-fill and an outer shortfall
cancelling.

## A3 (2026-11-22, POST HOC, written after D1 and before any k = 1 or engine word was read)
Switch rule W = eq: the record's apo rule with k (2 or 3) while the background is matter-dominated, and k = 1 from
matter-dark-energy equality on (t >= TEQ t0, TEQ = asinh(1)/asinh((Omega_m/Omega_L)^-1/2) = 0.7465 of the age, z 0.296;
flat background Omega_m 0.315, borrowed and disclosed). No constant beyond rho_DE, which already sets a0. Motivation (from
the record, not from SKE1 numbers): CSK1 puts the count k = 2 inside the forest line at z 2.2-2.8 (f 0.65 <= 0.722) and
k = 1 at f = 1.000 against H9's 1.004 / 1.050 at z 0.3 (an edge JNC1 found rests on an excluded junction); D1 shows the RAR
needs the in-transit charge converted today. Grammar: W eq x k {2, 3} x F1-F10 x A grid + F0 controls, screening cells,
then the S2 path. Forest / H9 are NOT computed here; the time factor's status as a closed key is the owner's call (NED2/TK1).
Words labelled POST HOC.

## Diagnostic D2 (POST HOC, 2026-11-22; 4 runs, not graded, no arm launched)
Lambda repulsion Omega_L H0^2 r added to the shell dynamics (W suffix L, energy includes -1/2 Lambda r^2; code kept as
A4, arm NOT run). apo k2 F1 A1, N_sh 500, canonical: 9.4 D_k 0.987 (no Lambda 1.029), dust inside x_k 2.35 (1.86);
10.9 D_k 1.488 (1.673), dust 2.43 (2.84); drift <= 1.2e-3. Lambda does not remove the in-transit charge: it comes from
shells that turned around long before dark energy dominates. The Lambda arm is not run.

## Reading after the k = 1 arm (A2, POST HOC; screening, N_sh 500, canonical; 204 runs)
peri k1: every sink run fails G-HEALTH (conversion at the centre puts held charge above s = 1; clip up to 1). apo k1: 0 of
51 (F, A) form both cells. Dust inside x_k stays 1.06-1.60 M_b in every run (inbound first-infall + first outbound leg).
The amplitude that forms 9.4 (F1 0.3-1, F3 0.1-0.3) is ~1 dex below the one that forms 10.9 (F1 10, F3 1-10): no
universal A. First-passage conversion does not clear the galaxy of unconverted charge.

## Reading of the A3 eq arm (POST HOC; 204 runs, screening, N_sh 500, canonical)
0 of 102 (k, F, A) form both screening cells; same pattern as apo k1 (in-transit charge stays inside x_k).
