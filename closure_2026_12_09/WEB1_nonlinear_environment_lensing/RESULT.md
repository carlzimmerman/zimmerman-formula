# WEB1 RESULT: the law's nonlinear superposition in the measured environment does not rescue G11a or G13a

Written 2026-12-09. Criteria `FROZEN_CRITERIA.md` (committed alone first), departures D1-D5 in `DEPARTURES.md` (written
before any mock, delta, grade or word). Numbers: `web1_grade.out` / `.json`; compute logs `run_*.txt`; per-mock outputs
in the git-ignored `parts/`. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Cold dark energy is a gravitating field
component, never a particle. **Adopts nothing; changes no gate word. G11a and G13a stay FAILS.**

## Verdict (plain words)

1. **Frozen words.** G11a is **NOT EVALUABLE** on both footings and both readings. The MUTATE control (a0 x 10) did
   not bite: it moved G1M / G3M by -0.0025 / -0.0040 dex against the 0.02 line. G13a reads **NONLINEARITY DOES NOT
   MOVE G13a** on both footings, by identity plus K2.
2. **Why MUTATE could not bite (found after the grade, stated, not used to change any word).** In the deep regime
   g = sqrt(a0 g_N), so the ratio of joint to linear field does not depend on a0. Scaling a0 cannot change the
   cross term at 0.5-3 Mpc. The control was badly chosen in the criteria. The mechanism is visible anyway:
   - K2 (nu = 1) gives a cross term of exactly zero (1e-15);
   - the law gives cross terms up to 25-45 % of the model per bin (Reading 2 below).
3. **What the numbers say, beside the frozen word.**
   - **Form B as adopted (Reading 1).** Every group moves by 0.003 dex or less, against the 0.02 line. The would-be
     word is DOES NOT MOVE.
   - **The law to every radius (Reading 2, information).** G1M moves by +0.02 to +0.03, away from the data. G3M moves
     -0.02 with the actual field's own cross term, or +0.67 to +0.70 toward the data at e = 0 or with the full
     environment effect. G3M still fails at 19-43 sigma in every case.
   - **G13a.** The graded model holds no term the law acts on.

## How the record builds the environment (stated before the test)

- **G11a** (FBR1 A2 harness = KRR1 + rule 6's layout, CENTRAL corner):
  - the base is the lens's own isolated rule-6 halo;
  - **a1** is SLS1's signed excess neighbour counts. Neighbours beyond the lens's r_ta each carry their own isolated
    halo; those inside r_ta carry baryons only. Each is projected about the lens and **added linearly**;
  - c_F x a host halo is added; the two-halo term is a favourable-corner option.
  - Under rule 6 the law acts only inside R_set (51-105 kpc). Beyond it the cold component is the reference layout,
    cold dust, which superposes exactly through Poisson. **So beyond R_set the linear sum is not a shortcut of form
    B; it is form B.**
- **G13a** (ZN4 = ZN1/ZN3 grader): gas + stars + f_c M200 m(r/R200). Isolated spheres on the hot branch, with no law
  term and no neighbour or two-halo term.

## Reading 1 (graded; form B as adopted): the law of the TOTAL baryon field inside R_set

The law is solved on lens + SLS1's excess neighbours inside R_set, in the maximal placement (every projected excess at
s < R_set put inside the 3-D ball). That is compared with the record's lens-alone law + neighbour baryons. Grid: L 1.5
Mpc, N 256.

| bin | log M_b | R_set | excess baryons inside / M_b | delta M / law mass at R_set (canonical e_N, e 0; alt e_N, e 0) |
|---|---|---|---|---|
| 1 | 10.223 | 51 kpc | -0.016 | -0.0015, -0.0015; -0.0015, -0.0015 |
| 2 | 10.731 | 75 kpc | +0.028 | +0.0056, +0.0070; +0.0058, +0.0071 |
| 3 | 10.963 | 90 kpc | +0.044 | +0.0100, +0.0075; +0.0102, +0.0077 |
| 4 | 11.161 | 105 kpc | +0.053 | +0.0118, +0.0075; +0.0121, +0.0077 |

Graded with the record's own grader (record: canonical G1M +0.142, G3M -0.316, chi^2 319.0; alt +0.139, -0.317,
316.9).

| footing, e | bracket | G100 | G200 | G300 | G1M | G3M | chi^2 |
|---|---|---|---|---|---|---|---|
| canonical, e_N | A added | -0.0031 | -0.0023 | -0.0014 | -0.0007 | +0.0001 | 318.6 |
| canonical, e_N | C conserved | -0.0032 | -0.0021 | -0.0010 | -0.0003 | +0.0000 | 318.9 |
| alt, e_N | A added | -0.0033 | -0.0025 | -0.0015 | -0.0008 | +0.0001 | 317.0 |
| alt, e_N | C conserved | -0.0033 | -0.0022 | -0.0011 | -0.0003 | +0.0000 | 317.3 |

The e = 0 rows move less (<= 0.0018). The lenses are isolated, so few neighbours sit inside R_set (at most 5 % of
M_b). The law's cross term is about twice that baryon mass, a <= 1.2 % change of the mass inside R_set. At 0.5-3 Mpc
it is diluted by the layout's charge (X = 5.41 per baryon) and does not show.

## Reading 2 (information; the law to every radius, KRR1 form A)

QUMOND is solved on the joint field of the lens (drawn from the bin's mass histogram) and SLS1's excess neighbours.
The neighbours are deprojected isotropically to 3 Mpc with NFS1's frozen shells and drawn as signed Poisson bodies
(0-17 per mock, mean 6.4). Each mock's joint solve is compared with the sum of every body's lone field on the same
grid. Grid: L 24 Mpc, N 512, 6 mocks per bin.

The deprojected field around these isolated lenses is dominated by 3-D deficits at 1.3-3 Mpc (as NFS1 found).

| footing | which difference | G100 | G200 | G300 | G1M | G3M | chi^2 / 48 |
|---|---|---|---|---|---|---|---|
| canonical | record (linear, isolated, e 0) | +0.026 | +0.069 * | +0.063 * | +0.019 | -1.457 * | 1958 |
| canonical | cross term at e_N (frozen) | +0.030 | +0.080 * | +0.088 * | +0.050 * | -1.476 * | 1880 |
| canonical | cross term at e 0 | +0.030 | +0.078 * | +0.084 * | +0.037 | -0.783 * | 881 |
| canonical | POST HOC: joint at e_N vs isolated linear (EFE + cross) | +0.030 | +0.079 * | +0.085 * | +0.043 | -0.756 * | 724 |
| alt | record | -0.012 | +0.030 | +0.023 | -0.021 | -1.498 * | 2297 |
| alt | cross term at e_N (frozen) | -0.008 | +0.041 | +0.048 | +0.010 | -1.517 * | 2153 |
| alt | cross term at e 0 | -0.008 | +0.038 | +0.044 | -0.003 | -0.823 * | 1003 |
| alt | POST HOC: EFE + cross | -0.008 | +0.039 | +0.044 | -0.001 | -0.811 * | 845 |

(logA = data / model; * = outside 2 sigma.)

- **The nonlinearity pulls in the neighbours' unbounded halos, the deficits included.** It lifts G3M from about -1.46
  to about -0.78 dex at e = 0, toward the data.
- **It also changes the 0.5-1.1 Mpc model**, by -25 % to +5 % per bin (bin 1 is cut most), so G1M moves away from
  the data (+0.018 to +0.031).
- **G200 and G300 fail throughout.** This is EFG1's trade again, now from discrete measured neighbours instead of
  a uniform field: no setting puts both outer bands inside.
- **With the actual-field e_N on**, the lone fields already sit in the external-field regime beyond about 1 Mpc, so
  the cross term alone at G3M is small (-0.02). The full effect (post hoc row) is again +0.70.

## G13a

- The graded model (ZN1 rule, hot branch) has no law term and no environment term. Its cold component is dust, which
  superposes exactly.
- K2 on a 10^14.3 M_sun cluster with 20 neighbours gives |joint - linear| of 3e-15. **DOES NOT MOVE**, both footings.
- Information, not form B: the same cluster mock under the law gives joint / linear flux mass 0.98, 0.91, 0.65 and
  0.50 at 0.5, 1, 2 and 3 Mpc. A law-acting cluster would LOSE outer shear to the nonlinearity, the opposite of what
  G13a's miss (model short) asks for.

## Controls

| control | result |
|---|---|
| K0 (zero difference reproduces the record) | R1 319.0076962 / 316.8995893 (rel <= 5e-14); R2 1958.1095957 / 2296.7817484 (rel <= 2e-8): PASS |
| K1 grid vs analytic QUMOND (efg1_core's exact 1-D route with e) | R2 grid 0.0030 (e 0) / 0.0060 (e_N); R1 grid 0.0051: PASS. The frozen L 12 box failed at e_N (0.0477; D2, `run_controls_L12_first.txt`) |
| K2 Newton, exact superposition | G11a mock 9.8e-16, G13a mock 3.1e-15: PASS |
| MUTATE a0 x 10 | -0.0025 / -0.0040 dex: **DOES NOT BITE -> NOT EVALUABLE** (scale-free deep regime; see verdict) |
| Convergence R2 (N 384; L 32 / N 576) | G1M / G3M within 0.0004 dex: CONVERGED |
| Convergence R1 (N 192) | 7e-7: CONVERGED. A weak test, since the 15 kpc bodies are smooth and the spectral solve is near exact at both N |
| Lean | `WEB1.lean` exit 0; `WEB1_MUTATE.lean` (control gate flipped) exit 1. Bookkeeping only |

## Limits

- Reading 1 places each lens at its bin's median mass, and uses the first-order Poisson expectation (D1).
- Reading 2 uses 6 mocks per bin (D4).
- Neighbours come from SLS1's flux-limited counts, deprojected isotropically, with nothing beyond 3 Mpc (NFS1's
  frozen choice). Where the deficits sit in 3-D sets much of Reading 2's G3M number, as in NFS1.
- The external field is the Milky Way's actual-field value used as a proxy. The environment reading for other
  galaxies is not decided on record.
- The alt footing's v* (808 km/s) could put some M3 clusters below v*, where rule 6 would place a law region inside
  R_3. The graded G13a model does not do this, and it is not swept here.

Information only; adopts nothing; changes no gate word. kappa = 1/2 and 5.41 FITTED.
