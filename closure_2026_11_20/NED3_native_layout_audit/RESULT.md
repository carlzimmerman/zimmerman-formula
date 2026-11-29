kappa = 1/2 FITTED; not theory closed. Adopts nothing. An audit of candidates, not a construction.

# NED3 RESULT: the two surviving mechanisms on a framework-native layout (2026-11-20)

Criteria sealed before any script (`SEAL.md`, sha256 89d606ad...). `AMENDMENT_A1.md` was written while coding, before
anything was graded. `AMENDMENT_A2.md` is POST HOC (one failed check and its diagnostic; it changes no label).
Untracked; nothing committed. Footings canonical / alt, never pooled. NED2's files are untouched.

**Every word below carries the tag NATIVE FIELDS, BORROWED LINES.** The fields the key reads are native. The forest
and KiDS lines are still SRH1's, built on the reference layout; with native lines those two rows are NOT EVALUABLE.
A candidate that passes here is still a candidate. Nothing here says the data favour the framework.

## Verdict (frozen words; canonical / alt)

| mechanism | lenient reading (a time factor is not a closed key) | strict reading (it is) | its simplest member |
|---|---|---|---|
| 1: delta_b^p (rho_DE / mean baryon density)^q | **SURVIVES THE NATIVE LAYOUT / SURVIVES** (14 of 23 formulas keep a window in all four brackets, on each footing) | CLOSED KEY, whatever the layout says | db^2 / rb survives every bracket on both footings |
| 2: N_orb^b (rho_DE / rho_b)^a | **SURVIVES THE NATIVE LAYOUT / SURVIVES** (9 / 8 of 30) | the same: SURVIVES / SURVIVES | **No^2 / rb does not**: no window in any native bracket (fails the RC100 or the forest row) |
| mixed (both delta_b and orbits) | SURVIVES / SURVIVES (3 of 9) | CLOSED KEY | - |

- Mechanism 2 survives only through one key, No^3 / rb (all five forms) and three decorated ones. In the
  measured-gas bracket M1 it has a window at the lowest gas normalisation only.
- On both footings at once, 25 of the 62 keep a window in all four brackets (14, 8 and 3).
- **The calibration changed** (below): on native fields the plain overdensity key K3, which SLR2b killed, is no longer
  killed in three of the four brackets. So the native layout weakens the row that did NED2's discriminating.
- The time question is the owner's. Both readings are in the table; nothing here settles it.

## 1. The problem, exactly (criteria section 1)

NED2 read a borrowed layout in three roles.
- **R1, what the key reads.** Baryon density and overdensity came from FRZ1 / CFG556's halo recipe: a halo mass from
  M_b through PD1's share, an NFW profile with a concentration relation fitted to N-body runs of cold collisionless
  matter in an LCDM cosmology, and "outer baryons trace it". Nothing in it comes from the action or from measured gas.
- **R2, the orbit count** was NED2's own closed form (R_ta / r)^(3/2) - 1.
- **R3, the lines.** E1 (forest) comes from FRZ1's halo-model forest gate (the same profiles, an N-body mass function,
  growth checked against CLASS); E4 (KiDS) from SRH1's lensing gate with the reference outside R_set. The RC100 line
  is native (named galaxies, FLD1's R_fold).
- **Replaced here: R1 and R2. Not replaceable from the record: R3 for the forest and KiDS.** Missing: a native
  cold-dust layout and abundance for a population of halos (the record has only isolated collapses around one point
  mass), SRH1's lensing gate re-run with a native exterior, and any measured gas at z 2.2-2.8.

## 2. The native brackets and what each assumes

| id | what it is | assumes |
|---|---|---|
| N1 | FLD1's shell equation, loop copied verbatim: law-field shells around the point baryon mass, start z 10 | the clock falls as test shells in the law's field; the cosmic gas rides the same shells (ratio omega_b / omega_d); inside the fold it keeps tracing them, no shock |
| N2 | GCR1's self-gravitating collapse, loop copied verbatim: cold dust and diffuse baryons around the point seed | outside the standing region the dust is stiff and self-gravitates like cold dust under GR; no shock |
| M1, M2 | measured gas at z 0.3 (HGE1's beta model, three normalisations, PROVISIONAL), N1 or N2 gas at z >= 2.2, orbits from N1 or N2 | hot-gas halos as measured today, infalling gas early; passes if any normalisation gives a window |

Fields: shell masses smoothed with a Gaussian of width 0.1 in ln r. Orbit count of a shell: Int sqrt(|g| / r) dt / 2 pi
from its own turnaround. Reported only: starts at z 30, kernel widths 0.05 and 0.2. 56 shell runs plus one for a check.

## 3. The checks

| check | result |
|---|---|
| **K-REF**: the reference layout through this lane's interface and engine copy | **PASS.** 62 formulas on both footings, the same set as NED2's 62. (Frozen gates on the fine grid: 83 of 130, NED2's number.) |
| **K-WRONG**: N1 with every radius doubled | **PASS (the answer changes).** 39 of the 130 pass against 30; db^2 / rb's window moves from [0.86, 0.96] to [1.26, 1.56]; No^2 / rb gains a window it does not have. |
| **K-CAL**: the calibration keys that read the layout | **CHANGED.** K2-N as before in all eight layouts (FAILS AT H7/H9, by 0.04 to 0.16 dex). **K3 (delta_b alone) is no longer killed**: no gated row fails in M1 and M2 on both footings (every normalisation), and in N1 on canonical by 0.005 dex (alt still fails by 0.13); in N2 it still fails, by 0.05 dex. K4 still fails, one row earlier (H5 instead of H6) in N2 and at the central and high gas normalisations. The seven keys that read no layout field are unchanged, windows included. |
| shell code N1 against FLD1 | **PASS**, bit for bit (667 rows of R_fold and R_ta, difference 0). |
| shell code N2 against GCR1 | **FAIL as frozen**: 4.6 % against a 2 % line (r_ta agrees to 1e-12). Diagnostic (A2): with GCR1's own step sequence the copy is bit-identical; the production runs' extra snapshot stops add 87 steps and move the multi-stream mass profile by 0.9 % at the median. N2's fields carry that noise. |
| parallel against serial | **PASS**: 12 formulas, identical. |

**What the calibration change means.** SLR2b killed K3 because, on the reference layout, a fixed overdensity sits
at the same fraction of R_fold at every epoch. On native fields that is no longer so. Measured hot-gas halos at
z 0.3 are extended (delta_b about 30 to 260 at the KiDS edge), while infalling gas at z 2.2-2.8 is thin, so a plain
threshold already puts the surface outside 1.0 R_fold late and inside 0.72 R_fold early. Three consequences:
1. NED2's design constraint "the key must not be self-similar" holds for the orbit count (K2-N dies everywhere) but
   not for the overdensity once the gas is native or measured.
2. Mechanism 1's time factor is then needed only in N2 and on alt in N1. Its survival is not evidence for the factor.
3. K3 itself comes back as a candidate in three brackets. SLR2b treated it as an open key (its explicit time is in
   delta_b), so this matters under the strict reading too. It was not re-audited here beyond these rows.

## 4. The re-grade (formulas with a non-empty window on both footings)

| layout | of the 62 (NED2's audit standard) | of the 130 (same standard) | of the 130 (frozen gates, fine grid, one field) |
|---|---|---|---|
| reference (K-REF) | 62 | 62 | 83 |
| N1 | 28 | 30 | 34 |
| N2 | 27 | 29 | 34 |
| M1 low / central / high | 27 / 17 / 17 | 29 / 19 / 19 | 33 / 23 / 22 |
| M2 low / central / high | 26 / 25 / 25 | 28 / 27 / 27 | 32 / 31 / 31 |
| reported: N1 from z 30, N2 from z 30 | 27, 26 | 29, 28 | 34, 33 |
| reported: kernel 0.05, 0.2 (N1; N2) | 28, 28; 27, 26 | 30, 30; 29, 28 | 34, 36; 33, 34 |

- Of the 62 that lose their window, most fail the RC100 row (26 of 34 in N1; 26 of 35 in N2); with measured gas on N1
  the forest-against-KiDS pair takes over (33 of 43 at the central normalisation).
- Windows of the 25, over every footing and bracket: median 0.3 dex, largest 1.1; 18 of 200 are a single grid point.

**The simplest members, window for log10 X_c (canonical / alt):**

| layout | db^2 / rb (mechanism 1) | No^2 / rb (mechanism 2) | No^3 / rb (what is left of mechanism 2) |
|---|---|---|---|
| reference | [2.46, 2.76] / [2.62, 2.92] | [-1.76, -1.46] / [-1.57, -1.27] | [-1.01, -0.91] / [-0.91, -0.81] |
| N1 | [0.86, 0.96] / [1.02, 1.12] | none (RC100) | [-1.68, -1.38] / [-1.49, -1.19] |
| N2 | [1.16, 1.46] / [1.32, 1.52] | none (RC100) | [-1.27, -1.17] / [-1.09, -0.99] |
| M1 (any normalisation) | [0.86, 0.96] / [1.02, 1.12] | none | low only: [-1.70, -1.40] / [-1.51, -1.21] |
| M2 (any normalisation) | [1.16, 1.46] / [1.32, 1.52] | none | [-1.27, -1.17] / [-1.09, -0.99] |
| reported: N1, N2 from z 30 | [0.96, 1.26], [1.56, 1.96] (canonical) | none, none | [-1.66, -1.46], one point at -1.15 |

**R_set of db^2 / rb at the window's centre, canonical** (R_set / R_fold; lines: KiDS >= 1.004, forest <= 0.722,
RC100 >= 0.391 and 0.385):

| layout | KiDS z 0.3 (log M_b 10.75 / 10.9 / 11.0) | forest z 2.2 / 2.5 / 2.8 (10.0) | RC100 z 2.29 (10.19), z 2.45 (9.88) |
|---|---|---|---|
| reference | 1.78 / 1.78 / 1.78 (255-310 kpc) | 0.56 / 0.50 / 0.44 | 0.53 at NED2's proxy mass 10.45 |
| N1 | 2.83 / 2.83 / 2.83 (406-492 kpc) | 0.53 / 0.42 / 0.37 | 0.48, 0.44 |
| N2 | 1.75 / 1.68 / 1.67 (251-290 kpc) | 0.54 / 0.45 / 0.38 | 0.50, 0.47 |
| M1, M2 central | 3.00 (the grid's edge; 431-522 kpc) | as N1, as N2 | as N1, as N2 |

## 5. What to read from it

- **Mechanism 1 keeps a window, but the constant does not keep its value.** It moves by 1.3 to 1.7 dex between the
  reference and the native brackets: at the surface the infalling gas is 20 to 50 times thinner than the recipe's
  outer baryons. In N1 the threshold is delta_b >= 0.5 to 0.65 times (1+z)^3, that is 1.1 to 1.4 at z 0.3.
- **In N1 the window is two grid steps wide and sits at an edge.** Below, check C binds exactly: X_c >= 7.1 keeps the
  mean background stiff until z 0.25, and at the window's centre the mean universe itself goes soft at z 0.20. Above,
  the RC100 coverage binds. In N2 the mean background stays stiff until a = 1.13.
- **The standing region runs past turnaround at z 0.3** in N1 and with measured gas: 2.8 to 3.0 R_fold against a
  turnaround at about 2.0 R_fold. No gate here limits R_set from above at z 0.3, and the action has no standing state
  for a clock that is still expanding (FLD1's own finding). This is a mark against, not graded.
- **Mechanism 2 is mostly gone.** Its orbit count is now computed, not assumed; 21 or 22 of its 30 formulas lose
  their window, the simplest among them. One key remains, and in M1 only at the lowest gas normalisation.
- **N2 windows of 0.1 dex are at the level of N2's own numerical noise** (the failed check). db^2 / rb's N2 window is
  0.2 to 0.3 dex.

## 6. Not run, and out of scope

- **Not run:** the forest at flux level (the record's tool, FRZ6's build, reads the reference layout); SRH1's forest
  and lensing gates fed with R_set(z, M) (reference-built); native lines for the forest and KiDS (missing inputs in
  section 1). So H7/H9 here means: SRH1's two edges applied to the key's own native R_set.
- **Out of scope, restated:** health (no principal symbol for a dust term gated by rho_b, delta_b or an orbit field;
  explicit time breaks the shift symmetry), formation (whether a falling clock obeying the key comes to stand), W2,
  W3 and every T row. By the sheet every candidate is still PARTIAL (W1 ONLY).

## Disclosures

- A1 before any grade: one functional change in the engine copy (`core_diff_from_ned2.txt`, 14 lines), the density
  floor at empty radii, one density field for every standard. A2 post hoc: the failed N2 check and its diagnostic.
- My expectation before numbers: K-REF passes (it did); K3 and K2-N unchanged in N1 and N2 at 60 % (K3 changed in N1
  canonical, and in both M brackets, which I had not rated); mechanism 1 SURVIVES at 55 % (it does); mechanism 2
  FRAGILE at 45 % (by the frozen word it SURVIVES, on one key).
- Assumptions leaned on: gas rides the clock's shells with no shock, at every epoch in N1 and N2; HGE1's beta model
  is extrapolated beyond its 200 kpc aperture on the KiDS grids (the KiDS edge itself, 144-183 kpc, is inside it);
  the smoothing kernel; spherical, isolated collapse; R_fold stays FLD1's z_i 10 table, also under N2, whose own fold
  lies elsewhere; the RC100 row uses two galaxies, the two that bind SRH1's G2.
- The 2 % line of the N2 check was mine and too tight; the check is reported as failed, not re-drawn.
- No Lean. Nothing downloaded. Nothing committed.

## Reproduce (from this folder)

    nice -n 10 python3 ned3_shells.py     # 57 shell runs, 8 processes -> shells/, run_shells.txt
    nice -n 10 python3 ned3_run.py        # checks and re-grade, 8 processes -> ned3.out, ned3_results.json

## Files and compute

`FROZEN_CRITERIA.md`, `SEAL.md`, `AMENDMENT_A1.md`, `AMENDMENT_A2.md`; `ned3_shells.py` (N1, N2), `ned3_core.py`
(engine copy), `core_diff_from_ned2.txt`, `ned3_run.py`; `shells/` (57 files, 12 MB), `run_shells.txt`;
`ned3.out`, `run_ned3.txt`, `ned3_results.json`; `n2_step_sequence_check.json`.
Compute from the stage logs: shell runs 441 s wall on 8 processes (N1: 2,400 shells, up to 1.3 million steps a run);
checks and re-grade 272 s wall on 8 processes; the N2 diagnostic about 20 s. 12 MB written.

kappa = 1/2 FITTED; not theory closed. Adopts nothing. An audit of candidates, not a construction.
