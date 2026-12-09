# NOGO2 definitions — T, M, R, and where each comes from

Written **after** the scripts, as a formalisation of definitions the lanes already use. This
is **not** a preregistration and must not be cited as one. Every definition below is taken
from a committed lane; the only new thing is that the three are put in one place so the
theorem can be stated over them.

## T — tide-keyed

*Definition.* The screen's key is built from second derivatives `D D χ` of the field: any of
`tr D D χ`, the traceless part `D D χ − (1/3)tr(D D χ)I`, or a scalar function of them
(including `T = 2GM/r³` in the spherical case and `sqrt(2/3 H:H) + T_host` in the GQUMOND
writing).

*Why it is a desideratum.* `closure_2026_12_08/GQS1_gqumond_screen_matter_stability/RESULT.md`,
"What this means (information) → Possible escapes": "**A key built from the traceless (tidal)
part of H only, so that local density does not switch the screen.**" A tide key is the
record's own route out of the cold-sheet instability of Theorem 2.

*Where the failure is recorded.* `closure_2026_12_08/GMA1_c5_shell_global_modes/RESULT.md`:
"Any C^2 monotone screen on a key built from D D chi therefore gives C5 a negative-norm
direction. This includes TSS1's smooth family and wide steps."

*Note on readings.* A key on the **trace** `tr D D χ = 4πGρ` is *not* tide-keyed in this
sense; it is the density key of Theorem 2. The two are different members of the same family
of second-derivative keys, and they fail in different ways — which is the pincer.

## M — matter-stable

*Definition.* Both of:

1. **no ghost**: the quadratic form in the field perturbations of the coupled system has no
   negative-norm direction on the screened background (GMA1's `R_T > 0`, GQS1's `N > 0` /
   `c*_i² > 0` signs, SFR1's pencil positivity);
2. **no growth in any recorded medium**: the linear growth rate in each of
   * M1 — 10 K dense core, `ρ = T*/(4πG)`, `L = 0.1 pc`, sphere / filament / **sheet**
     geometries, `n_H2 ≈ 5e2–3e4 cm^-3`;
   * M2 — the 15 kAU shell around a 1.5 M_sun pair;
   * M3 — the Solar System at the screen's half point;
   * M4 — globular-cluster Plummer cores (P-dense and P-loose)

   is at or below the free-fall / dynamical rate (`t_g ≥ t_dyn`).

*Source.* `closure_2026_12_08/GQS1_gqumond_screen_matter_stability/RESULT.md` §(b),
media M1–M4, and its "Word: UNSTABLE IN M1 (sheet), everything else stabilised".

*Why the sheet is load-bearing.* It is the only recorded medium with a **rank-one** field
Hessian (`q = 1`), and rank-one is exactly the case where the trace key's second variation is
positive at every temperature (Theorem 2). Dropping the sheet from the medium list would
make the trace-keyed soft screen "matter-stable" on the rest — and that is precisely why the
sheet cannot be dropped: it is ordinary star-forming gas, at the density where the screen's
own key reaches `T*` (`GQS1` erratum: `n_H2` about 7,600–10,700 cm^-3, "an ordinary
molecular-cloud core or filament density").

## R — reaching kAU

*Definition.* For a 1 M_sun star, the screen's half-point sits at

```
r_s ≥ 1 kAU,   equivalently   r_s ≥ r_M/3,
r_M = sqrt(G M_sun / a0) = 7,960.5 AU (canonical) / 7,241.3 AU (alt).
```

*Why `r_M/3`.* `closure_2026_12_03/ARA3_action_search_all_gates/redteam/LOCK_ESCAPES.md` §3:
the Sun's `Q2` is made by the `l = 2` phantom at `r ~ r_M`, "dominated by its inner edge,
`r ~ r_M`", and `ARA2`'s |Q2| = `0.406 a0/r_M` at 1.778e-10. `LOCK_ESCAPES` A3/P2 and
`complete_theory_2026_11_04/CT2_local_gravity/CT2_REPORT.md` step 2 put the generating region
at `0.3–3 r_M`; screening it requires the transition at or inside `r_M/3`. `1 kAU` is the
loose version of the same statement, and the two agree to a factor 2.65 (canonical).

*The line.* Park et al. 2026, `Q2 = (1.6 ± 1.8)e-27 s^-2`, bound `|Q2| ≤ 5.2e-27 s^-2`
(`LOCK_ESCAPES` §1, A9). `HSK1` row (c) gives `Q2 = 3.50 × Hees` at every converged point on
canonical and `3.81 ×` on alt — i.e. the requirement is a **6.13 ×** suppression
(canonical) / **6.88 ×** (alt), or **6.12 ×** in `L0` (0.3674 against an allowed 0.06).

## The pair structure

`{T, M}` and `{M, R}` are the two pairs that are empty on the record. `{T, R}` is realised by
the C5 tide screen and `{M}` alone by HSK-A. That is the content of the ledger in
`REPORT.md` §5 and of `NOGO2.lean`'s `ledger_max_two` / `ledger_attains_two` /
`ledger_one_matter_stable`.

## What these definitions deliberately exclude

* A key built from anything other than A7's three classes (a stress tensor, a torsion, a
  species-dependent coupling). No lane has one; excluding them by definition would be
  circular, so the theorem is stated **over the recorded families** and §6C says so.
* "Matter-stable" is *linear*. GQS1's scope is linear, frozen-coefficient, WKB at `kL = 10`;
  a non-linear stabilisation mechanism is not covered by any lane and is not excluded here.
* "Reaching kAU" is a statement about the half-point of `S` in a **static spherical** halo of
  one star. The two-body and moving-system complications are `LOCK_ESCAPES` A2/A8 and are
  not addressed.
