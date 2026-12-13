# QW5_G0B_POST — DEPARTURES (D1..D12)

Every departure below is stated with its reason and its consequence. No threshold, no
tolerance and no word of `FROZEN_CRITERIA.md` is changed after the fact; where a frozen
sentence could not be executed as written, the substitution taken is named here and in
the REPORT.

**D1 — the device cannot carry a continuation "exactly as frozen", and the substitution
was frozen before any number existed.** `FROZEN_CRITERIA.md` section 1 states the reason
from CSD1's own header: (i) each shell is accelerated with its own Lagrangian enclosed
charge `MX_i`, and (ii) the fold is a reflecting wall at `max(1.2 sqrt(G m/a0), 0.3 kpc)`
with `m = MX_i - (4 pi/3) nbar r^3`. The multi-stream continuation is the opposite
statement (position-only `Q_tot(r)`; crossing is an ordinary event). The substitutions
S1/S2/S3 were therefore fixed in the criteria file, committed alone at `394e65db34`,
before any script, run or number of this lane existed.

**D2 — the pressure switch-on time.** The 2400-shell device has no single `tau*` (its
crossings start early and repeat). QW5's `tau_on = 0.8 tau*_frozen` convention is carried
over literally: `t_on = 0.8 t_first`, with `t_first` the null arm's first label inversion
of the same footing and mass (read from `_scratch/run_B_*.json` and passed to the engine
as a fixed number). The pre-`t_on` trajectory is therefore the frozen one by construction.
`t_first` = 0.65159 / 0.65163 (log M_b 9), 0.59587 / 0.59591 (10.45), 0.58162 / 0.58166
(11.5) in the device's time unit (x 0.977792 Gyr), canonical / alt.

**D3 — the pressure force is evaluated on the sorted radii.** After the first label
inversion the shell array is no longer radially ordered, and the two-cell pressure stencil
is undefined on an unordered array (the engine's `pforce` returned identically zero while
the array stayed inverted). The arm therefore sorts the radii, computes the stencil on the
sorted list and maps the result back to the labels — the standard shell-crossing sort of a
Lagrangian hydro scheme, and the same "position is what matters" statement as S1. QW5's
local engine did not need this because it switched the pressure on before its first
crossing; the device crosses repeatedly from `t_first` on. Consequence: the pressure arm
is "the frozen force + the QW5 pressure on sorted positions", not a byte-copy of QW5's
implementation.

**D4 — the accounting surface is the record's own R_3(t), read-only.** The continuation
has no third caustic of its own: in the wall-off arms there are no wall hits at all
(`R_k = 0` for every k), and in the wall-kept arms `R_3` is the arm's own bounce radius,
not the record's. `FROZEN_CRITERIA.md` section 2 therefore fixes the surface as CSD1's
`R_3(t)` interpolated from the stored run of the same footing and mass, and the
measurement is "the record's own boundary, the continued flow". A continuation-derived
surface (QW5's named fold-tracking zero of `min_lambda J`) is NOT used; it remains the
named open step. Consequence: the remeasured `D_3` is comparable to QW4's 0.08570/0.07770
by construction, and it is not a new caustic statistic.

**D5 — the direct log10 M_b = 10.75 runs are withdrawn.** `FROZEN_CRITERIA.md` section 2
promised a direct 10.75 run as an interpolation check. The record has no 2400-shell S-cos
run at 10.75 (its grid is 9 / 10.45 / 11.5 only), so there is no read-only `R_3(t)` surface
at that mass and the direct runs cannot be accounted at the record's boundary. They were
not graded and no number in the REPORT depends on them; the frozen benchmark is the same
bilinear interpolation QW4 used. This is a withdrawal, not a substitution: nothing was
invented to replace the missing surface.

**D6 — the interpolation floor of the prescribed surface.** In the null arm the extension
column `Dext` (at the interpolated `R_3(t)`) differs from the device's own `D_k3` by at
most `3.1e-4` absolute at log M_b 10.45 (0.4 % relative), because `R_3(t)` is linearly
interpolated between the 0.02 Gyr outputs. This is the resolution of the prescribed
surface and it lies well below the frozen 5 % MOVED band; it is reported as the measured
floor, not waived.

**D7 — the wall-off arms terminate at log M_b = 9.** Both `MS` (exact rank charge, no
reflection) and `MSC` (CIC charge, no reflection) stop at `r_min < 1e-3 kpc`
(`NONFINITE_OR_RMIN`) at `t = 0.6938` (0.678 Gyr) for both footings, before the record's
`R_3(t)` exists (`R_3 = 0` until 0.8 Gyr). The reason is measured, not asserted: removing
the reflection removes the device's only regularization of `U(y) = a0 y/(a0 - |y|)` as
`y -> a0`, and the inner label edge falls through the centre. At 10.45 and 11.5 the same
arms complete. The benchmark at 10.75 therefore cannot be formed on those arms by the
frozen interpolation (the 9.0 cell is missing). No threshold is changed: the arms are
reported with the numbers they have, and the arms that complete all three cells carry the
P4/P5/P8 word.

**D8 — CIC versus the exact rank sum.** S1 freezes the exact rank sum `Q_tot(r)` as the
primary (it is the device's own counting convention). `MSC` runs the CIC-deposited variant
(QW5's own force representation) as a sensitivity. The exact rank's discrete self-charge
makes `y = G(Q_tot - mean)/r^2` singular as `r -> 0` for a single shell, which is one of the
reasons QW5 used CIC; the qualitative outcome is the same in both arms where they complete.

**D9 — no energy integral exists in the device.** The background is time dependent and the
point baryon is ramped; `U(y)` is not a potential in `r` alone. P9 is the rest-mass and
gravitational-work book of QW4's K8 (same `Phi_3/c^2` column, same residual rule), and no
"energy conservation" word is claimed for the 2400-shell device. The only conservation
statements made are the label charge (exact by construction), the surface identity (P3)
and the exact count ledger (P7).

**D10 — which arm carries the word.** The frozen criteria name `MS` the primary arm and
`MSW` the charge-bookkeeping isolator, and the pressure arm the second continuation. Since
`MS`/`MSC` cannot form the benchmark (D7), P4/P5/P8 are evaluated on every arm that
completes all three cells, all of them are printed side by side, and the word is the
MOVED/UNCHANGED outcome of those arms — never a pick of the most favourable one: the
largest movement and the smallest both appear in the table, and no arm reaches the target.

**D11 — the frozen slipped-sign discriminator misses by 0.0039 at one cell.** P3's twin
clause requires `I_old/Delta Q <= 0.65` in every cell. On the MSW arm at `log M_b = 11.5`,
alt, the slipped integral is **0.6539** — above the threshold by 0.0039. The corrected-sign
ratio at the same cell is 0.9754, inside `[0.75, 1.25]`, so the transport statement is not in
question: the threshold was calibrated on the device's own `R_3`, where QW4 measured
0.35-0.43, while at the prescribed surface that cell carries mixed-sign flow (median
`|v_out|/|Rdot_3|` = 1.68). The other three cells are marginal too (0.5344-0.6106). The
frozen threshold is NOT changed: the miss is reported, the twin is recorded as caught at 3
of 4 cells, and the verdict rule's OPEN is triggered by it. A re-frozen discriminator (0.70,
or a `|v_out|/|Rdot_3|`-aware rule) is a named open step in REPORT.md section 9.

**D12 — the analysis' verdict is mechanical.** `qw5_post_analyze.py` applies the frozen
rule literally: P3's slipped sub-clause fails at one cell and `MS`/`MSC` terminate before
`z = 0`, so it prints `OPEN (exact step)`. The report states the same word and prints the
substantive answers (UNCHANGED within 1.168 %, target FAIL, identity holds 0.935-1.002)
beside it, so that neither reading is hidden.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
