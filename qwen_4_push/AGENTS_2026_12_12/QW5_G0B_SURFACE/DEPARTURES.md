# QW5_G0B_SURFACE — DEPARTURES (D1..D15)

Every departure below is stated with its reason and its consequence. No threshold, no
tolerance and no word of `FROZEN_CRITERIA.md` is changed after the fact; where a frozen
sentence could not be executed as written, the substitution taken is named here and in
the REPORT.

**D1 — the device cannot carry a continuation "exactly as frozen"; the substitution is
inherited, not made here.** CSD1's own header states that behind the fold each shell keeps
its Lagrangian enclosed charge and that the central reflection is FLD1's device. The
continuation is the opposite statement (position-only `Q_tot(r)`; crossing is an ordinary
event). QW5_G0B_POST froze S1/S2 before any number (`394e65db34`); this lane uses them
unchanged (`ARM = MS`): S1 exact rank enclosed charge in the force and wall radius, S2
reflection disabled and `r < 0` mirrored to `-r` with `v -> -v`. Nothing else about the
device changes.

**D2 — the `R_ta` cut, and the S-b sensitivity not reported by radius.** The frozen
surface is the outermost fold point of the turned-around material (`r <= R_ta`, FLD1's
own `v <= 0` column). The unbound Hubble flow outside `R_ta` carries many label-map folds
(measured: `nfold_all` vs `nfold_rta`; e.g. 485 vs 1 at `z = 0.3`, 501 vs 1 at `z = 0`
for canonical 10.45). FROZEN_CRITERIA section 2 listed S-b as "the outermost fold point
with no `R_ta` cut"; the engine stores the *count* of those folds but not their radii, so
S-b is not reported as a radius. It is characterised by `nfold_all` and by the fixed
300 kpc read instead. No threshold or word changes.

**D3 — the contact radius at the formation zero is not stored.** The engine records the
bracket times and values, the argmin cells at both ends and the formation time; it does
not store the shell positions at the zero, so `R_f(t_f)` is not printed. The formation is
reported by `t_f`, the pair (label 0, cell 0) and the bracket; the first measured surface
radius (2.74 kpc at the first post-formation output of canonical 10.45) is printed. No
graded number depends on the contact radius.

**D4 — the benchmark is direct; the record comparison is not available at 10.75.** The
record has no stored `R_3(t)` at `log10 M_b = 10.75` (CSD1's grid is 9 / 10.45 / 11.5), so
the derived-versus-record comparison (P8) is at 10.45 and 11.5 only. The benchmark itself
needs no record surface — that is the point of the lane — so `D_3` at 10.75 is a direct
run, not an interpolation. This is QW5_G0B_POST's D5 resolved for the derived surface
only; it does not supply a record surface at 10.75.

**D5 — `D` at the fold surface is resolution-limited.** At the benchmark the derived
surface is the inner material edge; `Q(R_fold)` is the mass of the **one shell** sitting
on the caustic (5.5125e8 Msun canonical / 5.5555e8 alt at `N = 2400`; the next shell is at
20+ kpc). The continuum enclosed mass inside the inner edge is zero, so the value scales
with the label resolution (`Q ~ dM ~ 1/N` at fixed geometry) and is not a converged
delivery. It is reported as the `N = 2400` measured number, not rounded up to a physical
statistic. REPORT section 4 and open step 1.

**D6 — the derived surface is a single oscillating caustic shell, and the benchmark is one
phase.** Over `z = 0.20-0.55` the surface alternates between the core's outer caustic
(~15-26 kpc) and the infalling inner shell near pericentre (~1-9 kpc), and `D` at it
ranges 0.00446-1.03431 canonical / 0.00402-0.90857 alt (medians 0.00809 / 0.00789). The
frozen benchmark `z = 0.3` samples one phase per footing; the canonical 0.09353 and the
alt 0.00419 are those two phases. No phase-averaged value is substituted for the frozen
benchmark; the range and median are printed beside it (REPORT section 4).

**D7 — P5/P6/P9 are trivially satisfied at the derived surface.** At the fold surface
`C_law/M_b = 0.1048` canonical / `2.3563` alt, both below `X = 5.41`, so
`1 - X/(C_law/M_b)` and `Q_req = C_law - X M_b` are **negative** (-50.62 / -1.296 and
-2.9833e11 / -1.7172e11). A negative "required" value is passed by any positive delivery;
P5/P6/P9 are printed as PASS for bookkeeping only and are not evidence of delivery. The
frozen target P4 is FAIL.

**D8 — the band transport identity fails at the caustic; that outcome was frozen before
the fact.** P10's corrected ratios are 4788.6, -14314.8, -2659.3, 5775.9, -3511.2,
-21768.7 (slipped mirrored). The `w = 0.05` band around a fold surface is empty or carries
passing streams; the identity's smooth-field premise does not hold there.
FROZEN_CRITERIA section 6 fixed this reporting rule in advance: P10 gets its own word,
the exact count ledger (P7) carries conservation, and QW4's identity at the record's `R_3`
is not re-read. The exact discrete content closes to 1.4e-14.

**D9 — the `log M_b = 9` cells terminate at the formation zero.** Both footings stop at
`NONFINITE_OR_RMIN` at the same step as the first fold (468 / 471 steps, `r_min < 1e-3`
kpc), so there is no post-formation output and no surface at `z = 0.3`. They are not
graded surface cells. Unlike QW5_G0B_POST's D7, this does not break the benchmark: the
benchmark is the direct 10.75 run, which completes on both footings.

**D10 — S-a (innermost fold) is not separately accounted.** At the benchmark outputs the
multiplicity is 1, so the innermost fold *is* the primary surface; at early outputs the
multiplicity reaches 3-13 and the engine stores the count and the outermost radius but not
`Q` at the innermost radius. S-a is therefore reported as "identical to primary where
`nfold = 1`" plus the multiplicity series, not as a separate delivery number.

**D11 — the null-arm brackets switch argmin; the graded MS cells do not.** In three of
the six B cells the argmin cell at the two bracket ends differs (`i0 != i1`, e.g. 1593 ->
0 at canonical 10.45) because the frozen device's lower envelope switches from the outer
material to the inner edge. B is the P1 control only and is not graded for P2. All six
graded MS cells have `i0 = i1 = 0`: one cell's crossing, the scoped uniqueness claimed.

**D12 — the 72-column reproduction embeds CSD1's accounting; the mutate path is not
reproduced.** The engine's `csd_extra` reproduces CSD1's own per-caustic accounting
(verbatim logic, `rcount = r`) so the null arm is comparable column for column; the
`--mutate lagr` variant of `csd1_shells.py` is not reproduced or used. P1 is on the six
non-mutate stored runs.

**D13 — the formation time is a device-time value, not a converged physical time.** The
bracket is one adaptive step wide (`dt ~ 1e-7` of the device time unit at the crossing);
QW5_FORMATION_CONT's finding that the stop time is convention-dependent carries over. No
graded number depends on `t_f`: the delivery is measured at `z = 0.3`. `t_f` is reported
as the event time only.

**D14 — the run table's B-arm `Df` values are diagnostics, not continuation numbers.** The
frozen device also has label-map folds (at its wall), so the same extractor returns a
surface for B (e.g. `R_fold = 114.83 kpc`, `D = 0.08322` at canonical 10.45, `z = 0.3`);
they are printed for context only. The lane's surface claims are the MS arm's.

**D15 — no Lean; numeric lane.** No formalisation is claimed; the arithmetic and the
bookkeeping are the committed Python only.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
