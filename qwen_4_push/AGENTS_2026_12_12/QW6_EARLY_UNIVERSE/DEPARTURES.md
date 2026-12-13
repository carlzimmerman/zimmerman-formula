# QW6_EARLY_UNIVERSE — DEPARTURES

Lane QW6_EARLY_UNIVERSE, qwen_4_push wave 2026-12-12. Every departure from `FROZEN_CRITERIA.md`
(e79c94cc61) and every implementation defect found by the lane's own controls, with what was done and
what it does or does not change. Information only: adopts nothing, changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## D1 — frozen C8 was mis-scoped and is algebraically false; amended before the run

C8 as frozen asserted `min(mu_L, mu_M) <= mu_F <= max(mu_L, mu_M)` at **every** grid z. At z where the
join's own `R(z) > 1` (R(0.5) = 1.029293 canonical, 1.055878 CMB, 1.043960 box; R(1) = 1.015645 /
1.054851 / 1.055107) the mapping gives `x_F = x_M/R < x_M` and, since `nu` is strictly decreasing,
`mu_F > mu_M` — outside the bracket. The frozen clause contradicts the same criteria's section 2
("`1 <= mu_F <= mu_M` wherever `R <= 1`"). `FROZEN_CRITERIA_AMENDMENT_1.md` was written **before the
amended run**, is committed with the results, and replaces C8 by the scoped bracket (R <= 1, exact;
passes with excursion 0.0e+00) plus a new **C8b** (|mu_F - mu_M| <= 0.01 everywhere; derived bound
0.0068 from `|dnu/dlnx| <= 1/8` and `|ln R| <= 0.0544`; measured 0.00418). It moves no threshold that
carries a word and no number depends on C8 (C8 tests the mapping's algebra only). It was caught by the
first run's C8 FAIL before any verdict was issued.

## D2 — the first run mis-mapped D(z) to z: an index-ordering defect, caught by the controls

The first run built the output grid as `sorted(log(1/(1+z)) for z in Z_TABLE)` but then read it back by
position against `Z_TABLE`, which is ordered the other way. The result: `D(3)/D(0)` printed the value at
z = 0 (1.000000) and `f(0)` the value at z = 3 (0.9926). The lane's own frozen controls caught it
immediately — **C1 failed at 1.43 (bar 1e-4) and C10 failed (f(0) = 0.9926)** — and **no number was
reported from that run**. Fixed by carrying explicit `(N, z)` pairs (main script and the C1 helper);
the captures in this commit are from the fixed code. This is the controls doing their job, recorded
because it is the lane's first kill.

## D3 — numerical guards at the z = 1000 start

`beta(z)` overflows (`exp((1000-0.68)/0.82) = exp(1218)`) and `R(z)` underflows to 0 above z ~ 30, so
the framework's `x = cH/(a0 R)` divides by zero. Both were fixed **before any number was reported**:
`beta` uses the asymptotic `A_q exp(-t)` for `t > 700` (identical to 1e-300 there, and the join's
`beta(z)` at z <= 3 never takes that branch, `t <= 2.83`), and `x` returns `+inf` when `R <= 0`, which
gives `nu = 1` exactly — the physically correct limit `a0(z) -> 0`. C2 still reproduces the join's R(z)
to 0.0e+00 and C5 confirms solver convergence, so no probe number is touched.

## D4 — the f sigma8 normalisation convention

The frozen table holds `sigma8(0) = 0.811` **common** to all three cases, so every ratio is
sigma8-free (C9). L180/L181 instead rescale `sigma8(0)` by the growth ratio (their sigma8 is the boosted
one). The two conventions differ by the factor `sigma8_F/sigma8_L = 1.0097-1.0145` (R5). Consequences,
stated rather than hidden: the **F-vs-M** separation is identical in both conventions (F and M have the
same `mu(0)` and therefore the same `D(0)` exactly), so the lane word is unaffected; the **F-vs-L** size
is convention-dependent (common-sigma8: -0.06 to +1.48 %; L180 convention: +0.84 to +2.96 % in
f sigma8), and both are printed (R5). The frozen rule scores the common-sigma8 table only.

## D5 — the coupling mapping is a postulate, not a derivation

`mu = nu(cH/a0(z))` is the record's prescription (B) (L180 lines 2-4, 14), extended from constant a0 to
the join's a0(z). The record's **derived** linear-order statement is the opposite: L93/A93 gives
`G_eff = G` (cubic MOND operator, `c_s^2 = 0`), under which all three cases coincide — control C7
(worst difference exactly 0.0) and R4. Every word in the REPORT is therefore written
`PROVED MODULO prescription B`, and the lane does not claim the framework's actual linear-order
coupling is B.

## D6 — the alt footing's a0(z) is a shape statement at the alt level

The join's own F6 records that the alt footing cannot be supplied at any viable Omega_m (it needs
Omega_DE = 0.9900). This lane nevertheless runs both footings, because footings are never pooled and
the growth effect scales with the level; the alt column is the join's `R(z)` applied to
`a0(0) = 1.1312e-10`, i.e. a shape-level statement at the alt level, not a claim that the join
supplies that level.

## D7 — R2 covers the paper's 68 % box on the canonical arm's Omega_m only

The join scanned all 9 corners on both A1 and A2 (its section 7). R2 (info only) runs the 9 corners at
Omega_m = 0.306 (A1). The A2 envelope is a one-line extension, not run here; it can change no word
(R2's max S_M = 0.295 is already 3.4x below the bar).

## D8 — what the record holds for growth, and what is new here

Searched: `QW4_BOLTZ` and `QW5_BOLTZ2` carry C_l Boltzmann hierarchies, not D(z)/f sigma8;
`closure_2026_12_11/MMR1_missing_mass_ratio` carries no growth number;
`closure_2026_12_10/FDP1_field_depletion_cost` uses `sigma D(z)` only as the Tinker scaling variable
(its `D` column is a halo-model depletion, not a growth factor). The record's growth machinery is
therefore L93 (the LCDM identity) and L180/L181 (the constant-a0 Hubble-kernel growth ODE). **The
growth solver with a0(z) in the coupling is new in this lane**; it is anchored to the record by C6
(L180's own numbers to 1.8e-5), R5 (L180/L181's published f sigma8 shifts to ~0.1-0.2 percentage point in
their convention) and C1 (the textbook LambdaCDM integral to 9.1e-10).

## D9 — the radiation-era transfer is not modelled

The IC is the matter-era growing mode (`D = D' = a`) at z = 1000, where Omega_r/Omega_m = 0.31. The
radiation-era suppression is a multiplicative constant on D(z), identical for the three cases (mu = 1
there for all), so it cancels in every D(z)/D(0) and every ratio; C4 (start z = 1000 vs 3000) bounds the
residual at 6.9e-8. Absolute D(0) values are not used as observables; sigma8(0) is the normalisation.

## D10 — what COSMETIC does and does not mean

The frozen rule is asymmetric on purpose: COSMETIC requires S_M <= 1 on **all** six arm/footing
verdicts; LIVE requires one. The result is COSMETIC 6/6 — while S_L > 1 on 5 of 6 (up to 1.48). The
lane word answers the front's question (**does the time dependence do anything?**) and not the
different question (**does the framework differ from LCDM?**). The second is answered separately:
yes, at 1.0-1.5 sigma in f sigma8, entirely through the constant-a0 coupling. Anyone quoting
"COSMETIC" as "the framework is LCDM" would be misquoting the lane.

## D11 — z = 5 and z = 10 rows are information only

They are outside the frozen grid (z in {0, 0.5, 1, 2, 3}) and are printed in section 6 of the capture to
show the ceiling where the front's claim lives. They carry no word and are not in the D(z) table.

## D12 — the box arm's R(3) is quoted at the join's 3-dp precision

`R_box(3) = 0.729699` is the join's printed value (its section 7); this lane's independent computation
gives 0.7296989837, a difference of 1.6e-8 (C2 tolerance 1e-6). The quoted value is used in the frozen
arm definition and in the report, and the computed value is in the JSON.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
