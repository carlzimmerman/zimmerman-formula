# QW4_SYMCRIT_P — DEPARTURES

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## D1. A frozen script twin does not bite: the clock's T2 term is identically zero on the static class

`FROZEN_CRITERIA.md` T13 froze the script twin "M3 = drop the T2 (second-derivative) term from the clock
Euler-Lagrange operator". It does not bite: on the static class the T2 contribution is `d_0 d_1` of a
time-independent quantity, which is identically zero, so the clock expression is unchanged when it is dropped.
The frozen criteria were wrong on that row. It is reported as inert in `qw4_symcrit_MUTATE.py`
(`mutated_M3a_dropped_T2_INERT = TRUE`, printed) and replaced by M3b (the flux coefficient `N^2 R^2 p/B` changed
to `N^2 R^2 p/B^2`), which does bite (`mutated_M3b_wrong_flux_power = FALSE`). The control M3 passes. This is a
finding, not a failure: the clock equation has no second-derivative content on the static class.

## D2. Script twin M2 uses the general-chart component assignment, not the isotropic two-slot form

The frozen script twin "M2 = drop the angular term from the isotropic B projection" could not be reproduced inside
the standalone `qw4_symcrit_MUTATE.py` because the theta-theta projection there keeps `|sin(theta)|` and
`(sin^-2)^(1/2)` factors that sympy will not cancel symbolically without the chart-domain substitution. The
isotropic form IS verified exactly in the derivation of record (`qw4_symcrit_derive.py`, rows K5 and K6, both under
the domain `sin(theta) > 0`), and in Lean (`EBiso_proj`, `EBiso_naive_diff`, and the twin W2 with its control). The
standalone MUTATE script uses instead the general-chart component assignment (B equation called the angular
component, which fails; the correct rr assignment, which passes). Recorded so the parent is not misled about what
M2 tests.

## D3. The Lean layer is stated for the exact closed forms; `density_link` is a named step

`QW4_Symcrit_Defs.lean` defines the closed forms `lg3`, `pN0..pP1`, `EN..Ep`, `proj00/proj11/proj22/proj33p`,
`etau3`; `QW4_Symcrit_Main.lean` proves 57 theorems about them. The identity of those closed forms with
`BHS1.A6.Ldens` + `HIL1.LEH` on the areal chart, and the areal-chart Ricci/Einstein closed forms behind `proj*`, is
established exactly by `qw4_symcrit_derive.py` (K0/K2 rows) but is NOT Lean-certified in this run. It is named
`density_link` and reported as PROVED MODULO it (REPORT section "Word"). No theorem is left as `sorry`: the Lean
files contain none, and the missing step is simply absent from the build and named in the report. The
differentiation-under-the-integral statement (`Sred_variation`) and the pointwise chain rule (`var_*3`) are OPEN as
the criteria anticipated in T4/§5.

## D4. `Ep_iff_pstar` in Lean is stated as `Ep = 0 <=> SRA1's P-equation form`

The frozen name `Ep_iff_pstar` is carried in Lean as `Ep_iff_Peq`: `Ep = 0` iff `N'/N - a0 K p/(a0 - K p/B) = 0`
(p > 0). The final identification of that form with `p = pstar a0 K N N' B` is SRA1's `P_eq_iff`, proved in that
lane; it is not re-proved here because `SRA1_Legendre.lean` (where `P_eq_iff` lives) is outside the frozen import
closure (`SRA1_Defs` only). `qw4_symcrit_derive.py` K8 states the identification and it is exact.

## D5. The Lean closed-form transcriptions are script-generated

The closed-form definitions in `QW4_Symcrit_Defs.lean` are emitted by `qw4_symcrit_derive.py` into
`_scratch/lean_defs.txt` and pasted verbatim (not hand-typed). `_scratch/` is not committed; the derivation script
is, and rerunning it regenerates the same text. A reader can therefore check the definitions against the script's
own differentiation.

## D6. No footing, no gate word, no adoption

Nothing here touches a0, 5.41, L*, kappa, a gate word or a footing. No record file was edited (anchors: 59 record
sources unchanged before/after). No sibling lane's folder was read for results or modified; the two lanes named in
the brief (SRA1, TPS1) were read only.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
