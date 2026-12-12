# ELV1 -> DRV1 spine patch 7: S14b for the galaxy on R^3, and the uniform host

DRV1 or a later step applies this patch; ELV1 edits no DRV1 file. Source: `RESULT_A6.md`. Lean: library `ELV1`,
modules `Grow7`, `Hext7`, `Host7` (namespace `ELV1.D3`), on [propext, Classical.choice, Quot.sound]
(`elv1_a6_axioms.out`). Carl's decision (2026-12-11). Information only; changes no gate word. Patches 5 and 6 stand.

## 1. `SPINE.md` section 1, row S14b

Add to the R^3 clause:

> - Health on R^3 without a gap (any time-independent C^1 medium with K >= k0 > 0, G >= 0): no growing mode.
>   m(t) = int psi^2 obeys m(t) <= (m(0) + 2 E(0)/(k0 eps^2)) e^{eps t} for every eps > 0 on the window class
>   (`growth_bound_wave`), and exponential growth at rate lambda lasts at most 2 (m(0) + 8 E(0)/(k0 lambda^2))/(c lambda)
>   (`growth_time_bound`). WITNESSED for every T (`shift_mem`, `shift_ne_zero`). For the galaxy's `galG` the bound holds
>   given energy conservation (`growth_bound`, `growth_bound_galaxy`); conservation at the centre is OPEN (weak form).
> - Galaxy, exterior: int g1 psi^2/(4 r^3 log(r/rho)^2) <= int G_gal grad psi . grad psi for psi supported in r > rho
>   (`galaxy_exterior`; witnessed, `psiX_test`, `psiX_ne_zero`). A global weighted Hardy FAILS (A4).
> - Uniform host (constant K, positive definite G): integrated Morawetz PROVED by x = M y, G = M M^T:
>   int_0^T int bulk(phi) <= 2 max(2, 5K) |det M|^{-1} E_host(0) (`host_morawetz`, `host_factor`); WITNESSED
>   (`host_witness_mem`, `host_witness_ne_zero`).

In the Lean column add `ELV1.D3.growth_bound_wave`, `ELV1.D3.growth_time_bound`, `ELV1.D3.galaxy_exterior`,
`ELV1.D3.host_morawetz`, `ELV1.D3.host_factor`.

## 2. Gaps list and A22 checklist

- S14b (c) R^3, uniform host: "Morawetz OPEN (linear change of variables)" becomes PROVED.
- S14b (c) R^3, galaxy: replace "weighted Hardy OPEN" by: global weighted Hardy FAILS (A4); exterior log-Hardy PROVED;
  no growing mode PROVED given conservation; OPEN: conservation at the centre (weak form), local energy decay (a
  variable-medium multiplier for the anisotropic `galG`).
- Finite propagation speed stays a missing proof (patch 6).

## 3. Gates and counts

No gate word or count changes. S14b stays OPEN in the A22 tally: the galaxy's conservation at the centre and its
local energy decay are open.
