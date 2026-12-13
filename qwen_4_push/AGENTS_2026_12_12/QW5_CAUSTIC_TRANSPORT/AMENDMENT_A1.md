# QW5_CAUSTIC_TRANSPORT — AMENDMENT A1 (pre-registration; no number exists yet)

Written and committed before any script, run output, Lean file or JSON exists in
`QW5_CAUSTIC_TRANSPORT/`. It changes one threshold of `FROZEN_CRITERIA.md` section 3 that
is arithmetically unattainable, and changes no claim, no statement, no word and no scope.

## What is amended

**P4(b), the one-shell band fit.** Frozen text: "`N_out(w)` fitted over
`w in [1e-3, 1e-1]` has exponent `-1 +- 0.02`".

The band density of one shell of mass `m` at radius `R` is, by D8 and by definition,

    N_out(w) = m / V(w),   V(w) = (4 pi/3) R^3 ((1+w)^3 - 1) = (4 pi/3) R^3 (3w + 3w^2 + w^3).

`N_out` is therefore not exactly proportional to `1/w`: the cubic term makes the secant
exponent over `[1e-3, 1e-1]` equal to `-log(V(1e-1)/V(1e-3))/log(100)`, which is
`-1.021` by the arithmetic of `V` alone. A threshold of `-1 +- 0.02` would therefore fail
on the correct formula: it is a mis-set threshold, not a result. This is the same class of
error the record already carries (QW5_G0B_POST D11), and it is caught here, before any
number exists, on arithmetic that is printed in the check itself.

## The amended check (still frozen before the fact)

P4(b) is split into two clauses, both arithmetically attainable and both about the same
statement:

- **P4(b1) — the exact law.** `N_out V(w)/m = 1` to machine precision for every tested
  `w`, and `N_out w 4 pi R^3/m = 3w/((1+w)^3 - 1) in [3/7, 1]` for every `w in (0,1]`
  (the exact inequality `(1+w)^3 - 1 >= 3w`, equality only at `w = 0`; `3/7` is the value
  at `w = 1`). Threshold: relative error `<= 1e-12`; the range `[3/7, 1]`.
- **P4(b2) — the local exponent.** The secant exponent of `N_out` between `w = 1e-3` and
  `w = 2e-3` (where the cubic term contributes `<= 2e-3` relative) must lie in
  `[-1.01, -0.99]`. The arithmetic of `V` gives `-1.0014`.

The measured global exponent over `[1e-3, 1e-1]` is additionally reported as a diagnostic
with no threshold (expected `-1.021`), so the divergence law is printed in both the exact
and the fitted form.

## What is unchanged

Every other check, threshold, twin, control, statement S1-S4, the scope of section 7 and
the words of section 6 stand exactly as frozen. In particular the verdict rule is
untouched: a FAIL of any P-check still triggers `OPEN (exact step)`.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
