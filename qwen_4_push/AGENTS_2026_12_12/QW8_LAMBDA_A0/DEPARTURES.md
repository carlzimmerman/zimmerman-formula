# QW8_LAMBDA_A0 — DEPARTURES

Every deviation from `FROZEN_CRITERIA.md` (committed alone, `a8ac14e752`), with what moved
and what did not. No threshold, target or word moved after the criteria commit; no file was
deleted.

**D1 — A3's reference row and the "count equals 1/2" gate.** The frozen table listed the
fitted value in use (`a0 = cH/Z`, kappa = 1/2) as its last row and the gate said "the
number of census entries equal to 1/2 is 0". Read literally the two contradict each other
(the reference row is 1/2 by definition). Resolved as: the five CONSTRUCTIONS are the
census; the fitted value is a REFERENCE row, excluded from the count and labelled as such
in `qw8_p1.py` and in the results JSON (`A3.reference`). Count among constructions = 0.
No threshold moved; the substance of the gate is unchanged.

**D2 — first-run captures not preserved (disclosed).** `qw8_p1.py`'s first capture was
overwritten during fix-forward. Its three failures were script bugs, not criteria
failures: (i) a symbol-substitution error in A2 (the n = 2 identity was tested against a
free symbol `y` rather than the substituted value); (ii) the reference row counted in A3
(see D1); (iii) an mpmath `c` leaking into the A4 sympy block, turning exact identities
into floats. Each was fixed at the source; no threshold, target or word changed. Unlike
the record's append-only habit, the first capture is NOT on disk — this is a deviation
from that habit and is recorded here rather than hidden.

**D3 — the bracket root was computed, not frozen.** The criteria froze H1 (Form B interior,
n = 2 outside) and deliberately froze NO numeric bracket root. The run returned the exact
`a2_IL(n) = (n^2 - 5n + 5)/4`, whose positivity boundary is `(5 - sqrt5)/2 = 1.381966011`
(and `3.618033989` on the unphysical side). A preliminary hand estimate of `n < 3/2` was
never written into the criteria and is withdrawn; the exact root is what the report quotes.

**D4 — the slow-tail kernel's argument.** `KAP1` L18 writes the second kernel as
`mu(x) = 1 - 1/sqrt(1+2x)`. The lane reads `x = g/a0`, the interpolating-function argument —
the only reading under which `mu -> x` in the deep field and the kernel is a MOND kernel at
all. No other change to the record's kernel.

**D5 — c_s^2 is a NAMED PREMISE, and the conclusion is robust to it.** The frozen criteria
fix `c_s^2(p) = 1/(eta^2 W''(p))` from the record's own V8 quadratic form
(`d^2F = int[k_u^2/(eta^2 u^2) + W'' k^2/u^2]`). The record's static action carries no
time-kinetic term for the carrier (non-propagating at gamma = 0, `L*` fitted), so a
propagation speed is not *derived* anywhere in the record. The verdict "B-BLIND" is robust
to the reading because for every capacity member `W'' = 1/(1-np)^2 >= 1` on the whole
domain, so `c_s^2 <= 1/eta^2 <= 1` for any `eta >= 1`; the eta = 1 case is reported
separately as the saturating control (`c_s^2 = 1` at `p = 0`, not a violation).

**D6 — the record's "8.5 %" is not reproduced at this register (finding, not adjustment).**
`k03` prints the reduced-GH alternative as "8.5 % (0.036 dex) from 1/2". The lane's exact
chain gives `1 - Z/(4 pi * 1/2) = 1 - 0.460658866/0.5 = 7.868 %` (0.0341 dex). The
difference is small but real and is reported; neither number is adjusted and no claim rests
on it.

**D7 — twins file layout.** The criteria list `twins/` and `twins/controls/`. A first draft
was a single combined runner `twins/twins.py`; it was superseded before commit by
`twins/qw8_twins.py` (8 twins) and `twins/controls/qw8_controls.py` (7 controls), run
together by `qw8_twins.sh` into `qw8_twins.out`. The draft was MOVED to `_scratch/`
(untracked), not deleted.

**D8 — what A2 derives and what it cites.** A2 derives the coefficient and the law form
FROM the record's balance functional `g_eff = sqrt(a^2+c^2H^2)-cH`, exactly. It does NOT
re-derive that functional from Unruh–DeWitt thermodynamics; that derivation is Milgrom 1999
Eqs. 6-8, CITED via `STANDING.md` L538-L543, whose Eq. (9) identity is what the lane checks
symbolically. Scope: the coefficient theorem is conditional on the functional form, which is
the record's own instance of the "single-scale horizon action" mechanism.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
