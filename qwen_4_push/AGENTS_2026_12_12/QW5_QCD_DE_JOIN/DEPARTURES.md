# QW5_QCD_DE_JOIN — DEPARTURES

Numbered, each with what was frozen, what happened, and why no gate word moves without the owner.
Criteria `FROZEN_CRITERIA.md` = commit **5f9dc38863**, committed alone before any script or number.

## D1 — the frozen C1 3-decimal targets are extrapolations of the record's 2-decimal table

Frozen (C1): "the pipeline's rho_DE(z) on the record's own CPL must give R = 1.0088 / 0.8622 /
0.7373 at z = 1 / 2 / 3 to 5e-4, i.e. the record's published 1.01 / 0.87 / 0.74."

Found: the exact CPL values (w0 = -0.752, wa = -0.86) are **1.008729 / 0.861978 / 0.737036**.
The residuals against the frozen targets are 7.1e-5 / 2.2e-4 / 2.6e-4 — all inside the frozen 5e-4,
so **C1 PASSES as frozen**. Two printing facts are recorded, neither of which moves anything:

- the record's §5.2 table prints **0.87** at z = 2 where its own template gives 0.861978 (which
  rounds to 0.86): a 0.01 difference in the second decimal, **0.004 dex** in `T = log10 R`;
- the frozen 0.7373 is 2.6e-4 above the exact 0.737036.

Handling: every word-bearing comparison (S2) is made against the **exact CPL curve**, not against
either the 2-decimal table or the 3-decimal target, so no clause depends on a rounding convention.
The record-text item (0.87 vs 0.86) is reported for the owner's correction dossier; this lane did
not edit any record file.

## D2 — the source text is truncated at Sec. IV.1

The untracked source `_external_data/qcd_de_2026/lee_et_al_2606.20036.md` ends mid-sentence in
Sec. IV.1 ("The constraints obtained using PP and D..."). **Not in the source:** the fitted
`Hbar`, the full-combination `Omega_m`, the `w(z)` figure values, the H_0 table rows for the other
dataset combinations, and every `Delta chi^2` / AIC / DIC / `ln B` number.

Handling, frozen before the run: the two word-bearing arms take the paper's **quoted** `Omega_m`
bracket (0.306 late-time, 0.373 CMB); the two info arms take the two ends of its quoted Eq. (10)
`Hbar` bracket (26, 53 km/s/Mpc) with `Omega_m` implied by the paper's own closure; no number the
source does not contain is quoted as the paper's. The consequence is named in REPORT §11 item 2:
the paper's fitted `Hbar` is the one number that would decide whether the central fit is A1
(R(3) = 0.5974) or A2 (R(3) = 0.6273).

## D3 — two frozen thresholds are generous, and one of them changes the word on one arm

Both were frozen on purpose; both are reported beside the frozen word, not instead of it.

1. **S1 (scale).** The frozen tolerance is `[2/3, 3/2] x [0.01, 0.02]`, i.e. the paper's own O(1)
   coefficient freedom. Under it, both footings PASS (`c_H_req = 0.021167` / `0.025580`). Under the
   **strict** reading (a flat universe needs `Omega_DE <= 1`, so the required `rho_DE(0)` fixes
   `Omega_m`), the alt footing needs `Omega_DE = 0.9900`, i.e. **`Omega_m = 0.0099`** — excluded by
   every BAO/CMB measurement either paper uses — and at the paper's fitted `Omega_m` the alt comes
   out **16-20 % short** (`0.8372` / `0.7958` of the alt level). The strict number is printed in
   `controls/controls.out`; the frozen word stands.
2. **S2b (z = 3).** The frozen 0.050 dex is the record's own design ceiling at `z_max = 2.5`
   (0.049 dex). Its `z_max = 3.5` ceiling is **0.074 dex**. Under the looser ceiling **A2 passes**
   (0.0700 dex) and the word would read SUPPLIES on A2 alone; A1 fails both (0.0912 dex). The
   frozen rule takes the WORSE arm, so the word is PARTIAL. The parent is given both readings.

## D4 — info rows added after the freeze (no threshold, no word)

Added, all marked INFO in the captures, none carrying a pass/fail: the per-arm closure rows
(`c_H(closure)`, `rho_DE(0)`, the `a0(0)` each arm supplies against both footings); the
paper-claim reproduction block (the crossing redshift per arm, the `Omega_m = 0.3251` that
reproduces the paper's z ~ 0.67, `rho_DE(0)^(1/4)` against the paper's (1.5-2.2)e-3 eV band);
`H(3)/H_0` against LambdaCDM and the `rho_DE(3)/rho_DE(0)` contrast; the `z = 0.5` row of S2; the
strict `Omega_DE` row and the alt-vs-`cH_0/Z` line in the checker. The frozen tables S1-S4 use
exactly the frozen parameters and thresholds.

## D5 — Eq. (23)'s "a d beta/dln a" is `a x d beta/dln a`, not `d beta/dln a`

The paper prints (Eq. 23) `a (d beta)/(d ln a) = beta (A_q - beta)/(A_q Delta z_q)` and uses
`d beta/dln a` (no leading `a`) in Eq. (20). These differ by `(1+z)`: with `a = 1/(1+z)` the
identity `a^2 (1+z)^2 = 1` gives `a x d beta/dln a = -d beta/dz`, while
`d beta/dln a = -(1+z) d beta/dz`. Implementing Eq. (23) directly as `d beta/dln a` would put a
`(1+z)` error — a factor 2 to 4 over the grid — into `w`. The lane implements both correctly and
**C9 verifies Eq. (23) against the numerical derivative to 4.9e-11**. Recorded because the
misreading is silent: it would have shifted `w(3)` by ~3 units while breaking no other check
(C3 compares two routes that would both have used the wrong derivative).

## D6 — implementation history: one real bug, caught by the frozen control before any number left

The first Eq. (20) transcription omitted the factor 3 in `8 pi G rho_t = 3 H_0^2 src`, so `w_B`
was wrong by up to 273x (arm A4, z = 3: -559.6 instead of -2.039). **C3 (the two w routes) failed
at that point and the run printed CONTROLS: FAIL**, so no word was produced from it. Fixed, then
the routes agree to 1.3e-14. Reported because it is exactly what a route-agreement control is for,
and because a lane that silently repaired it would have hidden a transcription risk in the source
reading.

## D7 — the alt level is numerically the `a0 = cH_0/Z` normalization

Printed in `controls/controls.out`: the alt level 1.1312e-10 equals `c H_0/Z` at
**H_0 = 67.40 km/s/Mpc** (at the paper's H_0 = 67.74 the `cH_0/Z` value is 1.136910e-10, 0.505 %
higher). This is an observation about the level only. The lane keeps the record's convention
(`A0ZB5_CRITERIA.md` sec. 0) that **both** footings carry the `sqrt(rho_DE(z))` shape with the
level per footing; a reading of the alt as "a0 proportional to cH" would instead make its shape
`H(z)` — the rival rising branch, `H(3)/H_0 = 4.4559` — and would make this join moot on that
footing. No word depends on this; it is flagged so the parent does not import a shape silently.

## D8 — no kill fired

The frozen INCOMPATIBLE triggers were: S1 fails on both footings, or S2a fails at both z = 1 and
z = 2 by more than 2x, or S2c fails (no decline). None fired. The word is PARTIAL on S2b alone.
No first kill is claimed and none is suppressed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
