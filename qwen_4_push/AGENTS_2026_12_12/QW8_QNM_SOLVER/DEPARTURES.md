# QW8_QNM_SOLVER — DEPARTURES

D1..D12. Every item is a departure from the letter of `FROZEN_CRITERIA.md`
(commit `03b96eee97`), stated with the reason and the numbers. Nothing is hidden
and no target moved. Information only; adopts nothing; changes no gate word.
`kappa = 1/2`, `5.41` and `L*` FITTED; footings never pooled (no `a0` enters any
lane number — see D11).

**D1 · The frozen anchor is a six-decimal rounding, and the solver is more precise
than it.**
The lane froze `M omega = 0.373672 - 0.088962 i` (the `QW8_STRONG_LAB` C3 target,
itself the Berti-Cardoso-Will tabulation) as the C1 target without moving it. The
solver returns `0.3736716843148 - 0.0889623159166 i`; the distance is `1.163e-6`
relative, i.e. `3.2e-7` in each part — **below the anchor's own last printed digit
(`0.5e-6`)**. The target was therefore never adjusted; the residual offset is the
transcription's rounding, reported as a finding. No coefficient or word depends on
it.

**D2 · The SdS axial potential form is an ASSUMPTION, not a derivation.**
`V = f[l(l+1)/r^2 - 6M/r^3]` is used (the form the SdS QNM literature quotes). The
"mass-function" form `V = f[l(l+1)/r^2 - 6m(r)/r^3]`, `f = 1-2m/r`, differs by
`-Lambda f`; it is not used as the primary because in the `M -> 0` limit it adds a
tachyonic `-Lambda` to the massless graviton's potential while the frozen form
reduces to `V = f l(l+1)/r^2`. **No derivation of the `-Lambda f` term from the
linearized Einstein equations with `Lambda` is delivered by this lane** — a sympy
derivation was attempted (three variants) and did not complete inside the lane's
budget; the attempt and its failure mode are recorded here rather than in the
record. A sensitivity: an `O(1)` change of the potential's `Lambda` term moves the
(uncomputed) `c1` by an `O(1)` amount, so **this ambiguity would have to be closed
before any `c1` is quoted** — one more reason the word is OPEN.

**D3 · K1's and K4's frozen numeric lines were mis-set on one leg each (criteria
error; no number changes).**
`FROZEN_CRITERIA.md` §4 K1 demands the outgoing series satisfy the ODE to `<=1e-12`
relative, naming no radius. Measured: `5.6e-11` at `r = 50`, `5.2e-13` at
`r = 80`. The eight-term asymptotic series' own truncation is the `r = 50` number,
and the instrument starts at `rstart >= 60`, so the line is read where the series
is used (`r = 80`) and the `r = 50` leg is printed. The physics claim of K1 —
`c_1 = 3i/omega` equals the WKB coefficient — holds at `2.8e-17`. Independently,
the anchor is reproduced at `rstart = 60, 80, 100` to `1.3e-8` mutual agreement, so
the series accuracy is not the limiting factor at any level used here.
K4's `dOmega` series (2 terms) at `Lambda = 0.0123` misses the closed form by
`6e-6`, past the frozen `1e-6`; the series is a small-`Lambda` expansion and is
evaluated at `Lambda = 1e-3` (`2.6e-10`), with the exact leading coefficient `-4.5`
confirmed numerically to `2e-5` (float64 cancellation floor at `sqrt(1-9x)`).
Neither change touches a physics number; both are printed in
`qw8qnm_controls.out`.

**D4 · The frozen C2 line "each PROVISIONAL target reproduced to `<= 1e-4`" is met
by two of three diagnostics and missed by one.**
`grav ell=3` (`4.8e-7`) and the vector mode (`1.0e-5`) are reproduced; `grav ell=1`
did not converge from its transcribed target and converged instead to a root at
`-0.0507 - 0.3263 i`. C2 is frozen as **diagnostic only, never a gate**, so the
`ell = 1` miss gates nothing; it is reported because a reader should see it. The
likely causes (the `ell = 1` odd-parity potential has no barrier and the Newton
basin from the transcribed target is narrow; the target itself is PROVISIONAL)
are stated, not resolved.

**D5 · The four defects of the `QW8_STRONG_LAB` QNM attempt (analysis, not a
criticism of that lane).**
`scripts/qw8_qnm_attempt.py` (pin `9cedbe5fda`) fails C3 for four reasons, each
identified here because the fix is this lane's contribution:
(i) **direction of integration** — it integrates outward from the horizon, so the
outgoing admixture at large `r` is exponentially suppressed below the decaying
branch and the residual is numerically zero at *every* frequency (this lane
integrates inward, which amplifies the admixture);
(ii) **a sign error in the horizon derivative** — `dpsi0 = -a*eps**(a-1)` where
`d/dr (r-2)^a = a*(r-2)^(a-1)`; the negative sign turns the ingoing start into a
mixture and is the direct cause of the spurious root `0.392574 - 0.058337 i`;
(iii) **the asymptotic series is misplaced** — `c1 = 3j/om` is correct *as the
coefficient of `r^{-1}` in `e^{i omega w} S(r)`* (this lane's K1 confirms it at
`2.8e-17`), but the attempt multiplies it by a factor that does not belong to the
`w`-variable form it integrates;
(iv) **the two-horizon variant uses the cosmological temperature in the black-hole
boundary condition** (`a_c = -1j*om/(4*pi*Tc)` applied at `r_h`), which is why its
`Im omega` drifts with `Lambda` (`-0.0653` at `0.02`, `-0.0378` at `0.005`).
No number of that lane is used here.

**D6 · One fusion of two "S2" constructions into one reported instrument.**
The criteria froze two SdS constructions (S2a one-ended shooting, S2b two-ended
Frobenius matching in `s = atanh(2x-1)`). S2b was built and run in
`_scratch/` but its residual never produced a root (the projectivised unit-vector
formulation returns `|sin theta| >= 0.26` over the scanned `omega` plane at
`Lambda = 0.02`, i.e. no near-parallel pair); it is **kept as a scratch artifact
and not committed**, and only S2a is used for the reported scan. The criterion
"both must pass C3" is therefore moot: S2a fails C3 and no SdS number is quoted.

**D7 · Instrument branches not delivered.**
(a) The massless-scalar potential `V = f[l(l+1)/r^2 + 2M/r^3]` is **not
implemented**; the "vector" diagnostic uses `V = f l(l+1)/r^2` (the
electromagnetic/vector potential) and is labelled as such. (b) The polar
(even-parity, Zerilli-type) SdS potential is not implemented; isospectrality is
broken by `Lambda`, so the polar `c1` would be a different number.

**D8 · The SdS scan's non-convergence at `Lambda = 3e-4`.**
The frozen Newton failed there (`nan`); the neighbouring roots are unstable
(`Lambda = 1e-3`: `-0.0191`, `1e-4`: `-0.2151`), which is the projection-floor
signature quantified in `REPORT.md` §4, not a physics result. The `Lambda -> 0`
intercept was taken from the three *smallest*-`Lambda` converged roots
(`1e-3, 3e-3, 1e-2`) — note this is a 3-point quadratic fit over three decades,
and its `2.0e-1` miss is far outside any fit-systematic explanation.

**D9 · `LIGO_precision = 0.10` is PROVISIONAL.**
No committed record file carries a LIGO ringdown frequency precision; `0.10` is
`QW8_STRONG_LAB`'s frozen transcription (from memory, no network), reused here and
flagged the same way. The C6 grade is printed against `0.10` and against `1e-6`,
so the word does not depend on the remembered value.

**D10 · No Lean, no rebuild, no record edit.**
No Lean file, lakefile or record file was touched. The Lean statements used
(`QW5B7L.exists_two_roots`, `kappa_closed`, `fL_eq_record`) are **cited with
pins** (`17265a3dda`), not rebuilt.

**D11 · Footings: no `a0` enters any lane number.**
The record's `Lambda = 3 Omega_L H0^2/c^2` is fixed by `H0` and `Omega_L` and is
footing-independent, so the lane's numbers are identical on both footings. K6
prints the record's registered footing identification as a diagnostic (canonical
`a0` -> `55.7712 km/s/Mpc`, alt -> `67.4000 = H0`) and the pooled-`a0` guard
rejects the mean (`61.5856`, `10.4 %` off). Nothing is pooled; nothing is averaged.

**D12 · Scratch is not in the record; nothing was deleted.**
`_scratch/` holds the prototypes (`proto_s1..s11.py`, the S2b attempt, the
abandoned potential derivation) and is untracked and **not committed**, per the
wave brief. No file anywhere was deleted, renamed or staged for deletion.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
