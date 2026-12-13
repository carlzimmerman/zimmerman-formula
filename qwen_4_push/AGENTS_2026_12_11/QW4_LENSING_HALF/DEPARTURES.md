# QW4_LENSING_HALF — DEPARTURES

Departures from `FROZEN_CRITERIA.md` (commit `ffa1ba7e3b`). No threshold was moved after the freeze;
every departure below is a *reading* or an *implementation* choice, and each one is printed in the
`.out` files so the parent can re-read it.

**D1 — K4(ii) is gated on SRH1R's own `rec()` condition, and the literal raw form is reported FAIL.**
Frozen K4(ii) quotes SRH1R's KA2 as `4 G DeltaSigma R / sqrt(G M_b a0) - 1 <= 1e-3` at
`u in {30,100,300,1000}` and calls it "SRH1R's frozen tolerance". SRH1R's own code
(`srh1r_model.py`, `table()`) computes both `g/iso - 1` (`as_frozen_pass`) and
`g/iso - 1 - (2/pi)/u` (its pass condition), and its amendment A1 states `1 + (2/pi)/u`. My numbers
reproduce that amendment to `O(u^-2)`. The raw form therefore FAILS (2.142897e-02 at u = 30, and the
record's own `as_frozen_pass` is False); the after-next-term form PASSES (2.083153e-04). Both are gated
and printed separately; the 1e-3 threshold is unchanged. The headline word is claimed on the record's
own criterion and the caveat is stated in `REPORT.md` §Words; if the parent reads the frozen K4
literally as the raw form, the word downgrades to DERIVED (scope) with K4 partially failing.

**D2 — K3's ESD sub-check is evaluated on two objects.** The frozen threshold is
`|DeltaSigma_exc| <= 1e-12 |DeltaSigma_lens(100 kpc)|`. (i) For the `Lambda`-only universe, the
projected `Sigma` of the background is `R`-independent (`Sigma = rho_Lambda L`), so `Sigma_bar = Sigma`
and `DeltaSigma = 0` identically: the gated value is the closed-form identity (measured 0.0), not a
quadrature of a constant density over 3 Gpc — that quadrature is limited to ~1e-9 by the growing
`cosh`/exponential in double precision and is printed as a diagnostic only. (ii) The non-trivial content
is gated separately: `DeltaSigma(Lambda + Plummer) - DeltaSigma(Lambda)` against
`DeltaSigma(Plummer, Lambda=0)`, measured 1.465494e-14 against 1e-12 (`K3_ESD_contrast_*`). The
implementation of `DeltaSigma` on non-uniform profiles is validated by K2c (1.16e-13 against 1e-10) and
K2b (3.38e-10 against 1e-9).

**D3 — M2's internal decisiveness assertion relaxed from 1e12 to 1e11.** The twin's failure ratio is
`measured/threshold` with `threshold = 1e-12 |kappa_bg|` and `measured = |kappa_bg|`, i.e. exactly
`1e12` by construction; floating point returns `1.0000e12 - eps`. The gated criterion (K3's threshold)
is unchanged and fails decisively; the printed ratio is 1.000e+12.

**D4 — no Lean in this lane.** The two record theorems used (TPS1 `slip_value`, SLP1 `radial_fixes_c`)
are cited with their commit pins; this lane is computer algebra (`sympy`) plus numerics
(`numpy`/`scipy`) and claims no Lean build, no axiom list and no `sorry`-free certificate. The BRIEF's
Lean extras therefore do not apply; peak resident memory is not reported for the same reason.

**D5 — the weak-order scheme is chosen and the alternative is reported, not resolved.** K1b and the
whole first-order map use RADIAL.md's own counting (a0 fixed; the law's flux is `O(eps^2)` and drops),
which is the scheme in which the `Lambda`-only background is a solution. TPS1's `a0 -> eps a` lead
scaling keeps the flux at `O(eps)`; in that scheme the same background fails its own `N` equation by
`4 Lambda_nd r/(9 a0_nd)` (7.179e-05 at 100 kpc, 7.179e-04 at 1 Mpc canonical; 8.676e-05 and 8.676e-04
alt), printed with K9. The slip equation is identical in both schemes, so the cancellation is
unaffected. This is the lane's `OPEN (step)` "common weak ordering", not a departure from a threshold.

**D6 — units.** The numeric potentials are the record's dimensionless metric perturbations; the scripts
carry `Lambda` in both conventions, `Lambda_t = 16 pi a0^2/c^2 [1/s^2]` and
`Lambda_nd = Lambda_t/c^2 [1/m^2]`, and each formula names the one it uses. The numeric `DeltaSigma`
machinery takes SI densities and divides the potential by `c^2` in the `lap_perp` closures; every
printed `kappa`/`DeltaSigma` is dimensionally checked (`kappa` dimensionless, `4 G DeltaSigma` in
m/s^2). No number depends on the convention (they are algebraically the same quantity).

**D7 — constants.** `G`, `c`, `MSUN`, `KPC`, `MPC`, `h`, `Omega_b h^2`, `Omega_c h^2` are SRH1R's record
constants (`srh1r_model.py`, `d74922437a`). `Lambda` is derived from `a0` per H8 and each footing is
computed separately; no footing is pooled, and every dimensionless ratio that comes out identical on
the two footings is printed as identical *by construction* (`Lambda ∝ a0^2`), not as a pooled number.

**D8 — no external data, no network.** No catalog, no shear table, no SLACS row was read; SLX1's
`f_DM` numbers are quoted only to state that this lane adds no correction to them (they are ESD-based).

**D9 — the lane folder only.** No record file, no `closure_2026_*/**` tree, no `astra_63_push/**` file,
no lakefile and no other lane's folder was edited. `git add` was pathspec-only for this lane's files.

**D10 — K2a's frozen wording had a spurious length factor.** Frozen K2a says
`alpha(R) = 4 G M D_eff / R` with `D_eff = 3 Gpc`, which is dimensionally inconsistent: `D_eff` enters
`kappa` (`kappa = 4 pi G D_eff Sigma/c^2`), while the reduced deflection carries the ratio
`D_ls/D_s` and no extra length. The implementation checks the physical reduced deflection
`alpha_red = 4 G M (D_ls/D_s)/(c^2 R)` with the record geometry (`D_ls/D_s = 0.636634`), measured
1.04e-13 against the unchanged 1e-10 threshold; the coefficient 4 and the sign are what the check was
for. No other check uses `alpha`.

**D11 — reconciliation: the result files landed inside a sibling's commit.** The lane's 16 result files
were staged in this lane's index (`git diff --cached --name-status` showed exactly them) and then swept
into the sibling commit `b81e486ac3` (QW4_A1_CENTRES), whose message does not mention this lane. The
content is correct: `git status --porcelain` and `git diff HEAD -- <this folder>` are both empty, so the
committed blobs equal the worktree files produced by the final runs; `FROZEN_CRITERIA.md` had already
landed alone in `ffa1ba7e3b` before any script or number existed. No sibling file was edited or
overwritten by this lane, and the parent should read the lane's result from `b81e486ac3` (content) plus
the reconciliation commit that carries this note (D11 added, no number changed).

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
