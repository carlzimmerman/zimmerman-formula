# QW5_CAUSTIC_TRANSPORT — AMENDMENT A2 (pre-registration of the synthetic fold instrument)

Written and committed before any script, run output, Lean file or JSON exists in
`QW5_CAUSTIC_TRANSPORT/`. It fixes the *instrument* used by P6 (the synthetic fold
configuration and the instant at which the comparison is made) so that the comparison
cannot be moved after the fact. No threshold, no statement, no word changes.

## The synthetic fold flow (fixed)

`r(lambda, t) = lambda + A(t) lambda^2`, `A(t) = -t/(2 lambda_0)`, `lambda_0 = 1 kpc`, so
`lambda_*(t) = lambda_0/t`, `R_fold(t) = lambda_0/(2t)`, and a label's velocity is
`v(lambda,t) = -lambda^2/(2 lambda_0)`. At `t = 2` the fold label is `lambda_* = 0.5` and
`R_fold = 0.25 kpc`. This is QW5_G0B_SURFACE's C2 control map, unchanged.

## Configuration C1 (the fold carrying one exterior shell)

Fixed at the fold time `t_k = 2.0` (Gyr), all radii in kpc, velocities in kpc/Gyr:

- **Inner family (the turned-around material).** `N_in = 600` shells on
  `lambda in [0.20, 0.80]`, `Delta lambda = 0.001`, masses `m_i = 0.001` (a uniform label
  density `w = 1`), so the shell at `lambda = 0.5` exists exactly (index 300) and sits at
  `r = 0.25 = R_fold` — the fold shell, **on** the surface.
- **The surface.** `R(t) = r(0.5, t) = 0.5 - t/8`, `Rdot = -0.125` for all `t`: a material
  surface pinned to the fold shell. It is the caustic at `t = 2` and it is tangent to its
  own shell at every `t` (`v(0.5,t) = Rdot`), which is S3c's tangency case.
- **One exterior shell ("the ambient stream").** `r_b(t) = 0.253 + 1.0 (t - 2)`,
  `v_b = +1.0` (outward — the unbound flow outside the turned-around material), mass
  `m_b = 0.20`. At `t = 2` it is at `0.253 in [0.25, 0.2625]`: inside the `w = 0.05` band.
- **One crossing shell ("the delivered charge").** `r_h(t) = 0.2425 + 0.05 (t - 2)`,
  `v_h = +0.05`, mass `m_h = 0.03`; it leaves the surface at `t = 0.3575/0.175 = 2.0429`
  (inside the diagnostic window below).

## Configuration C0 (the same fold with the exterior shell removed)

C1 minus the exterior shell. The band then holds only the fold shell, whose velocity
equals `Rdot` exactly, so the estimator's integrand vanishes identically.

## The operative comparison (fixed)

The estimator `I_w` (D8) is integrated over one device output cadence
`[t_k, t_k + Delta T]`, `Delta T = 0.02 Gyr`, and divided by the **exact** ledger change
`Delta Q` over the same interval, computed from the shell trajectories by counting
(not from any band). This is the local form of the QW4 ratio: the same quotient, over the
device's own output step instead of a 9.7 Gyr segment. The instant `t_k = 2.0` is the
fold time; the choice is fixed here and is not moved.

Diagnostics, printed beside and not graded: the same quotient at every output of
`[2.0, 2.2]`, the `N_out(w)` and `v_out(w)` ladders at `t_k`, and the band mass
`M_band(w)`. The record's segment-integrated ratios (P7) are read from its committed
results and are not compared to this local number.

## Why this does not pre-judge the outcome

The configuration carries exactly the two ingredients the criterion names (the fold shell
on the surface and one exterior shell in the band). Its masses are set to the ratio the
device's own numbers show at the benchmark (`M_band ~ Delta Q` within a factor of a few:
QW5_G0B_SURFACE's `Q(R_fold) = 5.51e8` and its segment `Delta Q = 5.28e8`), not to make
any threshold pass: `m_b/m_total` and `m_h/m_total` are the two free numbers and they are
declared above, before the run. If the measured quotient lands below the frozen `>= 10`,
P6 FAILs and the lane word is OPEN.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
