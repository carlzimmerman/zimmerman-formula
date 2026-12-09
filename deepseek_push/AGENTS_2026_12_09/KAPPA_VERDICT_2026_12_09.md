# Kappa, channel-count verdict: parent verification (2026-12-09)

Two lanes finished and are verified here by re-running their own scripts (all exit 0):
`KAPPA_SLIP` (the cold polarization's anisotropic stress) and `KAPPA_DHOST` (the degenerate
DHOST loophole). Both are negatives, and together they close the **channel-count** class of
kappa derivations. Kappa stays FITTED. This note adopts nothing and changes no gate word.

## KAPPA_SLIP — the slip is sourced by the trace, not the anisotropic stress

Re-ran `kappa_slip_structure.py`, `kappa_slip_polarization.py`, `kappa_slip_lensing.py`.

- Exact operator identity (sympy): `G^i_j = (delta^i_j lap - d^i d_j)(Phi-Psi)`,
  `G^i_i = 2 lap(Phi-Psi)`; the slip equation is `lap(Sigma) = 12 pi G Pbar`,
  `Pbar = T^i_i/3`. The Bianchi identity gives `pi_s = -(3/2) Pbar`: a pure traceless stress
  with zero trace cannot be a static source at all.
- Source-to-response map: `M = 4 pi G lap^-1 diag(1, eps)`, `eps = 3 Pbar / rho_tot`.
  Rank 2 only if `eps != 0`. Form B's own cold sector has every spatial stress quadratic in
  first-order fields: `eps <= 1e-6` (khronon, second order) and `eps ~ 1.2e-11` (polarization
  cross term with its own cosmological charge). So the engaged rank is 1 and `kappa = 1 - O(1e-6)`.
- The equality that kills the route: **`kappa = gamma = 1/(1+eps)`**. `kappa = 1/2` needs
  `eps = 1`, i.e. `gamma = 1/2`, a 25 % lensing amplitude deficit: `M_dyn/M_lens = 4/3`,
  `a0_lens/a0_dyn = 9/16`, `-0.25 dex`. Committed KiDS-1000 lensing RAR: `dchi2 = 233/215`
  relative to the framework's own `gamma = 1` (19.4/17.3 sigma nominal, 10.2/9.2 sigma with
  chi2_red-scaled errors; the best-fit amplitude already sits at F* = 1.40/1.28, above 1).
  Cassini: slip 1/2 is 2.2e4 x the framework's own `|gamma-1| < 2e-5`. GW170817 passes
  (single metric, c_T = c); alpha_1 passes for the perturbation-only polarization and kills
  the background-vector realization (O(1) vs 1e-4).

## KAPPA_DHOST — the loophole is not a new door; it is loophole 3

Re-ran `DH1_tensor_speed_and_class.py`, `DH2_bd_quasistatic_exact.py`, `DH3_no_go_and_scan.py`.

- The c_T = c, ghost-free, alpha_1 = 0 quadratic DHOST class **does** contain members with an
  O(1) slip sourced by dust at linear order: Brans-Dicke omega = 0 is the simplest. This is
  strictly more than the capstone's "channel B has no matter source"; for DHOST it does have a
  source, the scalar's induced stress.
- But the source amplitude **is** the slip: exact solution gives
  `gamma = (omega+1)/(omega+2)`, `slip = (Phi-Psi)/Phi = 1/(omega+2) = 1-gamma`,
  `q = chB/chA = 1/(omega+1)`. The family is one-dimensional and both properties are monotone
  in the same parameter:
  - `omega -> infinity`: count 1, `kappa = 1`;
  - `omega = 0`: count 2, `kappa = 1/2`, but `gamma = 1/2`, slip 1/2, and
    `a0_lens/a0_dyn = 9/16` (-0.25 dex).
  No member has both. Channel-B engagement is `gamma != 1`, by definition, not by tuning.
- The would-be kappa = 1/2 member fails the framework's own G3/G5 (slip) by 2.2e4 and the
  committed KiDS RAR agreement of 0.033-0.09 dex by 2.8-7.6x. The permitted members (slip
  screened at the Sun) give `kappa >= 0.63` (0.09 dex) or `>= 0.85` (0.033 dex), not 1/2.

## What this means

**Kappa = 1/2 cannot be the lensing channel count while G3/G5 keep gamma = 1.** The
channel-count class is closed for dust (capstone), cold polarization (KAPPA_SLIP), and
degenerate DHOST (KAPPA_DHOST); KAPPA_TWOFLUID is the remaining variant and the same identity
is expected to bite it. Any derivation of kappa must be a **non-channel structure**:

1. the horizon route — which forces `kappa = sqrt(8 pi/3)/(2 pi) = 0.461`, not 1/2
   (KAPPA_HORIZON, pending independent verification);
2. the action zero-mode/sign route (KAPPA_ACTION, pending);
3. a topological/boundary integer (GF1's n = 2, still without a mechanism).

Kappa remains FITTED until one of those passes the audit's independence test (set the law's
kappa to 0.4; the derivation must move or die).

## Correction to the capstone

The capstone's loophole-3 arithmetic ("factor ~2-4 mismatch") is too strong. The equal-channel
case is `M_dyn/M_lens = 4/3` (0.125 dex in mass, 0.25 dex in a0_lens/a0_dyn = 9/16), not a
factor 2-4. The exclusion still holds against the committed RAR agreement (2.8-7.6x), but the
number should be quoted as 0.25 dex, not factor 2-4.

## Status

- KAPPA_SLIP: **CLOSED** (kappa = gamma = 1/(1+eps); the equal-channel case is excluded).
- KAPPA_DHOST: **NO-GO** (engagement = gamma != 1).
- Kappa = 1/2: **FITTED**, no derivation yet.
- Pending sister lanes: KAPPA_ACTION, KAPPA_TWOFLUID, KAPPA_HORIZON, KAPPA_CLOSURE.

Verified by re-running the scripts in `KAPPA_SLIP/` and `KAPPA_DHOST/`; their `REPORT.md`,
`numbers.json` and outputs are committed beside this note.
