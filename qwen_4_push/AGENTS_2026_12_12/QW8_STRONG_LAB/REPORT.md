# QW8_STRONG_LAB — REPORT

Pillar 28 of `qwen_4_push/neon_suggestions/12_MISSING_SIX_PILLARS.md`
(`QW8_STRONG_FIELD_AND_LAB`). Lane `qwen_4_push/AGENTS_2026_12_12/QW8_STRONG_LAB/`.
Criteria `FROZEN_CRITERIA.md`, committed ALONE first (`953892737d`). Information only;
adopts nothing; writes no gate word for the record; changes no gate word.
`kappa = 1/2`, the share `5.41` and `L*` are FITTED. Footings never pooled:
canonical `a0 = 9.360324825027975e-11 m/s^2`, alt `a1 = 1.1312035414413022e-10 m/s^2`.
No network. Numbers come from `scripts/qw8_tiers.py` -> `QW8_STRONG_LAB_results.json` /
`QW8_STRONG_LAB_results.out`, `scripts/qw8_controls.py` -> `qw8_controls.out`,
`scripts/qw8_twins.py` -> `qw8_twins.out`, or from the committed record files pinned in
`SOURCES.md`.

## 0 · Words, once

| tier | word | one line |
|---|---|---|
| (a) binary-pulsar scalar dipole | **PASS** | The action's shift symmetry + minimal coupling make the scalar charge of a baryonic body zero; the only residual channel is the `F(Q)Theta` mixing, bounded by the record's own static kernel at `g_int = 1.29e12 m/s^2` to `alpha <= 3.6e-23` (can) / `4.4e-23` (alt). The dipole ratio is `<= 1.3e-40 / 1.9e-40`, i.e. `3.0e-36 / 1.2e-37` of the J0737/B1913 bounds — **31–32 orders below `1e-5` of the observational bound**. SEP: `4.5e-12` vs `3e-4`, `6.6e7` inside. |
| (b) strong field | **OPEN** | The shadow sub-line **PASSES** with exact numbers (`db/b = 4.52e-26` M87*, `1.71e-32` Sgr A*; margins `3.8e24` / `5.3e30`). The QNM sub-line is **NOT EVALUATED**: the lane's own frozen control C3 (an eigenvalue solver reproducing `0.373672 - 0.088962 i`) was not met by two independent attempts, and the frozen rules make the tier OPEN. `delta omega/omega = 0` identically at `Lambda = 0`; the `Lambda > 0` shift is bounded at `<= 5e-24` (M87*) / `<= 1e-40` (30 Msun), 22+ orders inside the LIGO precision — a bound, not a computed eigenvalue. |
| (c) laboratory fifth force | **PASS** | `alpha_lab(0.5535 mm) = 4.7757e-12` (can) / `5.7714e-12` (alt); the framework's extra force is a **constant offset** `a0/2 = 4.68e-11 / 5.66e-11 m/s^2`, i.e. infinite range, no 0.5535 mm mode. Against the PROVISIONAL Eot-Wash `1e-2` / Casimir `1e-3` anchors the margins are `1.7e9` / `1.7e8`; the PASS line holds for **any** anchor `>= 5.77e-7`, so the word does not depend on the remembered anchor. |

## 1 · What was asked and what is delivered

Three tiers, one word each, no fresh fit, no new parameter, no new field.

- **(a)** Derive the scalar dipole ratio `Pdot_b^dip/Pdot_b^GR` from the action's structure
  (shift symmetry + minimal coupling) for PSR B1913+16 and PSR J0737-3039A/B, and the
  strong-field SEP/Nordtvedt violation, then compare to the record-transcribed pulsar
  precisions. Question asked: is the ratio `< 1e-5` of the observational bound?
- **(b)** Reuse the certified BHS1 / B7_LAMBDA numbers: the Lean-certified shadow
  `b_c = 3 sqrt(3) M`, the Lean-certified SdS static form and its two roots. Compute the exact
  `Lambda` correction to the shadow and compare to the EHT widths; state the `ell = 2, m = 2`
  QNM status against the LIGO ringdown precision. No fresh fit.
- **(c)** Compute `alpha_lab` at the ARGON 03 native scale `lambda = 0.5535 mm` inside
  Earth's field `g = 9.8 m/s^2 = 1.0470e11 a0` (can) / `8.6633e10 a0` (alt), compare to the
  sub-mm Eot-Wash / Casimir anchors, and print the kill / discovery window.

## 2 · Tier (a) — binary-pulsar scalar dipole radiation

### 2.1 The derivation

The record's matter sector is minimally coupled: `S_m[psi, g]` with
`dS_m/d theta = dS_m/d n = 0` (`fable_independent_2026/L88_GW_POLARIZATION.md`, M4b, pin
`e9b7545525`), and the clock's shift symmetry `theta -> theta + c` is exact — `theta` enters
only through derivatives (`QW5_ACTION_TERM` T2, `minterm.out` part 2, shift residual `0`, pin
`a889e7715b`). The scalar sector's normalisation used here is stated once:
`L_theta = -(1/8 pi G)(d theta)^2`, static field `theta = G q/r`, fractional scalar charge
`alpha_i` defined by `F_scalar/F_Newton = alpha_i alpha_j` (so `q_i = alpha_i M_i`).

With that normalisation the scalar stress tensor gives, for an outgoing wave
`theta = G g(t-r)/r`, a flux `P = G <gdot^2>`; averaged over the orbit (`<(xhat.ddot)^2> =
ddot^2/3`) the dipole power is `P_dip = G <ddot(d)^2>/3` with
`d = q_A x_A + q_B x_B = mu (alpha_B - alpha_A) r`. The GR quadrupole is
`P_GR = (32/5)(G/c^5) mu^2 r^4 Omega^6`. Sympy gives, residual exactly `0`:

    P_dip / P_GR = (5/96) (Delta_alpha)^2 (c/v)^2 ,   Delta_alpha = alpha_A - alpha_B.

The coefficient `5/96` is normalisation-dependent (a different convention for the scalar's
kinetic term multiplies it by a constant); the structural conclusions below do not depend on
it, because the theory-side `Delta_alpha` is zero, and the observational bound on
`Delta_alpha` is quoted with the coefficient explicitly.

### 2.2 Why the theory-side charge difference is zero

1. **No mass-proportional scalar charge.** The clock charge is the Noether charge of
   `theta -> theta + c`; the action's every channel carries zero charge flux except the
   kinematic label flux, which is exactly zero at a material surface (`QW5_ACTION_TERM`
   channel table CH1–CH5). BHS1's compact solution has `C = 0`: "baryons alone make no
   charge" (`closure_2026_12_10/BHS1_black_hole_solution/RESULT.md` 4f, pin `5d86eb3910`,
   citing P9 / R541C GC4). A body at rest therefore carries zero shift charge.
2. **Universal coupling of the MOND sector.** The force the law adds is sourced by the
   baryonic density itself (`C_r = 4 pi r^2 rho/M`, `astra_63_push/THEORY.md`, pin
   `fbb4b0d5be`): its charge per unit mass is the same for every body, so it contributes to
   the *monopole* (conserved total mass) and not to `Delta_alpha`. A universal coupling
   radiates no dipole, by the same argument that Brans–Dicke with equal charges does not.
3. **Residual channel.** The one place the clock mixes into the metric-scalar sector is
   `F(Q)Theta`; L88 states plainly that "the radiation-zone amplitude ∝ F_Q is uncomputed"
   (M4c). That amplitude's *static* effect is the record's own MOND kernel, so it is bounded
   by the kernel's fractional force at the body's internal acceleration. With the frozen
   neutron-star inputs `M = 1.4 Msun`, `R = 12 km` (`g_int = G M/R^2 = 1.2906e12 m/s^2`,
   `y_int = g_int/a0 = 1.379e22` can / `1.141e22` alt):

       alpha_int(form B)  = sqrt(1 + a0/g_int) - 1 = 3.626e-23 (can) / 4.383e-23 (alt)
       alpha_int(exp)     = e^{-y}/(1 - e^{-y})   = 0 (underflow; log10 = -4.547e10 / -3.762e10)

   Taking the worst case `Delta_alpha <= 2 alpha_int` (opposite signs) gives
   `Delta_alpha <= 7.25e-23` (can) / `8.77e-23` (alt). The structural zero is the first two
   points; this is the ceiling on any residual.

### 2.3 Numbers

| quantity | canonical | alt | source |
|---|---|---|---|
| `g_int` (1.4 Msun, 12 km) | `1.2906e12 m/s^2` | same | `qw8_tiers.py` |
| `alpha_int` (form B) | `3.626e-23` | `4.383e-23` | `QW8_STRONG_LAB_results.json` |
| `Delta_alpha` ceiling | `7.25e-23` | `8.77e-23` | same |
| `R_dip` ceiling (both pulsars) | `1.279e-40` | `1.867e-40` | same |
| J0737 `a`, `v/c` | `8.788366e8 m`, `2.0849e-3` | same | C8 K7, pin `aa113a5e96` |
| B1913 `a`, `v/c` | `1.949119e9 m`, `1.4638e-3` | same | same |
| J0737 precision on `Pdot_b` | `6.3e-5` | — | C8 K7 (Kramer et al. 2021) |
| B1913 precision on `Pdot_b` | `1.6e-3` | — | C8 K7 (Weisberg & Huang 2016) |
| `Delta_alpha` bound from J0737 | `7.251e-5` | — | derived here from the precision |
| `Delta_alpha` bound from B1913 | `2.566e-4` | — | same |
| `Delta_SEP` from the record's PPN | `4.498e-12` | `4.530e-12` | G3: `beta-1 <= 1.1e-12`, `gamma-1 <= 9.8e-14`/`1.3e-13` |

Comparisons (`qw8_tiers.py`, frozen lines §2 of the criteria):

| line | value | PASS line | FAIL line | state | bound/value |
|---|---|---|---|---|---|
| `R_dip` vs J0737 | `1.867e-40` | `6.3e-10` | `6.3e-5` | **PASS** | `3.37e35` |
| `R_dip` vs B1913 | `1.867e-40` | `1.6e-8` | `1.6e-3` | **PASS** | `8.57e36` |
| `Delta_SEP` vs LLR | `4.530e-12` | `3e-9` | `3e-4` | **PASS** | `6.62e7` |

The ratio to the observational bound is `2.96e-36` (J0737) and `1.17e-37` (B1913): the
answer to the frozen question is **yes, far below `1e-5` of the observational bound — by
31–32 further orders**.

**The control that shows the sensitivity is real.** A non-minimal coupling with
`Delta_alpha = 1e-3` would give `R_dip = 1.198e-2` (J0737) and `2.431e-2` (B1913), i.e.
`190x` and `15x` **above** the respective bounds. The observational channel is live; it is
the structural zero, not the data's weakness, that produces the pass.

### 2.4 Word and assumptions

**Tier (a): PASS.**

Assumptions, every one stated: **A1** the record's action with `S_m[psi,g]` minimally coupled
(L88 M4b); **A2** no `phi R` / non-minimal clock-curvature term (L88 M4a); **A3** the clock
shift symmetry is exact (`QW5_ACTION_TERM` T2); **A4** the only residual scalar charge is the
`F(Q)Theta` mixing, whose static effect is the record's MOND kernel (L88 M4c); **A5** the
charge difference is at most twice the single-body charge (worst case, opposite signs);
**A6** the MOND sector's charge is universal (mass-proportional), hence contributes no
`Delta_alpha`; **A7** the pulsar precisions are the record transcriptions (Kramer et al.
2021; Weisberg & Huang 2016), PROVISIONAL; **A8** the PPN lines are the record's G3 row;
**A9** the normalisation of §2.1, which fixes the coefficient `5/96` but not the conclusion.

Scope: two pulsars, circular-orbit Kepler inputs, the massless-scalar dipole channel only.
The `F(Q)Theta` radiation-zone amplitude is not computed; it is bounded, not derived.

## 3 · Tier (b) — strong field: shadow and QNM

### 3.1 Certified inputs (read, not rebuilt)

| item | Lean statement | pin |
|---|---|---|
| shadow | `BHS1.shadow_b`: `sqrt(27 M^2) = 3 sqrt(3) M`; `BHS1.shadow_b2`: `(3M)^3/(3M-2M) = 27 M^2` | `5d86eb3910` |
| photon sphere | `BHS1.photon_sphere`: `3(3M)^2(3M-2M) - (3M)^3 = 0` | `5d86eb3910` |
| SdS static form, two roots | `QW5B7L.exists_two_roots`: `f = 1 - 2M/r - Lambda r^2/3`, exactly two positive roots for `0 < Lambda < 1/(9M^2)` | `17265a3dda` |
| `Lambda r_g^2` (M87*) | `1.0045373880144221e-26` | `bhs1_numbers.json` `5d86eb3910` |

BHS1's `RESULT.md` word for the shadow is "DERIVED (Lean `photon_sphere`, `shadow_b`)", and
its EHT word "CONSISTENT"; its own QNM row (5c) is **OPEN** — this lane does not pretend
otherwise.

### 3.2 The shadow, computed exactly

Photon sphere: `r f'(r) - 2 f(r) = 0` with `f = 1 - 2M/r - Lambda r^2/3` gives
`6M/r - 2 = 0`, i.e. `r = 3M` **identically** — the `Lambda` terms cancel. The impact
parameter is therefore

    b_c(Lambda) = 3M / sqrt(f(3M)) = 3 sqrt(3) M / sqrt(1 - 9 Lambda M^2),
    db/b = (1 - 9 Lambda M^2)^{-1/2} - 1 = 4.5 (Lambda M^2) + 30.375 (Lambda M^2)^2 + ...

(The series is used because the closed form cancels to `0.0` in float64 at `Lambda M^2 ~ 1e-26`;
the series is exact to better than `1e-50` relative at these values — DEPARTURES D8.)

| hole | `Lambda r_g^2` | `db/b` | EHT 1-sigma | bound/value |
|---|---|---|---|---|
| M87* (6.5e9 Msun) | `1.0045e-26` | `4.5204e-26` | `0.17` | `3.76e24` |
| Sgr A* (4.0e6 Msun) | `3.8042e-33` | `1.7119e-32` | `0.09` | `5.26e30` |
| LIGO remnant (30 Msun) | `2.1398e-43` | `9.6293e-43` | (ringdown) | — |

Both shadow sub-lines PASS, against the plain 1-sigma width and against the stricter frozen
line `1e-5 x` width (`1.7e-6` / `9e-7`).

### 3.3 The QNM

- **At `Lambda = 0` the shift is zero identically.** The certified static vacuum solution is
  exactly Schwarzschild there (`BHS1` 3a–3c; the stealth clock has `P = 0` stress), so the
  tensor `ell = 2, m = 2` QNM is GR's **by identity**, not by fit or by numerical agreement.
- **At `Lambda > 0`** the frequency is a dimensionless function of `Lambda M^2` only. The
  eikonal limit is exact from the photon-sphere angular velocity
  `Omega_c = sqrt(f(3M))/(3M) = (1 - 9 Lambda M^2)^{1/2}/(3 sqrt(3) M)`, so
  `domega/omega = (1 - 9 Lambda M^2)^{1/2} - 1 = -4.5 Lambda M^2 + O((Lambda M^2)^2)`.
  The `ell = 2` coefficient is **not computed**.
- Conservative bound: taking 100x the eikonal coefficient (a generous allowance for the
  `ell = 2` deviation from eikonal), `|domega/omega| <= 4.520e-24` (M87*),
  `1.712e-30` (Sgr A*), `9.629e-41` (30 Msun) — against a LIGO ringdown frequency
  precision of `0.10` (PROVISIONAL), margins of `2.2e22` / `5.8e28` / `1.0e39`.
- **Why the sub-line is NOT EVALUATED, and the word is OPEN.** The frozen criteria require
  control C3 (a QNM eigenvalue solver reproducing `M omega = 0.373672 - 0.088962 i` to
  `1e-4`) and C4 (its SdS intercept). Two independent constructions were built and both
  failed C3: a factored Chebyshev collocation on the SdS patch (spurious near-null space:
  `sigma_min/sigma_max ~ 1e-19` at every trial frequency), and inward/outward shooting with
  the asymptotic series (spurious root `0.392574 - 0.058337 i` at `rmax = 60`, and a
  `Lambda`-dependent drift of `Im omega` in the two-horizon version:
  `-0.0653` at `Lambda M^2 = 0.02`, `-0.0378` at `0.005`, against the target `-0.0890`).
  Both are committed as a rerunnable artifact, `scripts/qw8_qnm_attempt.py` ->
  `qw8_qnm_attempt.out`, so the next wave starts from the failure rather than from prose.
  The exact missing step: **an eigenvalue solver whose `Lambda -> 0` limit reproduces the
  Schwarzschild value**, e.g. Leaver's continued fraction with the recurrence derived from
  the ODE (the collocation needs the on-shell cancellation `a^2 + q2 = 0` imposed by
  subtraction, not by cancellation of large numbers).
  By frozen rule 3 (a control not evaluated), tier (b) cannot be PASS. It is **OPEN**, and
  the shadow sub-line's PASS is reported inside it.

A second, independent reason for OPEN: twin T2 was frozen to demand FAIL for a 1% shadow
shift, but `1e-2 < 0.17` (the EHT 1-sigma), so that twin is caught at OPEN, not at FAIL —
the frozen expectation was wrong (DEPARTURES D2).

### 3.4 Word

**Tier (b): OPEN.** Shadow sub-line PASS (`4.52e-26` vs `0.17`; `1.71e-32` vs `0.09`); QNM
sub-line NOT EVALUATED (no validated eigenvalue solver); `domega/omega = 0` at `Lambda = 0`
identically and `<= 5e-24` bounded at `Lambda > 0` — twenty-two or more orders inside the LIGO
precision, but not a computed number.

## 4 · Tier (c) — the 0.5535 mm laboratory window

### 4.1 The scale, recomputed from the record

`m_native = (rho_DE hbar^3/c^3)^{1/4}` with `rho_DE = 4 a0^2/(G c^2)`:

    m_native = 2.240120e-3 eV   (record 2.240116e-3, rel 1.8e-6)
    lambda   = h/(m c) = 0.553471 mm   (record 0.553472, rel 1.8e-6)
    nu       = 541.66 GHz

This is the ARGON 03 native scale (`argon_push/ARGON03_haloscope_audit_2026-10-15/
haloscope_audit_results.json`, pin `b67fe1e3bb`); it is a *mass*, not a range of the
gravitational sector.

### 4.2 `alpha_lab`, two readings, both footings

`y = g/a0 = 1.0470e11` (can) / `8.6633e10` (alt), `g = 9.8 m/s^2`:

| reading | canonical | alt |
|---|---|---|
| form B `sqrt(1 + a0/g) - 1` | `4.775676e-12` | `5.771447e-12` |
| series `a0/(2g) - (a0/g)^2/8` | `4.775676e-12` | `5.771447e-12` |
| exponential kernel `e^{-y}/(1-e^{-y})` | `0` (log10 `-4.547e10`) | `0` (log10 `-3.762e10`) |
| constant offset `a0/2` | `4.6802e-11 m/s^2` | `5.6560e-11 m/s^2` |

The two form-B columns agree to all printed digits (the exact value is taken at 50 digits
with mpmath; float64 `sqrt(1+x)-1` loses 5 digits at `x ~ 1e-11` — that is why the series
is printed beside it).

**The shape of the force matters.** Form B's extra acceleration is `a0/2` — a *constant*,
independent of `g` in the Newtonian limit. A constant offset has infinite range: it has no
`0.5535 mm` structure at all. The frozen projection rule therefore gives
`alpha_lambda(0.5535 mm) = 0` for the framework's own sector, and the conservative ceiling
`alpha_lambda <= alpha_lab` is what is compared. The exponential kernel gives an even
stronger suppression, `e^{-1e11}`.

### 4.3 Comparison and margins

Anchors at `lambda ~ 0.55 mm` are **PROVISIONAL** (stated from memory, no network; no record
file carries a sub-mm fifth-force bound): Eot-Wash `alpha_EW = 1e-2`, Casimir
`alpha_Cas = 1e-3`. The frozen robustness clause re-evaluates the word over the band
`alpha_bound in [1e-4, 1]`.

| line | `alpha_lab` (worst footing) | PASS line | FAIL line | state | bound/value |
|---|---|---|---|---|---|
| vs Eot-Wash `1e-2` | `5.7714e-12` | `1e-7` | `1e-2` | **PASS** | `1.73e9` |
| vs Casimir `1e-3` | `5.7714e-12` | `1e-8` | `1e-3` | **PASS** | `1.73e8` |
| weakest band `1e-4` | `5.7714e-12` | `1e-9` | `1e-4` | **PASS** | `1.73e7` |

The PASS line `alpha_lab <= 1e-5 alpha_bound` holds for **every** `alpha_bound >= 5.771e-7`.
No published sub-mm bound is anywhere near that weak (all are `>= 1e-4`), so the tier word
does not depend on the remembered anchor values.

### 4.4 Kill / discovery window

- **Current reach.** The strongest anchor (`1e-3`) sits `1.73e8` above the framework's
  ceiling; the weakest band edge `1e-4` still sits `1.73e7` above it.
- **Kill.** A confirmed 3-sigma `alpha(0.5535 mm) > 1e-10` (about 17x the framework ceiling)
  with no conventional explanation would contradict the claim that the MOND sector is the
  only sub-mm fifth force. A null result at any current sensitivity does **not** test the
  framework — it would have to reach `alpha ~ 5e-12` at `0.5535 mm`, about `2e8` beyond the
  present anchors.
- **Discovery.** A range-dependent `alpha ~ 5e-12` at `0.5535 mm` would sit at the
  framework's own magnitude. But the framework's actual signature is a constant offset
  `a0/2 = 4.68e-11 / 5.66e-11 m/s^2`, which is an **absolute-gravimetry** target, not a
  torsion-balance one: a differential (composition or separation) measurement is blind to it.
- **The ARGON channel is different.** A sub-mm line search at 0.5535 mm with
  `eps = 1e-12` is allowed with margin `6.25e3` (`G5_margin` in the ARGON JSON); a line at
  that rate kills CFG723 E6 and therefore the framework, and a null bounds `eps < 1e-12`.
  That channel tests the dark sector's non-gravitational coupling, not `alpha_lab`.

### 4.5 Word

**Tier (c): PASS.**

## 5 · Controls and twins

`qw8_controls.out`: **7/7 mechanical controls PASS, 2 NOT EVALUATED**.

| id | result |
|---|---|
| C1 shadow algebra (3 masses) | PASS — `(3M)^3/(3M-2M) = 27 M^2` and `sqrt(27M^2) = 3 sqrt(3) M` to `<= 1e-15` |
| C2 `Lambda r_g^2` provenance | PASS — `Lambda(a0 = cH_Lambda/Z) r_g^2 = 1.004537e-26` vs record, rel `1.26e-8` |
| C3 QNM solver | **NOT EVALUATED** — see §3.3 |
| C4 SdS intercept | **NOT EVALUATED** — depends on C3 |
| C5 form-B inversion | PASS — max residual `0.00e+00` over 5 `g` x 2 footings (50-digit) |
| C6 ARGON native scale | PASS — `m`, `lambda`, `nu` reproduce the committed JSON to `1.8e-6` |
| C7 pulsar Kepler inputs | PASS — `a` reproduces the record to `0.0e+00` (GMSUN = 1.32712440018e20) |

`qw8_twins.out`: **6/6 caught**. T1 (`Delta_alpha = 1e-3`) FAIL; T2 (1% shadow) OPEN —
frozen expectation FAIL was wrong (D2); T3 (`domega/omega = 0.2`) FAIL; T4
(`alpha = 0.618` at `g = a0`) FAIL; T5 (pooled `a0 = 1.0336e-10`) REJECTED by the footing
guard; T6 (`beta-1 = 1e-2`) FAIL. A twin that passed would have made its tier OPEN; none did
on content, but T2's *expected catch level* was mis-frozen.

## 6 · Every number, with its source

All tier numbers are read from `QW8_STRONG_LAB_results.json`, written by
`scripts/qw8_tiers.py`. The record inputs: pulsar `Pb`, `M`, `frac` and the reference `a`
from `covariant_push_2026_10_22/C8_instantaneous/` (`c8_instantaneous.py` PSR dict,
`c8_instantaneous_results.json` K7, pin `aa113a5e96`); `Lambda r_g^2` and the EHT widths
from `closure_2026_12_10/BHS1_black_hole_solution/bhs1_numbers.json` (pin `5d86eb3910`);
`m_native`, `lambda`, `nu`, `G5_margin`, `G2_exclusion_factor` from
`argon_push/ARGON03_haloscope_audit_2026-10-15/haloscope_audit_results.json` (pin
`b67fe1e3bb`); PPN lines from `QW5_GATE_PATHS/gate_paths_tables.out` row G3 (pin
`9364cf72fe`); constants `GMSUN = 1.32712440018e20`, `G`, `c`, `hbar`, `h`, `e` as printed in
`scripts/qw8_common.py`.

Hypothesis set printed with every tier in the script and in §2.4, §3.1, §4.2.

## 7 · OPEN steps, named

1. **A validated QNM eigenvalue solver** whose `Lambda -> 0` limit reproduces
   `0.373672 - 0.088962 i` (control C3). Start from `scripts/qw8_qnm_attempt.py`; the
   collocation needs the on-shell cancellation imposed by numerator subtraction, or use
   Leaver's continued fraction with the recurrence derived from the ODE. This alone would
   move tier (b) from OPEN to a computable PASS/FAIL.
2. **The `ell = 2` coefficient of `domega/omega` in `Lambda M^2`** — the eikonal coefficient
   `-4.5` is exact; the `ell = 2` value is not computed. Its magnitude is bounded far below
   any measurement, but it is a real missing number.
3. **The `F(Q)Theta` radiation-zone amplitude `F_Q`** (L88 M4c). This lane bounds the scalar
   charge by the static kernel; the radiative conversion factor is uncomputed. It is the
   only channel that could, in principle, reopen `Delta_alpha`.
4. **The scalar-sector QNM** (spin-0) is not addressed at all; BHS1 5c is OPEN and this lane
   does not change it.
5. **The sub-mm anchors are PROVISIONAL.** A record file carrying the actual Eot-Wash /
   Casimir exclusion curve at 0.5535 mm would turn §4.3 from "PROVISIONAL anchor" to a pinned
   number. The conclusion would not move (threshold `5.77e-7`).
6. **The ARGON `eps = 1e-12` line** remains a pre-registered kill of E6, unchanged by this
   lane.

## 8 · Files and reproduction

```
python3 qwen_4_push/AGENTS_2026_12_12/QW8_STRONG_LAB/scripts/qw8_tiers.py
python3 qwen_4_push/AGENTS_2026_12_12/QW8_STRONG_LAB/scripts/qw8_controls.py
python3 qwen_4_push/AGENTS_2026_12_12/QW8_STRONG_LAB/scripts/qw8_twins.py
python3 qwen_4_push/AGENTS_2026_12_12/QW8_STRONG_LAB/scripts/qw8_qnm_attempt.py
```

- `FROZEN_CRITERIA.md` — committed ALONE first, `953892737d`.
- `scripts/qw8_common.py`, `qw8_tiers.py`, `qw8_controls.py`, `qw8_twins.py`,
  `qw8_qnm_attempt.py`, `run_all.sh`; `twins/run_twins.py` and `controls/run_controls.py`
  are the harness entry points (thin wrappers around the two `scripts/` implementations).
- `QW8_STRONG_LAB_results.json` / `.out`; `qw8_controls.out` /
  `qw8_controls_results.json`; `qw8_twins.out` / `qw8_twins_results.json`;
  `qw8_qnm_attempt.out`.
- No file outside this folder was edited; no Lean file was touched; no lakefile was touched.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
