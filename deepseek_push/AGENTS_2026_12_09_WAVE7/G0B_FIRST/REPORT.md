# G0B_FIRST — the cold charge from the one-object U(1) modulus

**Word: NO DERIVATION. G0b stays FAILS.** The modulus's own solution gives the conserved current,
the conservation identity and the third-caustic boundary condition exactly — and it does not give
5.41. The charge per baryon is a **flat direction** of the very completion that passes K1_CMB's
sound-speed line, and the caustic boundary condition delivers the **swept** charge (CSD1's 1–7 %),
not rule 6's halo. Both halves of G0b's line fail, and the reason is structural, not a missing
calculation.

Information and candidate physics only. **Adopts nothing. Changes no gate word.** kappa = 1/2 and
X = 5.41 remain FITTED. Footings canonical (a0 = 9.3603e-11 m s⁻²) and alt (1.1312e-10 m s⁻²) are
never pooled. No network. Nothing written outside
`deepseek_push/AGENTS_2026_12_09_WAVE7/G0B_FIRST/`. Every number below is produced by
`g0b_action.py`, `g0b_numbers.py` or `g0b_verify.py`, or is read from a committed file named inline;
the merged record is `numbers.json`.

---

## 1. The question, and the record it has to answer

Wave 7's Lane 1 (`WAVE7_BRIEF.md`) asks for the cold charge to be **derived** from the one-object
action: `Psi = (phi/sqrt2) e^{i theta}`, `J^mu = |q| u^mu`, `grad_mu J^mu = 0`, with the
third-caustic crossing the place where the clock's `u^mu` becomes null and the phase is forced. The
kill is explicit: **if the modulus's own solution cannot produce 5.41 without a hand-drawn layout,
G0b stays FAILS.**

G0b's line on the record is one sentence (`closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md`
row G0): *"rule 6's charge derived from the action's own clock flow (now 1-7 % of it)"*. The row is
**FAILS / FAILS** today; the deciding number is `G0b: the clock's own flow gives 1-7 % (2-12 %
seeded) of rule 6's charge`; kappa and 5.41 are FITTED (`FORM_B_SIX_RULES.md` §2); and the joint is
CLOSED in the member sense (`JCL1`; `FORM6` §3).

Two record routes are already shut and this lane does not reopen them:

- **R6CONV** (caustic conversion): a constructed member that creates charge at the crossing delivers
  `3.4e-8` to `8.2e-6` of the demand, and the required coupling is 1e5–3e7 times its physical
  maximum. Its second obstruction is a counting one: `DeltaM/M_b = 6.74` to `27.96` against the whole
  primordial budget 5.41.
- **EXTFIELD** (external field at the caustic): the delivered fraction is unchanged at the Milky
  Way's field to two decimals, and 100 % would need `0.697-1.913 a0` at R_3 with a caustic that
  survives the host tide — a squeeze no recorded system escapes.

What is left is the route SYNTH2 named: one object, so there is nothing to "deliver into". This lane
tests that route on its own terms.

---

## 2. The model, and what the action gives exactly

    S = Int d^4x sqrt(-g) [ (1/2) g^{uv} d_u sigma d_v sigma + (sigma^2/2) g^{uv} d_u theta d_v theta
                            - V(sigma) ] + S_m[g_munu]

`Psi = (sigma/sqrt2) e^{i theta}`, `sigma >= 0`. `S_m` couples to the metric only (rule 1).

**A. The current is the theta equation** (`g0b_action.py` A; Lean `j_sq`…`caustic_bc`). For
`theta -> theta + C`, Noether gives

    J^mu = sigma^2 g^{uv} d_v theta ,        grad_mu J^mu = 0  <=>  the theta field equation.

This is checked symbolically in a **general diagonal metric** (not in a gauge): the Euler–Lagrange
expression of the phase sector equals `sqrt|g| grad_mu J^mu` identically (`A1`, simplified = 0).

**B. The fluid variables** (`B1`–`B5`). With `X := g^{uv} d_u theta d_v theta`:

    J^2 = sigma^4 X ,     |q| = sigma^2 sqrt(-X) ,     u^mu = J^mu/|q| ,     u^2 = -1 ,
    J^mu = |q| u^mu .

All five identities are exact. So the brief's model is the action's own decomposition, not an extra
assumption — **given** `X < 0` (the standing clock). The charge quantum's mass is not fixed here;
K1_CMB's A2 reading (`rho = n mu`, so one quantum weighs `mu`) is carried where it matters.

**C. The null-caustic identities** (`C1`–`C5`; Lean `null_iff`, `flux_eq`, `caustic_bc`). Because
`J^2 = sigma^4 X`:

- the clock is null exactly where the current is null: `X = 0 <=> J^2 = 0` (for `sigma != 0`);
- the flux through a level set of `theta` (normal `d_mu theta`) is

      J^mu d_mu theta = sigma^2 X ,

  so on the caustic it **vanishes identically**. The caustic is a characteristic surface of the
  theta equation (the principal symbol is `g^{uv}k_u k_v = X`), and the charge flow is tangent to it.

One consequence deserves a sentence, because it is the opposite of the intuitive picture: at the
caustic the **clock-frame charge density vanishes** (`|q| = sigma^2 sqrt(-X) -> 0`) while the
current stays regular (`J^mu = sigma^2 d^mu theta` is finite for C¹ `theta`). The caustic is not a
place where charge piles up. It is a place the charge *cannot cross*.

**D. A2 forces the quadratic potential, and with it the flat direction** (`D1`–`D3`). K1_CMB's A2
(`rho = |q| c^2`, i.e. `rho = n mu` at every amplitude) gives, exactly,

    V(sigma) = mu^2 sigma^2 / 2 ,     p = 0 identically ,     m_r^2 = V'' - mu^2 = 0 .

This is the completion K1 used to pass the CMB line. It is also — and this is the lane's central
observation — the completion whose charge is **not fixed**.

---

## 3. The charge per baryon: conserved, and free

### 3.1 Conserved

Both currents redshift as `a^-3`: `J^mu = sigma^2 d^mu theta` with `theta' = mu` gives `n = sigma^2 mu`,
and charge conservation gives `n ∝ a^-3`; baryons are conserved by rule 1, `n_b ∝ a^-3`. Hence

    xi := |q| / n_b  is constant along the flow,  u^mu d_mu xi = 0 ,

and in FLRW `xi` is exactly `a`-independent (`I3`, `I4`; Lean `ratio_const`, `ratio_common_scale`).
That is the whole of rule 2, and it is exact. (`xi` is the record's `X`; the letter `X` is kept above for the clock norm
`g^{uv}d_u theta d_v theta`, which is a different object.)

### 3.2 Free: the scaling symmetry

With `V = mu^2 sigma^2/2` the modulus sector is

    sigma:  box sigma - sigma (d theta)^2 + mu^2 sigma = 0        (degree 1 in sigma)
    theta:  grad_mu (sigma^2 d^mu theta) = 0                       (degree 2 in sigma)

so for **every** `lambda > 0`

    (sigma, theta) solves  =>  (lambda sigma, theta) solves ,    and   |q| -> lambda^2 |q| .

Both equations are verified homogeneous (`E1`–`E3`; Lean `eom_homogeneous`, `eom_scale`,
`charge_scales`, `theta_eom_scale`, `charge_is_free`). The two field equations are integrated
numerically in a fixed background and `Q = a^3 sigma^2 theta'` is conserved to `3.0e-12` with **no
conservation imposed on the solve** (`g0b_verify.py` V1); the scaled solution satisfies the same
equations to the integrator's noise floor and its charge is `49.000000` times the original for
`lambda = 7` (V2, `lambda^2 = 49.000000`).

At fixed metric the symmetry is exact. In the coupled system the rescaling changes `T_uv` and hence
`H(z)`, so it is not an exact symmetry of the whole system — but the expansion is precisely what the
data fix (H0 and Omega_d), so the metric sector can only *measure* the share, not predict it. Either
way the share is a measurement, not a prediction.

The symmetry holds **iff** `V` is exactly quadratic: homogeneity `V'(lambda sigma) = lambda V'(sigma)`
for all `lambda, sigma` forces the cubic, quintic, … coefficients to vanish (`E4`, sympy, exact). And
a quartic breaks it at the witness `(lambda, sigma) = (2, 1)` unless `beta = 0`
(Lean `quartic_breaks_scaling`).

**So the charge per baryon is a one-parameter family, and no equation of the action selects a
member** (`any_charge_reachable` in Lean: for any two positive charge densities there is a `lambda`).
The family spans everything:

| `sigma` | `rho_q/rho_b` (mu = 1e-22 eV) |
|---|---|
| 1 eV | 5.5241e-33 |
| 1e-15 eV | 5.5241e-63 |
| 1e15 eV | 5.5241e-3 |
| 3.1294e16 eV | **5.4100** |
| 1e30 eV | 5.5241e27 |

(`g0b_numbers.py` §2.) The model "can produce 5.41" in exactly the sense that one `lambda` does it:
`lambda = 3.1294e16`. That is a fit with one free number, which is what FITTED means.

### 3.3 What 5.41 is, in numbers

The record's share, 5.41, is the cosmic **mass** ratio, not a count of quanta (`R6CONV` §6.1: "rule 5's
5.41 is a mass ratio"; rule 5's own words are "5.41 times the baryons that fell into it"): F1A's B2
cold best fit gives
`R = Omega_d/Omega_b = 0.1209/0.02236 = 5.4070` (record: 5.410), with
`rho_b0 = 4.2000e-28` and `rho_q0 = 2.2709e-27 kg/m3` (`g0b_numbers.py` §1). The amplitude the share
requires is `sigma0 = sqrt(rho_q)/mu`:

| `mu` (eV) | `sigma0` (eV) | `sigma0/mu` | `sigma0/M_Pl` | `n_q/n_b` |
|---|---|---|---|---|
| 1e-22 | 3.1286e16 | 3.129e38 | 2.562e-12 | 5.073e31 |
| 3.340e-23 (forest) | 9.3670e16 | 2.804e39 | 7.672e-12 | 1.519e32 |
| 1.056e-24 (CJ1) | 2.9627e18 | 2.806e42 | 2.427e-10 | 4.804e33 |

Two things follow, and both are worth stating plainly.

- **The record's "5.41 units of charge per baryon" is a mass ratio.** In units of the quantum it is
  `5.41 m_p/mu = 5.07e31` for `mu = 1e-22 eV`. Nothing is quantized in units that make 5.41 the count,
  so there is no "charge quantum" for a winding argument to fix.
- **The required amplitude is 38 to 42 orders above the condensate mass.** That is the *hand* in the
  hand-drawn layout, in field language: `sigma0` is chosen to give 5.41, and no equation fixes it.

---

## 4. The 5.41 ratio: what a derivation would need, and why this action cannot give it

A derivation needs one of three things:

1. **A charge-fixing potential.** A `V` whose stationary point fixes `sigma0` at a nonzero value
   would fix the share at `sigma0^2 mu / n_b`. Section 5 shows the CMB line forbids this at the
   `1e-6` level.
2. **A boundary condition at the third caustic** that fixes the charge. Section 6 derives the actual
   condition; it fixes the *transport*, not the *value*.
3. **A link between the charge and the baryon number** (a genesis term). The action has none: the
   theta-shift symmetry and the matter phase symmetry are independent, so `Q` and `N_b` are separately
   conserved and their ratio is an initial condition — the same status as the baryon-to-photon ratio.
   R6CONV's conversion member is exactly such a link, and it is a NO-GO.

None of the three is available, so the ratio is not derived. That is not "we failed to find a
derivation": it is a property of the solution set (§3.2), and it is stable against the only
completion the CMB admits (§5).

---

## 5. The CMB constraint, checked: K1's pass holds, and it costs the charge

### 5.1 K1's pass reproduced

At `z = 1100` (`a = 9.082652e-4`, `H = 5.1744e-14 1/s`, `rho_d = 3.0308e-18 kg/m3`,
`rho_d/rho_tot = 0.6330`; `cH/a0 = 1.657e5 / 1.371e5` against CMB3's `1.65e5 / 1.37e5`), with
`c_s^2 = (k/a)^2/(4 mu^2)` and `mu = 1e-22 eV`:

| `k` (/Mpc) | `c_s^2` | `c_s` (km/s) | `P/G` |
|---|---|---|---|
| 0.02 | 4.957e-13 | 0.211 | 8.926e-12 |
| 0.05 | **3.098e-12** | 0.528 | 3.487e-10 |
| 0.10 | 1.239e-11 | 1.055 | 5.579e-09 |
| 0.20 | 4.957e-11 | 2.111 | 8.926e-08 |
| 0.30 | 1.115e-10 | 3.166 | 4.519e-07 |

`c_s^2(0.05) = 3.0983e-12` against K1's committed `3.098e-12`. `P/G = 1` sits at
`c_s^2 = 8.8864e-3`, `0.889` of L185's committed third-peak edge `1e-2` — the same calibration K1
recorded. The Jeans length is `2.131 pc` physical (`2.346 kpc` comoving), reproducing K1.
`g0b_verify.py` V5 recomputes the same number by an independent unit path (`hbar c`) and the same
threshold.

The mass premise is reproduced exactly: at the largest CMB `k = 0.3 /Mpc`,

| line | `mu` threshold (eV) | K1's value |
|---|---|---|
| CJ1 cold-sector `c_s^2 <= 1e-6` | **1.0561e-24** | 1.056e-24 |
| third-peak edge `1e-2` | 1.0561e-26 | 1.056e-26 |
| forest `1e-9` | 3.3398e-23 | 3.340e-23 |

At the threshold `c_s^2(0.3) = 1.0000e-6`; at `mu = 1e-22 eV` it is `1.1154e-10`, `1.1e-4` of the
line. **So the sound-speed test passes, conditional on `mu >= 1.06e-24 eV`.**

### 5.2 The price: the same line forbids a fixed amplitude

K1's formula is `c_s^2 = m_r^2/(m_r^2 + 4 mu^2)` with `m_r^2 = V''(sigma0) - mu^2` (re-derived here
from the determinant, `F1`, and checked against a numerical root of the determinant in `V4a`). The
formula is K1's linearisation around a background with `theta' = mu`; it holds for **any** `V`, so
what follows is a statement about the CMB line, not about A2. For a quartic
`V = mu^2 sigma^2/2 + beta sigma^4/4`:

- `beta = 0`: `m_r^2 = 0`, `c_s^2 = 0`, amplitude free (`free_branch`);
- `beta != 0` with a nonzero stationary amplitude: `beta sigma0^2 = -mu^2`, `m_r^2 = -3 mu^2`,
  `c_s^2 = -3` — an exact gradient instability (`quartic_stationary`, `quartic_mr2`, `quartic_cs2`);
- `beta > 0`: no nonzero stationary amplitude at all.

And the CMB line on any amplitude-fixing quartic (`cj1_bound`, sympy `G`):

    c_s^2 = 3 b s^2 / (3 b s^2 + 4 mu^2) <= 1e-6   =>   beta s^2 / mu^2 <= 4/2999997 = 1.3333e-6 .

| `beta s^2/mu^2` | `c_s^2` | × the CJ1 line |
|---|---|---|
| 0 | 0 | 0 |
| 1e-6 | 7.500e-7 | 0.750 |
| **1.3333e-6** | **1.000e-6** | **1.000** |
| 1e-4 | 7.499e-5 | 75.0 |
| 1e-2 | 7.444e-3 | 7.44e3 |
| 0.1 | 6.977e-2 | 6.98e4 |
| **1** | **0.4286** | **4.29e5** |

**So an amplitude-fixing term must be a part in 750,000 of the mass term to pass the CMB, and an O(1)
quartic misses the line by `4.3e5`.** The CMB-compatible member of this family is the one whose
amplitude is free. This is the K1/G0b dichotomy in one line:

> **K1 passes <=> the amplitude is fixed by nothing larger than 1.3e-6 of the mass term — i.e.
> effectively free.**

The same statement in the other direction: any potential that fixes the share must contribute
`V'' - mu^2 = O(mu^2)` at the background point, which puts `c_s^2` at `O(0.1-1)`, five to six orders
above the cold-sector line. There is no member with both.

---

## 6. The third-caustic boundary condition: derived, and it is not rule 6's

### 6.1 The condition

Take the brief's premise: the third-caustic crossing is where the clock's `u^mu` becomes null, i.e.
`X = 0` on the crossing surface `Sigma_3 = {theta = theta_3}`. Then, exactly:

1. `J^2 = sigma^4 X = 0` on `Sigma_3`: the current is null there (`null_iff`).
2. The flux through `Sigma_3` is `J^mu d_mu theta = sigma^2 X = 0` (`flux_eq`, `caustic_bc`): the
   caustic is **impermeable** to the charge.
3. The phase is **forced** onto a null characteristic. In 1+1 the algebra is exact: factorising
   `X = (theta_r - theta_t)(theta_r + theta_t) = 0`, continuity of `theta_t/theta_r` on a connected
   domain makes the sign constant, and `theta_t = ± theta_r` integrates along the characteristic to
   `theta = f(t - r)` or `f(t + r)`. The polynomial case is proved exactly in sympy (`H1`, `H2`: the
   quadratic solutions of `X = 0` are exactly `F(t ± r)`, and a two-way sum is null only where
   `F'G' = 0`); the C² case is the characteristic lemma stated below.
4. The interior charge is therefore **frozen at the crossing value** (Lean `closed_chain`,
   `discrete_conservation`: the interior changes sum to the boundary flux, and a closed chain
   conserves its total).

**Lemma (the phase is forced).** Let `theta ∈ C²(Omega)` on a connected open `Omega ⊂ R²`, with
`(d_t theta)^2 = (d_r theta)^2` and `d_r theta != 0` on `Omega`. Then `theta = f(t - r)` or
`theta = f(t + r)` on `Omega`.
*Proof.* `theta_r = ± theta_t` pointwise; `theta_t/theta_r ∈ {±1}` is continuous, hence constant on
`Omega`; then `d/ds theta(t+s, r∓s) = theta_t ∓ theta_r = 0`, so `theta` is constant along the
characteristic and equals its value at `r = 0`, i.e. a function of `t ± r`. ∎

(The lemma is not formalised in Lean: it is analysis, not the algebra the brief requires. It is
verified in the polynomial case in sympy and in the second case numerically in `V3c`.)

### 6.2 What it implies, quantitatively

Rule 6 demands **100 % of `C_law(R_3)`** inside `R_3`. The derived condition says the interior holds
the charge that was swept before the crossing. CSD1 measured that ratio per cell; R6CONV's budget
carries it forward. Reading `r6conv_budget.json` (`g0b_numbers.py` §5):

| | canonical | alt |
|---|---|---|
| `D_3 = Q_flow/C_law(R_3)`, z = 0 | 0.01709 – 0.06805 | 0.01552 – 0.06159 |
| `D_3`, all 36 cells | 0.0095 – 0.0681 | 0.0086 – 0.0616 |
| mass boost needed, `1/D_3` (z = 0) | 14.69 – 58.52 | 16.24 – 64.44 |
| **amplitude boost needed, `1/sqrt(D_3)`** | **3.83 – 7.65** | **4.03 – 8.03** |
| `C_law(R_3)/M_b`, z = 0 | 7.229 – 28.448 | 7.988 – 31.325 |
| `DeltaM/M_b`, z = 0 | 6.737 – 27.962 | 7.496 – 30.839 |
| `DeltaM/M_b / 5.41`, z = 0 | 1.245 – 5.169 | 1.386 – 5.700 |

The `0.0095–0.0681` range is the record's own "1–7 %" (`FORM6` [Q14]), reproduced from the committed
per-cell table. Since `Q ~ sigma^2` at fixed phase profile, holding rule 6's charge requires the
modulus amplitude inside `R_3` to be **3.8 to 8.0 times** the swept value — a radial profile
`sigma(r) = sqrt(rho_ph(r))/mu` chosen to match the law's phantom density. **That is the hand-drawn
layout, in field language.**

### 6.3 The trilemma

For the one-object reading to close G0b, the cold charge must *be* the law's halo. Three ways to read
that, and all three fail:

- **`|q|(r) = rho_ph(r)` as a functional identity.** The modulus's equations give
  `|q| = sigma^2 mu^2` with `sigma0` free (homogeneous) or `sigma(r)` free (inhomogeneous); the
  identity holds only for the tuned profile of §6.2. A tuned profile is a drawn layout.
- **`Q_in = C_law(R_3)` as a boundary condition.** The derived condition gives the swept charge,
  `D_3 = 0.0095–0.0681`, not 1 (§6.2).
- **No comparison at all** (the field's charge simply *is* the layout). Then the law's halo is not
  sourced by the charge, and the "one object" claim — the whole content of the candidate — is false.

So the boundary condition is derivable, and it does not deliver rule 6. It delivers the deficit.

---

## 7. The kill, met

The brief's kill: *if the modulus's own solution cannot produce 5.41 without a hand-drawn layout, G0b
stays FAILS.* It cannot:

- **5.41 is not produced.** The quadratic (CMB-passing) modulus sector has an exact scaling symmetry;
  any positive share is a solution and none is selected (§3.2). The share is fixed only by data, i.e.
  FITTED, which is its recorded status.
- **The layout is still hand-drawn.** The caustic boundary condition freezes the swept charge; to
  reach rule 6's charge the amplitude must be boosted by 3.8–8.0 and the profile shaped to the
  phantom density (§6). The layout has moved from a spatial mass profile into a field-amplitude
  profile, not disappeared.
- **The CMB forbids the only escape.** A potential that fixes the amplitude must be quadratic to
  1.3e-6 of its mass term, or it fails `c_s^2 <= 1e-6` by up to 4.3e5 (§5.2).

**Therefore G0b stays FAILS.** No gate word changes here; the record's word stands, and this lane's
word is that the one-object route does not move it.

What would change it — and why none is available in this action family:

| route | what it needs | status |
|---|---|---|
| a charge-fixing `V` | `V''(sigma0) - mu^2 = O(mu^2)` | excluded by CJ1 at `4.3e5` (§5.2) |
| a caustic boundary condition | `Q_in = C_law(R_3)` | the derived BC gives `D_3`, not 1 (§6) |
| a genesis link `Q <-> N_b` | a term breaking the theta shift | R6CONV's member: NO-GO (energy and counting) |
| a UV initial condition | `sigma0` fixed at some early epoch | an initial condition, not a derivation |

---

## 8. What is proven, what is assumed, what is not done

**Proven exactly (sympy, asserted; `g0b_action.py`, exit 0, 29 checks; mutant exit 1, 7 checks
fail):** the current is the theta equation in a general diagonal metric; `J^2 = sigma^4 X`;
`J^mu d_mu theta = sigma^2 X`; A2 forces `V = mu^2 sigma^2/2` and `p = 0`; the modulus sector is
homogeneous under `sigma -> lambda sigma` and the charge scales by `lambda^2`; the symmetry holds iff
`V` is quadratic; `c_s^2 = m_r^2/(m_r^2+4mu^2)`; the quartic dichotomy (`c_s^2 = 0` free, `-3` fixed,
no nonzero stationary point for `beta > 0`); the CJ1 bound `beta s^2/mu^2 <= 4/2999997`; the eikonal
in the polynomial case; the discrete conservation identity and the ratio.

**Verified numerically (independent path, numpy/scipy):** `Q` conserved to `3.0e-12` with no
conservation imposed; the scaled solution solves the same equations at the noise floor and its charge
is `lambda^2` times; null phase gives null current and zero flux to machine precision; the dispersion
against the closed form at `k = 1e-4`; the CMB numbers by a second unit path. (`g0b_verify.py`,
exit 0; mutant exit 1 with a 5.4 drift.)

**Lean (`G0B.lean`, exit 0, 21 theorems, zero `sorry`, 21 `#print axioms` lines, all on subsets of
`{propext, Classical.choice, Quot.sound}`, no `sorryAx`; `G0B_MUTATE.lean` exit 1: 9 altered
statements, 10 theorems failing, 11 errors):** the algebraic core of §2–§6 — `j_sq`, `null_iff`, `flux_eq`, `caustic_bc`,
`ratio_const`, `ratio_common_scale`, `eom_homogeneous`, `eom_scale`, `charge_scales`,
`theta_eom_scale`, `charge_is_free`, `any_charge_reachable`, `quartic_stationary`, `quartic_mr2`,
`quartic_cs2`, `quartic_breaks_scaling`, `free_branch`, `cj1_bound`, `sum_range_telescope`,
`discrete_conservation`, `closed_chain`.

**Assumed, and flagged:**

1. **P1, the brief's identification:** the third-caustic crossing is where `u^mu` becomes null. This
   is *not* derived from FLD1's shell dynamics, where the caustic is a fold of the shell flow (a
   density divergence), not a null surface. If the crossing is a fold rather than a null surface, the
   boundary condition of §6.1 does not apply — and then nothing in this action fixes the charge
   either, so G0b fails for the same reason with one fewer derived statement.
2. **P2, the A2 background:** `theta' = mu` constant and `V = mu^2 sigma^2/2` (K1's completion). For a
   free massive field `theta'` is only approximately constant; the scaling symmetry of §3.2 is exact
   at fixed `theta`, which is all the argument uses.
3. **P3, one quantum weighs `mu`** (K1's reading). The mass ratio 5.41 does not depend on it; the
   quantum-count column of §3.3 does.
4. **P4, `sigma0` constant in the background** and the phase profile fixed when comparing amplitudes
   in §6.2. The comparison is a ratio of charges at fixed profile, so it is the weakest reading.

**Not done, and named:** no global (non-perturbative) solution for `theta` across the caustic; no
relativistic completion of a fold-type caustic; no Boltzmann run (K1's line is the record's); no
attempt to build the charge-fixing term the table in §7 forbids; no Lean formalisation of the C²
characteristic lemma.

---

## 9. Reproduction

```
cd deepseek_push/AGENTS_2026_12_09_WAVE7/G0B_FIRST
python3 g0b_action.py            # sympy: the action, current, caustic, scaling, dichotomy   exit 0
MUTATE=1 python3 g0b_action.py   # the false current: 7 checks fail                           exit 1
python3 g0b_numbers.py           # the share, the amplitude, the CMB, the rule-6 cells        exit 0
MUTATE=1 python3 g0b_numbers.py  # an O(1) quartic claimed to pass CJ1                         exit 1
python3 g0b_verify.py            # independent numpy/scipy path                                exit 0
MUTATE=1 python3 g0b_verify.py   # a non-conserving clock: Q drifts 5.4                         exit 1
python3 make_numbers.py          # -> numbers.json

cd fable_independent_2026/lean_2026
lake env lean deepseek_push/AGENTS_2026_12_09_WAVE7/G0B_FIRST/G0B.lean
      # exit 0, 21 theorems, no sorry, axioms subsets of {propext, Classical.choice, Quot.sound}
lake env lean deepseek_push/AGENTS_2026_12_09_WAVE7/G0B_FIRST/G0B_MUTATE.lean
      # exit 1, 11 errors (the false twin)
```

No criteria file is pre-committed: this is a derivation lane, not a graded test. Its claims are exact
identities, and each is asserted in a script (sympy), re-checked on an independent path (numpy), or
carried by a Lean theorem with an axiom audit — the three ways the claim can fail are all executable.

---

## 10. What this does to the unified hypothesis (for the parent)

- **G0b is not repaired by the one-object reading.** The candidate's G0b claim ("with one object
  there is nothing to deliver into") is true as a statement about *transport* and false as a statement
  about *value*: the field equations leave the charge free, and the caustic freezes the swept charge.
  The brief's kill is met.
- **The K1 pass and the charge are mutually exclusive in this action family** (§5.2). Any future
  candidate that keeps `c_s^2 <= 1e-6` must keep the charge free; any candidate that fixes the charge
  must lose the CMB line by five to six orders. That is a sharper statement than "5.41 is fitted": it
  says *why* it must stay fitted.
- **The G2 band-pass is untouched by this lane.** Nothing here bears on `S(q)` or on the wide-binary
  row; this lane's numbers neither help nor hurt that structure.
- **The ceiling.** G0b is one of the two live repair routes named in `LEAN_CLOSURE`'s
  `ceiling_generic`. This lane closes it in the one-object direction: the route needs a
  charge-fixing term that the CMB excludes at `4.3e5`. Unless another route appears, the repair
  ceiling **11 / 4 / 2** is not reachable, and the form's **10 / 5 / 2** stands.

---

kappa = 1/2 FITTED. 5.41 FITTED. Rule 5 and rule 6 are rules, not solutions of the action.
**G0b stays FAILS. No gate word changes. Adopts nothing. Not a derived closure.**
