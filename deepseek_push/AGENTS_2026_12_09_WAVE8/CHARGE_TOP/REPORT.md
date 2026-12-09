# CHARGE_TOP — the topological/quantized selection: proposed, derived, and killed

**Word: NO SELECTION. G0b stays FAILS.** Five candidate structures are proposed and carried as far
as their algebra and the record's own numbers allow: a winding number at the third caustic, a
discrete symmetry, the horizon's charge-to-baryon ratio, a boundary term, and a second scalar with
a quantized charge. **Four are excluded, and the fifth reproduces 5.41 only by relocating the fit
from a share to a 5.073 GeV mass.** No route selects the charge from the structure, so the brief's
kill is met: G0b stays FAILS.

Information and candidate physics only. **Adopts nothing. Changes no gate word.** kappa = 1/2 and
5.41 remain FITTED. Footings canonical (a0 = 9.3603e-11 m s⁻²) and alt (1.1312e-10 m s⁻²) are
never pooled. No network. Nothing is written outside
`deepseek_push/AGENTS_2026_12_09_WAVE8/CHARGE_TOP/`. Every number below is produced by
`charge_top_action.py`, `charge_top_numbers.py` or `charge_top_verify.py`, or is read from a
committed file named inline; the merged record is `numbers.json`.

---

## 1. The question, and the exact shape of the obstruction

G0B_FIRST left the one-object modulus with a conserved current, an exact third-caustic boundary
condition, and a **flat direction**: with `V = mu^2 sigma^2/2` the modulus-sector equations are
homogeneous under `sigma -> lambda sigma`, so the charge density `n = sigma^2 mu` scales by
`lambda^2` and any positive share is a solution. K1_CMB passes *because* the potential is exactly
quadratic: the same flat direction that frees the charge sets `m_r^2 = V'' - mu^2 = 0` and the cold
sound speed to zero. A quartic that fixes the amplitude is bounded by the CJ1 line at
`beta s^2/mu^2 <= 1.3333e-6`; an O(1) quartic (`c_s^2 = 3/7`) misses it by `4.2857e5`.

So the question is whether a **topological or quantized** structure can do what the potential may
not: fix `n_q/n_b` without adding an amplitude-fixing term. The brief names five candidates. This
lane carries all five, and one theorem covers all five at once.

### 1.1 The master theorem

Write the share as the product it is:

    R := rho_q/rho_b = (n_q/n_b) (m_q/m_p) .                                    (T)

- `n_q/n_b` is a **number** ratio. Quantization — a winding number, an integer of a discrete
  symmetry, a horizon integer, an anomaly coefficient — can only act here. It makes
  `n_q/n_b` an integer or a rational.
- `m_q/m_p` is a **mass** ratio. In the one-object model `m_q = mu`, and the CMB constrains `mu`
  only from below: `mu >= 1.0561e-24 eV` (CJ1), with no upper bound inside the model. So
  `m_q/m_p` is free over more than thirty decades.
- Therefore **for every integer `q` there is a mass `m_q = R m_p/q` that reproduces the observed
  share exactly** (checked on `q = 1..12`, residual `< 1e-12`). Quantization never
  over-determines `R`. It over-determines `R` only if `m_q/m_p` is independently fixed — and
  fixing it requires either a new mass scale (not in the action) or a potential (excluded by
  CJ1).

This is the exact content of the kill, and it is algebraic (`S6`, `ChargeTop.master_identity`,
`ChargeTop.quantization_insufficient`). The five routes below are the brief's five candidates; each
fails at one of the two factors.

    R = 5.406976744186046  (Omega_d/Omega_b, 0.1209/0.02236; F1A B2, as in G0B)
    rho_q0 = 2.2709e-27 kg/m3,  rho_b0 = 4.2000e-28 kg/m3,  n_b0 = 0.2511 /m3
    the amplitude that gives it: sigma0 = 3.1286e16 eV at mu = 1e-22 eV (G0B, reproduced)

### 1.2 Topological blindness (the same theorem in field language)

A topological invariant of the configuration is a functional of the **phase** `theta` (a winding,
a Maslov index, a Chern number, any boundary integral of the theta-sector). The scaling that moves
the charge acts on the **modulus**: `sigma -> lambda sigma` at fixed `theta`. Hence

- `T(theta)` is invariant under the scaling, identically;
- `Q = sigma^2 mu` scales by `lambda^2`;
- so **no function `F` exists with `Q = F(T)`**: at fixed `theta`, `Q` runs over every positive
  value (`S2`; `ChargeTop.charge_not_a_function_of_topology`, `topology_does_not_fix`).

The proof is two lines: two configurations with the same phase and amplitudes `1` and `2` carry
`mu` and `4 mu`; a function of `T` would have to equal both. This is the lane's structural result,
and every route below is an instance of it: topology labels the phase, the charge is the modulus.

---

## 2. Route A — a winding number at the third caustic

### 2.1 What a winding actually fixes

Take `theta = mu t + w phi`. The clock norm is

    X = -mu^2 + (w/r)^2 ,

so the null caustic at `r = R_3` forces

    mu = w / R_3                                                               (A1)

exactly (`S4`; `ChargeTop.null_at_winding`). The winding fixes the **frequency**, not the
amplitude. The scaling `sigma -> lambda sigma` at fixed `theta` leaves `w`, `X` and the caustic
surface untouched and moves the charge by `lambda^2`: the winding is blind to the charge. This is
§1.2 with `T = w`.

### 2.2 The number: the record's own caustic radii kill it

The record carries 36 third-caustic cells **per footing** (9 masses × 4 redshifts;
`R6CONV/numbers.json`), 72 in all. At `w = 1`, (A1) gives `mu = 1/R_3`:

| quantity | canonical |
|---|---|
| `R_3` range | 0.782 – 167.38 kpc |
| `mu(w=1) = 1/R_3` | 3.821e-29 – 8.174e-27 eV |
| `w` needed to reach CJ1 (`mu >= 1.0561e-24 eV`) | **129.2 – 27 643** |

The alt footing's `R_3` differs by at most 0.7 % and gives the same verdict.

- **`mu` is one number for the field; `w/R_3` varies by a factor 214 across the record's own
  cells.** A topological invariant cannot track a factor 214: a fixed `w` would make `mu` vary by
  214 across systems. Equivalently, `(mu, w)` fixes one radius exactly (`ChargeTop.one_radius`),
  and the record's caustic does not sit at one radius.
- At the **tightest** cell (0.782 kpc), one winding gives `mu` a factor **129** below the CJ1 line.
  Passing CJ1 at `w = 1` needs `R_3 <= 6.055 pc`; the record's smallest caustic is 782 pc.
- The time-circle variant (`theta` compact in time, `mu = 2 pi N/T_0`) gives `mu = 9.03e-33 eV` at
  `N = 1` and needs `N = 1.169e8`.

### 2.3 The even more generous reading: the winding is the charge

Suppose the winding fixes the **total** charge as well: `Q = w`. Then `n_q = w/V` and, with (A1),
`m_q = mu = w/R_3`, so

    R = 3 w^2 / (4 pi R_3^4 rho_b) ,        E_grad/M = (3/2) w^2/(mu R_3)^2 = 3/2 .       (A2)

The second equality is exact and is the tell: `mu R_3 = w` makes the gradient energy **3/2 of the
rest mass** — the configuration is relativistic, not dust. The first equality gives the numbers:

| log M_b, z | `R(w=1)` | `w` needed for 5.41 | `E_grad/M` |
|---|---|---|---|
| 8.0, 0.0 | 1.385e-98 | **1.976e49** | 3/2 |
| 8.0, 2.2 | 2.505e-96 | 1.469e48 | 3/2 |
| 8.0, 4.4 | 5.887e-94 | 9.584e46 | 3/2 |

A single quantum of a 1e-22 eV field spread over an 11 kpc halo gives a share
`R(w=1) = 1.385e-98`. To reach 5.41 the winding must be `~2e49`, at which point the field is
relativistic — excluded by the cold-sector premise itself (`w = 0`, K1's `m_r = 0`). Separately,
the halo actually holds `C_law(R_3)/mu = 3.17e97` quanta at `mu = 1e-22 eV`, and identifying those
with the winding gives `E_grad/M = 4.90e184`: unbound by 184 orders (`S5`,
`ChargeTop.winding_energy`).

**Route A: EXCLUDED** — sigma-blind by §1.2, and quantitatively dead at all 72 cells.

---

## 3. Route B — a discrete symmetry

### 3.1 A symmetry orbits; it does not select

A symmetry of the action maps solutions to solutions **with the same charge** (the `Z_2` and the
U(1) phase rotation both preserve `sigma`). It can never fix a value; it can only relate values. To
select an amplitude a symmetry must have a **fixed point at a nonzero amplitude**, and neither
class of symmetry does:

1. **Symmetries of the action that act on `sigma`.** A pointwise symmetry must preserve
   `V`, so `(f s)^2 = s^2`, i.e. `f s = +-s`. That `Z_2` leaves `|sigma|` — hence the charge —
   exactly unchanged (`S3.4`–`S3.5`; `ChargeTop.potential_symmetry_is_Z2`, `Z2_leaves_charge`).
   The U(1) phase rotation is the other symmetry of the action, and it preserves `sigma` too.
2. **Symmetries of the equations.** The modulus equation is homogeneous of degree one, so
   `sigma -> lambda sigma` maps solutions to solutions. Any pointwise symmetry of that equation is
   multiplicative: `f(lambda s) = lambda f(s)`, i.e. `f(s) = c s`. A nonzero fixed point forces
   `c = 1` — the identity. A genuine scaling (`c != 1`) has **no** fixed point on `s > 0`; its only
   fixed point is `s = 0`, the vacuum, with no charge
   (`S3`; `ChargeTop.homog_sym_is_scaling`, `homog_sym_fixed_is_id`, `scaling_no_fixed_point`).

So no discrete symmetry of the quadratic action selects an amplitude. A phase symmetry
(`theta -> theta + 2 pi/n`) is worse: it is a symmetry by construction, so it moves the phase and
leaves `Q` fixed.

### 3.2 A charge-locking discrete symmetry: the share becomes a mass ratio

The one discrete structure that *does* touch the number is a symmetry that **locks** the dark
charge to the baryon number: `n_q/n_b = q`, an integer. Then (T) reads `R = q m_q/m_p`, and the
share is a mass ratio with a quantized integer in front:

| `q = n_q/n_b` | `m_q = R m_p/q` (GeV) |
|---|---|
| 1 | **5.0732** |
| 2 | 2.5366 |
| 3 | 1.6911 |
| 5 | 1.0146 |
| 12 | 0.4228 |

The exact mirror (`q = 1`, `m_q = m_p`) gives `R = 1`: 5.41 units are not a mirror sector
(`ChargeTop.mirror_share`, `mirror_is_not_the_share`). And every `q` reproduces 5.41 with a
different mass: the integer selects nothing; the mass carries the value.

**Route B: EXCLUDED** — vacuous as a symmetry (only `s = 0` is selectable), and as a locking it
renames the fit to `m_q`.

---

## 4. Route C — the ratio of the horizon's charge to the baryon number

### 4.1 The ratio is the mass ratio in quanta

With `R_H = c/H0`,

    V_H = 1.0830e79 m3,   N_b = n_b V_H = 2.7194e78,
    N_q = rho_q V_H/mu = 1.3796e110 (mu = 1e-22 eV),
    N_q/N_b = 5.0732e31 = R m_p/mu                                            (C1)

(`S8`; `ChargeTop.horizon_ratio`). The "horizon ratio" is not a new integer: it is the share
multiplied by `m_p/mu`, i.e. 5.41 in different units. That is exactly G0B's quantum column.

### 4.2 No natural horizon integer

For `rho_q V_H = N_H mu` to give 5.41 the horizon must hold `N_H = 1.3796e110` (at `mu = 1e-22 eV`)
or `1.3063e112` (at the CJ1 threshold) — a factor 95 apart, tracking `mu`. The horizon's natural
integers are nowhere near:

| integer | value | `mu` it would imply | vs CJ1 line |
|---|---|---|---|
| de Sitter entropy `pi R_H^2/l_P^2` | 2.2654e122 | 6.090e-35 eV | **5.77e-11** (fails) |
| CMB photons in the horizon | 4.4481e87 | 3.102 eV | 2.94e24 |
| baryons in the horizon | 2.7194e78 | 5.073e9 eV | 4.80e33 |
| horizon mass / Planck mass | 4.2459e60 | 3.249e27 eV | 3.08e51 |

And the equation `rho_q V_H = N_H mu` has **two unknowns and one target**: for every integer `N_H`
there is a `mu` that reproduces 5.41. The integer selects nothing.

**Route C: EXCLUDED** — the ratio is the mass ratio in quanta (§1.2 by another name); the one
natural integer that could be called topological (the entropy) sits at `5.8e-11` of the CJ1 line,
i.e. fails it by `1.7e10`; the others "pass" only because `mu` was chosen to make the share right.

---

## 5. Route D — a boundary term

The natural boundary term of the theta-sector is the charge itself:

    S_bdy = alpha * d_mu (sigma^2 d^mu theta)  ->  alpha Q ,        Q -> lambda^2 Q .        (D1)

Under the scaling it moves by `lambda^2`, which at the amplitude that gives 5.41
(`lambda = 3.1286e16`) is `9.7879e32` — 32 decades (`S7`; `ChargeTop.boundary_scales`). A boundary
term can make the charge **topological in the sense of being a surface integral**, and a
gravitational theta-term (`theta R^R~`) has a quantized coefficient (the Pontryagin index); but
the Noether charge density is the boundary data itself, and it scales. A total derivative
re-labels the charge; it does not select it.

**Route D: EXCLUDED** — a re-label, not a selection.

---

## 6. Route E — a second scalar with a quantized charge (the only survivor)

### 6.1 The construction that does fix the share

Let a second scalar `chi` carry the dark charge, with a discrete identification making **one
quantum per baryon**: `n_chi = n_b`. Then (T) gives

    R = m_chi / m_p     =>     m_chi = 5.4070 m_p = 5.0732 GeV .                            (E1)

This is the only construction in the five that fixes the share without a potential, and it is
exact: `q = 1` reproduces 5.41 by construction (`V4`). It is also the arithmetic that
asymmetric-dark-matter models exploit: equal number densities plus a ~5 GeV quantum give the
observed 5.4.

### 6.2 The CMB: it passes by 67 orders

The CJ1 line is a bound on the sound speed of whatever carries the cold sector. For a mass
`m_chi` the K1 formula gives `c_s^2 = (k/a)^2/(4 m_chi^2)`. At `k = 0.3 /Mpc`, `z = 1100`:

    c_s^2(m_chi = 5.0732 GeV) = 4.3337e-74 = 4.3337e-68 of the CJ1 line   (67.4 orders below)

The quartic bound is **not engaged**: the mass term `m_chi^2 |chi|^2/2` is quadratic
(`beta = 0`), and the share is fixed by the *number* ratio, not by an amplitude. So route E is the
one route that is both CMB-clean and share-fixing.

### 6.3 The price, and it is the whole point

The share is "fixed" only because `m_chi = 5.0732 GeV` is **fitted**. Nothing in the record
produces 5 GeV: its energy scales are 1e-22 eV (the condensate), ~2e-3 eV (the dark-energy scale)
and kpc lengths. Route E therefore does not derive 5.41; it **trades** "5.41 FITTED" for
"`m_chi/m_p` FITTED", a 31.7-decade move:

- In the **two-field** reading the dark matter becomes 5.073 GeV quanta — a field, but with
  particle-like quanta. G7's word is "no dark-matter particle", carried today because the cold
  component is a field; whether 5 GeV quanta trip it is a gate judgement, flagged here and **not
  scored**.
- In the **one-field** reading the same number works with no second field: take the modulus's own
  `mu = 5.0732 GeV` and `n_q = n_b`. The potential is still `V = mu^2 sigma^2/2`, so K1 still
  passes (`c_s^2 = 4.33e-74`), and the share is 5.41 by construction. But the ultralight
  identification (1e-22 eV, the 25 pc healing length) is gone, and `mu = 5.07 GeV` is equally
  fitted.

**Route E: SURVIVES AS A RENAME.** It is the honest answer to "what would fix the share without a
quartic": a charge-locking symmetry and a 5.0732 GeV mass. Neither is in the record, and the mass
is a fit. For it to become a derivation, a UV completion would have to supply `m_chi/m_p = 5.4070`
as a group-theoretic ratio (a mirror sector, an anomaly coefficient). None is on record.

---

## 7. The delivery half: no charge selection can touch it

G0b's line reads *"rule 6's charge derived from the action's own clock flow (now 1-7 % of it)"*.
The second half is a transport statement, and it is untouched by everything above:

- the third-caustic boundary condition is null and impermeable, so the interior holds the **swept**
  charge: `D_3 = Q_flow/C_law(R_3) = 0.00952–0.06805` canonical, `0.00856–0.06159` alt;
- holding rule 6 needs an amplitude boost `1/sqrt(D_3) = 3.833–7.650` canonical, `4.029–8.027`
  alt (G0B §6, R6CONV);
- `D_3` is evaluated with the field at the cosmic amplitude that carries the 5.41 share — which is
  exactly the amplitude any charge selection would fix. At that amplitude the clock's own infall
  sweeps 1–7 % of rule 6's charge. Changing `D_3` needs a spatially varying amplitude *inside*
  `R_3` (the 3.8–7.6× boost), i.e. a drawn profile, not a quantum number.

So even a successful derivation of 5.41 would leave G0b failed on its own gate text. The two halves
of G0b are now both closed: the value (§1–§6) and the transport (§7).

---

## 8. The CMB ledger, route by route

The two lines the brief asks to check, and what each route does to them:

| route | fixes the share? | CJ1 line (`c_s^2 <= 1e-6`) | quartic bound `1.3333e-6` | verdict |
|---|---|---|---|---|
| A winding at `R_3` | no (fixes `mu`, not `sigma`) | **fails at 72/72 cells** (129× at best) | not engaged (`beta = 0`) | **EXCLUDED** |
| B discrete symmetry | no (only `sigma = 0` selectable) | untouched | not engaged | **EXCLUDED (vacuous)** |
| C horizon ratio | no (`N_H` and `mu` both free) | entropy integer gives `5.8e-11` of the line | not engaged | **EXCLUDED** |
| D boundary term | no (scales `lambda^2`) | untouched | not engaged | **EXCLUDED (re-label)** |
| E second scalar | **yes, if `n_chi = n_b`** | **passes by 67.4 orders** | not engaged (quadratic mass) | **SURVIVES AS A RENAME** |
| delivery (`D_3`) | — | — | — | **1–7 %, untouched** |

The kinetic route is absent by G0B: any potential that fixes the amplitude must satisfy
`beta s^2/mu^2 <= 1.3333e-6`, and an O(1) quartic misses the line by `4.2857e5`.

---

## 9. The kill, met

*If the charge is not quantized/selected by the structure, G0b stays FAILS.* It is not:

- **The structural theorem.** `R = (n_q/n_b)(m_q/m_p)`. Quantization constrains only the first
  factor; for every integer `q` there is a mass that reproduces 5.406976. No topological data can
  fix the charge, because topological data is a functional of the phase and the charge is a
  functional of the modulus (§1.2).
- **Four routes excluded**, one by sigma-blindness plus the record's own `R_3` table (A), one as a
  symmetry that can only orbit (B), one as the same mass ratio in quanta (C), one as a re-label
  (D).
- **The fifth reproduces 5.41 exactly and pays for it with a fitted 5.0732 GeV mass** (E). That is
  a different model, not a derivation in form B's action family.

**Therefore G0b stays FAILS.** No gate word changes here; the record's word stands.

What would change it, and why none is available in this action family:

| route | what it needs | status |
|---|---|---|
| topological/quantized | a derived `m_q/m_p = 5.4070` | no such mass in the action; `mu` free above 1.056e-24 eV |
| charge locking | `n_q = n_b` **and** `m_q = 5.0732 GeV` | a new field and a new fitted mass (E) |
| a charge-fixing `V` | `V'' - mu^2 = O(mu^2)` | excluded by CJ1 at `4.2857e5` (G0B; recomputed here) |
| a caustic BC | `Q_in = C_law(R_3)` | the derived BC gives `D_3 = 1–7 %` (§7) |

---

## 10. What is proven, what is assumed, what is not done

**Proven exactly (sympy, asserted; `charge_top_action.py`, exit 0, 21 checks; mutant exit 1):**
the charge scaling `lambda^2`; topological blindness (no `F` with `Q = F(T)`); the symmetry
theorem (multiplicative symmetry with a nonzero fixed point = identity; a scaling has no fixed
point on `s > 0`); the pointwise symmetry of `V = mu^2 s^2/2` is `Z_2` and leaves the charge
fixed; the winding/null identity `mu = w/R` and the one-radius lemma; the winding energy identity
`E_grad/M = (3/2) w^2/(mu R)^2`; the two-factor identity and quantization insufficiency; the
boundary-term scaling; the horizon identity.

**Verified numerically (independent path, numpy; `charge_top_verify.py`, exit 0, 11 checks; mutant
exit 1):** `mu(w=1)` by two unit paths to machine precision; the winding shell integrand constant
over four decades and `E/M` against the closed form; the null set is one radius; the two-factor
identity on `q = 1..12`; the horizon ratio by two routes; the flat direction on a grid of `lambda`;
the CJ1 threshold by bisection against the closed form.

**Lean (`CHARGE_TOP.lean`, exit 0, 19 theorems, zero `sorry`, 19 `#print axioms` lines, all on
subsets of `{propext, Classical.choice, Quot.sound}`, no `sorryAx`; `CHARGE_TOP_MUTATE.lean` exit
1: 8 false twins, 8 errors):** `charge_scale`, `scale_reaches`,
`charge_not_a_function_of_topology`, `topology_does_not_fix`, `homog_sym_is_scaling`,
`homog_sym_fixed_is_id`, `potential_symmetry_is_Z2`, `Z2_leaves_charge`,
`scaling_no_fixed_point`, `null_at_winding`, `one_radius`, `winding_energy`, `cj1_radius`,
`master_identity`, `quantization_insufficient`, `mirror_share`, `mirror_is_not_the_share`,
`boundary_scales`, `horizon_ratio`.

**Assumed, and flagged:**

1. **P1, the winding ansatz:** `theta = mu t + w phi`, i.e. a phase linear in time and in one
   angular coordinate. This is the simplest winding; a general winding changes `|grad theta|` at
   `O(1)` and not the sigma-blindness, the `lambda^2` scaling, or the factor-214 argument.
2. **P2, the caustic radius:** `R_3` from the record's own 36 cells per footing (R6CONV), not re-derived here.
3. **P3, the ADM reading of route E:** `n_chi = n_b` (one quantum per baryon) as the locking. Any
   other integer `q` moves `m_chi` by `1/q` and changes nothing in the verdict.
4. **P4, "one quantum weighs `mu`"** (K1's reading), used only for the quantum columns; the mass
   ratio 5.41 does not depend on it.

**Not done, and named:** no global (non-perturbative) solution for a winding across the caustic; no
UV completion supplying `m_chi/m_p = 5.4070`; no gate judgement on G7 for 5 GeV quanta; no
Boltzmann run (K1's line is the record's); no Lean formalisation of the characteristic lemma
(G0B's).

---

## 11. Reproduction

```
cd deepseek_push/AGENTS_2026_12_09_WAVE8/CHARGE_TOP
python3 charge_top_action.py            # sympy: scaling, blindness, symmetry, winding     exit 0
MUTATE=1 python3 charge_top_action.py   # three false twins                                  exit 1
python3 charge_top_numbers.py           # the five routes, all numbers, both footings       exit 0
MUTATE=1 python3 charge_top_numbers.py  # four false claims                                  exit 1
python3 charge_top_verify.py            # independent numpy path                             exit 0
MUTATE=1 python3 charge_top_verify.py   # a non-null winding claimed null                    exit 1
python3 make_numbers.py                 # -> numbers.json (19 components hashed)

cd fable_independent_2026/lean_2026
lake env lean deepseek_push/AGENTS_2026_12_09_WAVE8/CHARGE_TOP/CHARGE_TOP.lean
      # exit 0, 19 theorems, no sorry, axioms subsets of {propext, Classical.choice, Quot.sound}
lake env lean deepseek_push/AGENTS_2026_12_09_WAVE8/CHARGE_TOP/CHARGE_TOP_MUTATE.lean
      # exit 1, 8 errors (the false twin)
```

No criteria file is pre-committed: this is a derivation lane, not a graded test. Its claims are
exact identities, each asserted in a script (sympy), re-checked on an independent path (numpy), or
carried by a Lean theorem with an axiom audit.

---

## 12. What this does to the parent

- **G0b is not repaired by topology.** The value half is now closed the way the delivery half was
  closed in G0B_FIRST: not by a failed search, but by a structural theorem — the share is a mass
  ratio, quantization acts on the other factor, and the mass is free above the CJ1 bound.
- **The one surviving construction is a different model.** Charge locking plus `m = 5.0732 GeV`
  reproduces 5.41 and passes the CMB by 67 orders, but it moves the fit and (in the two-field
  reading) puts the dark charge in GeV quanta, which may be the kind of object G7's word excludes.
  Reporting it as a derivation would be exactly the rename this lane exists to catch.
- **The repair ceiling is unchanged.** With G2 via the tidal template (EFE_MATCH), the best honest
  state is **11 / 4 / 2**, and G0b is one of the four. Nothing here moves it.
- **What would move it:** a UV completion that fixes `m_q/m_p` topologically (a discrete
  identification between the dark and baryon sectors with a group-theoretic mass ratio), or a
  caustic transport that delivers `C_law(R_3)` rather than 1–7 % of it. Both are outside form B's
  action family, and both would be a new model, not a completion of this one.

kappa = 1/2 FITTED. 5.41 FITTED. Rule 5 and rule 6 are rules, not solutions of the action.
**G0b stays FAILS. No gate word changes. Adopts nothing. Not a derived closure.**
