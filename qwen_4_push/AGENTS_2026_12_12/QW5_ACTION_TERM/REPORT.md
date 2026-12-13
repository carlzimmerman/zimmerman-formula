# QW5_ACTION_TERM — the action's five channels, and the minimal term that would supply G0b's flux

**Word: MINIMAL NEW TERM (named, risk quantified).** Beside it, scoped and per footing:
**canonical = NO-GO for the existing action** (every one of the five channels and the fold
one-sided bound sit below `Q_req`); **alt = OPEN** (the fold one-sided bound is 9.99 `Q_req`,
and no committed configuration attains it: the measured fold delivery is 0.0022 `Q_req`).

The one-line answer to G0b's last framework-move: the record's action has **exactly one**
charge-carrying structure, the label identity, and its surface flux is `4 pi x_s^2 N (Xdot_s - V)`
— *exactly zero* at a material surface and equal to the ordinary accretion flux otherwise. The
other four channels the task names (multiplier slot, clock density coupling, `F[C,Q]` cross terms,
`Xdot^2/2` surface) are **identically zero as charge fluxes**, for exact structural reasons. The
missing amount is therefore not hiding in the action: measured, the record's own device delivers
**0.768580 `M_b` canonical / 0.769210 `M_b` alt** at `R_3` against `Q_req = 3.558300 / 4.489800
M_b` — **4.6297x / 5.8369x short**. The minimal term that would close the gap is a prescribed
inward charge current coupled to the record's **own clock phase**; the clock's shift symmetry
fixes it to a dipole (source at the formation surface, equal sink at the donor), so the donor
debit is a consequence of the symmetry, not a postulate. It costs the seven at-risk passes
**six exact zeros and one bounded number** (`Delta p = 0.0398 / 0.0416`, 25.1x / 24.1x inside the
`|p| < 1` line). It does **not** reopen the joint: of JCL1 section 9's four conditions it meets
one (it sources the charge without creating it) and misses three (no length, no switch, no
energy outlet).

2026-12-12. Criteria `FROZEN_CRITERIA.md` committed alone first (`a578d4241c`), before any
script, number or output existed in this folder. Information only; adopts nothing; changes no
gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. No network. Every number
below is produced by `scripts/channels.py`, `scripts/targets.py`, `scripts/minterm.py`,
`scripts/assemble.py` or `scripts/check.py`, or is read from a committed record file named
inline; the merged record is `QW5_ACTION_TERM_results.json`.

## 1 · The question and the four-line answer

`QW5_GATE_PATHS` row P4 (P_ACTION_TERM, ranked 6th of 9) asks for "a term that sources the law
without the conserved charge, holds two lengths, pays the switch and carries energy away", with
**two postulates and seven passes at risk** (G0a, G1, G3, G4, G5, G8, G9). This lane asks the
part of that specification G0b's letter actually needs: **can the existing action carry the
missing charge flux at the formation surface, and if not, what is the minimal term and its
exact cost?**

- The action's flux is **kinematic only** (section 3): five of six entries are identically zero,
  the sixth is the record's own surface law and is exactly zero at a material surface.
- At `R_3` the existing action delivers **0.2160 / 0.1713 `Q_req`** (`D_3 = 0.08570 / 0.07770`);
  the fold channel's *measured* delivery is **0.00279 / 0.00220 `Q_req`**, its one-sided bound
  **0.1077 `Q_req` canonical** (below demand) and **9.9914 `Q_req` alt** (a bound, unattained).
- With the **cosmic share** `5.41` as the total available charge, the *frozen* target `D_3 >= 1`
  is unreachable by **any** conserving transport: `5.41 / 8.9683 = 0.603236 < 1` (the record's
  own A5 in `QW5_FORMATION_NORM`). The charitable target `Q_req` needs 65.8% of the share inside
  `R_3`, which conservation allows (headroom 1.5204x / 1.2049x).
- The minimal term is `S_Sigma = int dtau int dx 4 pi x^2 J_s d_x theta` (section 5). Its two
  postulates are `P_EX` and `P_DON`. Its seven costs are six exact zeros and one number.

## 2 · The action, its variables, and the two sign conventions that are disclosed

From `astra_63_push/THEORY.md` (pin in `SOURCES.md`):

    S = int dtau { F[C,Q] + int_0^Lambda dlambda [Xdot^2/2 - (1+lambda)/X] }
    F[C,Q] = int dx [ C_x^2/(2 eta^2 x^2) + x^2 W((Q-C)/x^2) ]
    W(p) = -|p| - log(1-|p|),  W'(p) = p/(1-|p|),  W''(p) = 1/(1-|p|)^2

with `x = r/r_M`, `eta = mu r_M`, `tau = t sqrt(a0/r_M)`, `Q_tau + V Q_x = 0`, `V = dX/dtau`,
`p = (Q-C)/x^2`, `|p| < 1`, `C_r = 4 pi r^2 rho/M`, and the shell law
`X_tautau = -(1+lambda)/X^2 + W'(p(X))`.

**D1 (found, not repaired).** The printed shell term `-(1+lambda)/X` cannot be the Lagrangian
potential: read as `L = T - U`, `U = (1+lambda)/X`, its EL is `X_tautau = +(1+lambda)/X^2`
(**outward**), and its Hamiltonian energy is `Xdot^2/2 + (1+lambda)/X`. The record's printed law
is **inward** and its printed energy is `Xdot^2/2 - (1+lambda)/X`; *both* follow from
`L = Xdot^2/2 + (1+lambda)/X`, i.e. from the attractive potential `V = -(1+lambda)/X`. So the
printed bracket is the **energy integrand**, not the Lagrangian, and the two printed objects
(energy and law) agree with each other and disagree with the printed string by exactly one sign
(`channels.out` A3; the two energies are symbolic residuals 0 against their own readings). This
lane reads the action with the attractive potential. **No flux in this report depends on that
sign** — the sign enters the force only.

**The multiplier slot is the record's own object, not this lane's.** `QW5_FORMATION_ENERGY`
A2/A4: `Q` is not an independent field; the continuity is enforced by the label sum, and the slot
of its Lagrange multiplier is filled by the field functional's `Q`-variation,
`delta F/delta Q(x) = W'(p(x))` **exactly**, which is exactly the `+W'(p)` term of the shell
equation; the `W'` coefficient is `+1` and the `W` coefficient in `F` is `+1`. The record's own
words are used verbatim, not paraphrased.

## 3 · The channel table — the core deliverable

`J` = charge per unit `tau` through the surface `x_s`, positive inward. Every entry is derived
symbolically in `channels.out` (residuals printed); the numeric column is read from the
committed witness files (`targets.out`). `Q_req = 3.558300 M_b` canonical / `4.489800 M_b` alt.

| # | channel | exact charge flux at the surface | value at `R_3` | fraction of `Q_req` |
|---|---|---|---|---|
| CH1 | **multiplier slot** | `J = 0` **identically** | 0 | 0 |
| CH2 | **clock density coupling** `-(1+lam)/X` | `J = 0` **identically** | 0 | 0 |
| CH3a | **moving surface** (kinematic) | `J = 4 pi x_s^2 N(x_s) (Xdot_s - V(x_s))`, **exactly 0 at a material surface** | 0.768580 / 0.769210 `M_b` | 0.215996 / 0.171324 |
| CH3b | **field boundary** at the surface | `J = 0` as a charge flux (`Pi_C = C_x/(eta^2 x^2)` is a *carrier* flux) | 0 | 0 |
| CH4 | **`F[C,Q]` cross term** `x^2 W((Q-C)/x^2)` | `J = 0` **identically** | 0 | 0 |
| CH5 | **`Xdot^2/2` kinetic surface** | `J = 0` **identically** (its surface content is energy) | 0 | 0 |

**Why CH1 is zero (the task's `lambda` question).** `lambda` is the label: `S` is linear in it,
`dS/dlambda = -1/X != 0`, so it has **no** Euler-Lagrange equation and a promoted field `lambda`
has **no stationary point**; and the continuity's multiplier is not free either — it is `W'(p)`,
a function of the state. `lambda` is free in exactly one sense, **relabeling**, and that freedom
is what the `(1+lam)` clock density breaks (it fixes the charge normalization). Neither reading
carries a current: the `Q`-variation of `S` is algebraic, has **no derivative of the variation**,
hence no integration by parts, hence **no boundary term** (`channels.out` A2: `derivatives of
phi: []`).

**Why CH2 is zero.** `d/dlambda[-(1+lambda)/X] = -1/X` is a *force* term; the coupling has no
`lambda`-gradient, no `lambda`-velocity and no `Q`. The clock density enters `p` and the enclosed
charge `1+lambda` — the force and the potential — never a current.

**Why CH3b is zero as a charge flux.** The `F`-boundary term is `[Pi_C dC]`, `Pi_C = C_x/(eta^2
x^2)`. A Dirichlet end (`dC = 0`) kills it. At a natural end it is nonzero — and the record's own
carrier member has `|c3| = 0.0140..0.0187` at the origin and `|C_u(U)| = 98.7..108.4` at the
outer end (`QW5_CARRIER_STATIONARY`, pinned) — but it moves `C`, not `Q`: `Q = C + x^2 p`
identically, so a boundary change of `C` at fixed `Q` is exactly a boundary change of `x^2 p`,
and the closed-surface polarization charge is zero (`OCS1` C1). The charge budget of the surface
is the label flux of CH3a alone.

**Why CH4 is zero.** The only cross term is algebraic in `Q` (`dF/dQ = W'(p)`), with no `Q_x` and
no `Q_tau`. If `Q` were varied freely at fixed `C`, stationarity would force `W'(p) = 0`, whose
only root in `|p| < 1` is `p = 0`, i.e. `Q = C`: the cross term would **pin the charge to the
carrier and delete the polarization**. It is a potential, not a transport.

**Why CH5 is zero.** `d(Xdot^2/2)/dlambda = d/dQ = 0`. Its surface content is `Xdot^2/2` at the
moving end plus the boundary work `L2 Xdot_max - L1 Xdot_min` (the record's A3) — energy, not
charge.

**Channels considered and excluded beside the five.** `eta(tau)` (the record's A6 time-dependent
stiffness), the cosmological expansion of the patch, the volume form `dx = X' dlambda`, and the
boundary work `L2 Xdot_2 - L1 Xdot_1`: none of them contains `Q` or `lambda`, so none can carry a
charge flux. They are work/energy channels and belong to the energy ledger, not to this table.

## 4 · The lemma that makes the table complete (and its ceiling)

**Lemma (proved, `channels.out` C; residual exactly 0, free symbols of the identity `{tau}`).**
For every action of the frozen form `S = int dtau F[C,Q] + int dtau int dlambda L(lambda,X,Xdot)`
with the label identity and `F` containing no `Q_tau` and no `Q_x`, the enclosed charge inside any
surface `x_s(tau)` obeys

    dQ_encl/dtau = 4 pi x_s^2 N(x_s) (Xdot_s - V(x_s))

**exactly**, for **every** choice of `F` and `L` in that class. The identity contains none of
`(eta, W, p, C)`: `F` never enters the surface flux. The witness is a polynomial family
(`N = A(tau)(1+x^2)`, `V` fixed by continuity), residual `0`.

**Corollary.** With `V = 0` and a one-way sweep, the delivered charge is the charge of the shells
the surface sweeps — no channel of the class can deliver more than exists outside the surface, and
at a material surface (`Xdot_s = V`) it delivers **nothing at all**. The nonzero delivery the
record measures is therefore not a channel doing work: it is the surface *not* being material and
the shells crossing it. One conceivable channel lies just outside the class and is named so the
table is not accused of a gap: a `Q_x^2` term in `F` would give the charge a **gradient** current
(a diffusion). It is not in the record's `F` (which has no `Q_x`), it carries a new dimensionful
coefficient, and it is a *transport* — zero net through a closed surface, no source at any
surface — so it cannot supply `Q_req` either. It is not the minimal term of section 6.

## 5 · The numeric test at `R_3` (criteria F1-F6), footings separate

Hypotheses printed with every number: `M_b = 5.6234132519e10 M_sun` at `log10 M_b = 10.75`;
`C_law/M_b = 8.9683` canonical / `9.8998` alt; share `X = 5.41`; `Q_req = (C_law/M_b - 5.41) M_b`;
`R_3 = 86.53 kpc` (the device's radius, `QW5_G11A_WITNESS` C5); `r_M` from
`QW5_FORMATION_NORM`'s own benchmark chain. All read from committed files (pins in `SOURCES.md`).

| quantity | canonical | alt | verdict |
|---|---|---|---|
| `Q_req` | +3.558300 `M_b` = 2.000979e11 `M_sun` | +4.489800 `M_b` = 2.524800e11 `M_sun` | positive, matches K2 to 0.0e+00 |
| `D_3` frozen / charitable target | 0.085700 / 0.396764 | 0.077700 / 0.453524 | 11.669x / 4.630x short (can) |
| device delivery at `R_3` | 0.768580 `M_b` = 0.216037 `Q_req` | 0.769210 `M_b` = 0.171337 `Q_req` | **below demand** |
| **F2** every channel below `Q_req` | max 0.215996 | max 0.171324 | **PASS both footings** |
| fold one-sided bound | 0.383210 `M_b` = 0.107715 `Q_req` | 44.855793 `M_b` = 9.991391 `Q_req` | **F3**: can below demand; alt a bound only |
| fold measured delivery | 0.009933 `M_b` = 0.002791 `Q_req` | 0.009889 `M_b` = 0.002203 `Q_req` | below demand both |
| fold closed-cycle net | 1.310e-12 | 2.394e-07 | a breathing surface delivers zero net |
| `D_fold` / `D_bar` | 0.093532 / 0.025495 | 0.004193 / 0.023443 | 10.7x / 239x short at the fold |
| **F5** donor stock in the record layout | 0.000000 `M_b` | 0.000000 `M_b` | **no donor in the graded layout** |
| debit / device patch supply | 59.486124 / 59.50 `M_b` | 59.502850 / 59.50 `M_b` | patch 16.72x / 13.25x `Q_req`, ledger residual <= 2.9e-14 |
| **F4** cosmic-share ceiling on the frozen target | 5.41/8.9683 = 0.603236 | 5.41/9.8998 = 0.546476 | **frozen target unreachable by any conserving transport** |
| charitable headroom in the share | 5.41/3.5583 = 1.5204 | 5.41/4.4898 = 1.2050 | charitable target allowed by conservation |
| **F6** phantom count | `W'` coeff +1, `W` coeff +1 | same | **PASS** (control C2, residual 0) |

Readings, in the order that matters:

1. **The frozen target is not an action problem.** `D_3 >= 1` needs `C_law(R_3) = 8.9683 M_b`
   inside `R_3`; with the cosmic share `5.41` as the total available charge per halo, that exceeds
   the whole share by **1.6577x / 1.8299x**. This is
   `QW5_FORMATION_NORM` A5's statement, quoted, not re-derived. No conserving transport of any
   kind can reach it — the failure is upstream of the action.
2. **The charitable target is an action/transport problem, and the deficit is magnitude, not
   budget.** `Q_req = 3.5583 M_b` sits at 65.8% of the share; the device's patch holds `59.5 M_b`
   (16.7 `Q_req`) and its ledger closes to `2.8e-14 M_b`. The device delivers `0.7686 M_b`:
   **4.6297x / 5.8369x short**, matching `QW4_G0B_FLUX`'s 4.630x / 5.837x.
3. **The fold channel is not a rescue.** The record's own closed-cycle test gives a breathing
   surface **zero net** (`1.31e-12` / `2.39e-07` relative); the one-sided bound is `0.1077 Q_req`
   canonical, and the alt's `9.99 Q_req` is a *bound over an excursion that reaches 256.96 kpc,
   outside `R_3`* — the measured delivery there is `0.0022 Q_req`. The alt stays **OPEN**, not
   pass and not no-go.

## 6 · The minimal new term

### 6.1 The exact form

Written in the record's **parent** variables, with `theta` **the record's own clock phase**
(THEORY: "the clock is a field … its velocity is `v = d_r theta`"). This is not a term of the
printed reduced action — the reduced action has `theta` eliminated on the shell — it is a term of
the parent action of which the printed one is the reduction (the record's own bridge, `CHAIN.md`
steps 2-3). That distinction is the first open step of section 9, and it is stated here rather
than hidden:

    S_Sigma = int dtau int dx 4 pi x^2 J_s(x,tau) d_x theta(x,tau)

equivalent, by one integration by parts, to the divergence form used in the continuity:

    S_Sigma = int dtau int dx 4 pi x^2 theta(x,tau) Sigma(x,tau),   Sigma = -div J_s

with the prescribed current (a constant inward flux between the donor and the formation surface,
active only in the formation window `chi(tau)`):

    J_s(x,tau) = -(Q_req/Delta_tau) chi(tau) Theta(x - R_s) Theta(R_d - x) / (4 pi x^2)
    => Sigma  =  (Q_req/Delta_tau) chi(tau) [ delta(x-R_s)/(4 pi R_s^2) - delta(x-R_d)/(4 pi R_d^2) ]

`channels.out`-style exact statements, all derived in `minterm.out` part 1 (sympy, residual 0):

- the `theta`-variation of the record's charge sector is the continuity; adding `S_Sigma` changes
  it to `N_tau + (x^2 N V)_x/x^2 = Sigma` and changes **nothing else** — the `N`-variation
  (Bernoulli) is **exactly untouched** (`delta S_Sigma / delta N = 0`);
- `theta` appears only through `d_x theta`, so `S_Sigma` contains **no derivative of the metric**.

### 6.2 Which symmetry selects it

**The clock's phase symmetry `theta -> theta + c`.** It is an exact symmetry of the record's
charge sector (`theta` appears only through `theta_tau` and `theta_x`), and it is the symmetry
whose Noether charge *is* the total charge — so breaking it is exactly what a net source would do,
and preserving it is exactly what a transport (a dipole) does. In the divergence form the shift
changes the action by
`c * int 4 pi x^2 Sigma dx`, so invariance forces `int Sigma dV = 0`: the source must be a
**dipole** — a flux with a matched debit — and a source with no sink is not in the class.
In the current form the shift is exactly invariant (`d_x theta` is invariant) and the dipole
follows from the compact support of `J_s`. **The donor debit is therefore a consequence of the
symmetry, not a postulate.** Beside it, minimality: zero new fields, zero new dimensionful
constants, one derivative, one current — any other operator either breaks the shift, raises the
derivative order, or adds a field.

### 6.3 The two postulates, named

- **`P_EX` — the formation-surface exchange.** `S_Sigma` is a term of the action, `theta` the
  record's clock phase, `J_s` a prescribed inward current of amplitude `Q_req/Delta_tau` active in
  the formation window. *Falsifier:* a formation run whose charge ledger at the moving surface
  closes without any exchange at the required amplitude; or the total charge measured
  non-conserved; or the released energy (9.1373e51 J can / 1.2727e52 J alt) not carried away,
  which would show in the halo's measured velocity dispersion.
- **`P_DON` — the donor population.** A cold-charge population outside `R_3` holds at least
  `Q_req` and is depleted by the exchange. The record's graded layout holds **0.000000 `M_b`**
  there (K3), so this is a population, not a re-reading of `M3`. *Falsifier:* a measured outer
  population whose depletion exceeds its stock (the G11a supply ceiling at its own radius and
  redshift, `m <= 0.78004` at `z = 0.3`; FDP1's overlap 91.4/93.1%) — the gate's business, not
  this lane's.

Neither is a fit: the amplitude is the record's own `Q_req` at `R_3` (`3.558300 / 4.489800 M_b`),
`5.41` is untouched, and no gate number moves.

### 6.4 The exact cost to the seven at-risk passes

| pass | record's value and margin | cost | how it is computed |
|---|---|---|---|
| **G0a** static limit | the record's static system | **0 (exact)** | `Sigma` carries `chi(tau)` with compact support: a `tau`-independent configuration has `chi = 0`, so the static residue is **exactly 0** |
| **G1** Cassini quadrupole | `1.9e-34` vs `5.2e-27 s^-2` (margin 2.74e7x) | **0 (exact)** | the `l=2` projection of a radial source: `int (3cos^2-1)/2 sin(theta) dtheta = 0` (sympy) |
| **G3** `gamma-1`, `beta-1`, planetary | `<= 9.8e-14` can / `1.3e-13` alt; Mars 0.173 | **0 (exact)** | `Sigma = 0` at 10 AU (support 86 kpc .. 1 Mpc, and 0 after the window); no derivative coupling to the metric, so `gamma-1`, `beta-1` are the record's. The *delivered* charge's field at 10 AU is the halo's own, already inside G3's accounting |
| **G4** `c_T = c` | `|c_T/c-1| <= 5.1e-32` can / `6.2e-32` alt | **0 (exact)** | no `d(metric)` in `S_Sigma`: the graviton's principal symbol is unchanged |
| **G5** slip | `slip <= 5.9e-15`; `M_lens/M_dyn = 1` to 6.5e-5 | **0 (exact)** | `T_munu = -g_munu theta Sigma` is a **pure trace** (`minterm.out` part 3, 1+1 residual 0): anisotropic stress **exactly 0** |
| **G8** health | `|p| < 1`; `H` domain; the record at `(0,0)` degenerate | **`Delta p = 0.039805` can / `0.041560` alt** | `Delta p = Q_req/x_R3^2`, `x_R3 = 9.4548 / 10.3939`: `1/Delta p = 25.12 / 24.06` inside the `|p| = 1` line (at fixed carrier; the carrier's own adjustment reduces it). No new mode: `Sigma` is prescribed, `theta` is already present, mode count unchanged |
| **G9** preferred frame | `alpha1 = alpha2 = 0` | **0 (exact)** | the `l=1` projection of a radial current: `int n_i dOmega = 0`; the terminal state has no relative flow between the charge and the clock's foliation |

Beside the number: `Delta p` is `0.501 / 0.523` of the record's own `|p| <= 7.943e-2` at
`0.8 x_ta` — but at a *different radius* (`x = 9.45 / 10.39` vs `89.7 / 98.6 r_M`), and the record
does not print `p` at `R_3`. That comparison is reported, not used.

**Reading the cost.** The seven at-risk passes are not where this term's price is paid. Its price
is paid in three places the record already names: a **new candidate** status (README item 1: "a
new source or rule is a new candidate"; `OCS1`'s no-go does not apply to it *because it is outside
the class*, and that is precisely the admission price — nothing in the 13 clues forces it), the
**donor population** (`P_DON`), and the **energy outlet**. The six exact zeros are not luck: they
are what the four structural properties (radial, transient, metric-neutral, clock-coupled) buy,
and each is a checkable property, not an assumption.

### 6.5 What the term does not do

Against JCL1 section 9's four conditions for reopening the joint:

| condition | met? | why |
|---|---|---|
| source the law without the conserved charge | **YES** | it sources the charge at the surface with the total charge conserved (dipole) |
| hold two lengths | **NO** | it contains no length; L* stays FITTED and the G2/G6 two-length conflict is untouched |
| pay the switch | **NO** | it moves charge; it does not switch the law on; rule 6 is untouched |
| carry energy away | **NO** | the released energy is `0.3633 / 0.4153` of `G M^2/R_3` (9.1373e51 / 1.2727e52 J) and the action as written has **no outlet** (OUT1: "NO OUTLET IN THE ACTION AS WRITTEN") |

So the term supplies G0b's flux and **nothing else**. It is not a reopening of the joint, and this
lane does not claim one. The energy number is the term's largest hidden cost: delivering `Q_req`
releases about 36% / 42% of the halo's binding energy, which must leave the halo or the halo is
disrupted — a second new term (an outlet) or a measured dissipation channel is required.

## 7 · Findings beside the answer

- **D1 — THEORY.md's shell term is the energy integrand, not the Lagrangian.** Printed:
  `[Xdot^2/2 - (1+lambda)/X]`. The printed law (`inward`) and the printed energy
  (`Xdot^2/2 - (1+lambda)/X`) both follow from `L = Xdot^2/2 + (1+lambda)/X`, and neither follows
  from the printed string read as `T - U`. Exact, `channels.out` A3. Not repaired; no flux here
  depends on it. (Same family as `QW5_P_ELIM`'s D5, different object.)
- **D2 — the frozen target has a conservation ceiling before the action does.** `5.41/8.9683 =
  0.603236` (can) / `5.41/9.8998 = 0.546476` (alt) — the record's own `QW5_FORMATION_NORM` A5.
  G0b's letter cannot be met by any conserving transport; only the charitable reading is a live
  target. This lane writes no gate word; the observation is the record's.
- **D3 — the fold channel's alt "pass" is a bound, not a delivery.** `9.9914 Q_req` is the
  charge that *could* sit between `Rf_min = 0.85 kpc` and `Rf_max = 256.96 kpc`; the measured
  delivery is `0.0022 Q_req` and the closed-cycle net is `2.39e-07`. The alt is **OPEN**, and the
  difference between the bound and the delivery is the whole distance between a lottery and a
  mechanism.
- **D5 — a foreign-lane inconsistency, reported not repaired.** `QW5_G11A_WITNESS`'s REPORT table
  prints `C_law/M_b` at `R_fold` = `0.104806` (can) / `2.356269` (alt); its own JSON carries
  `0.10619842` / `2.35856279`. The two differ by 1.3% (can) / 0.08% (alt). This lane uses the
  JSON and prints both. No conclusion here depends on the difference (both are far below 5.41).
- **The two donor statements must not be confused.** In the *device*, the ledger closes and the
  patch holds 16.7x `Q_req` (`QW4_G0B_FLUX` K7/K8). In the *record's graded layout*, `M3` is
  constant beyond `x_ta`, so the donor stock is `0.000000 M_b` (K3). The first says the deficit is
  magnitude, not budget; the second says the graded layout has no population to debit. Both are
  true and they are different statements.

## 8 · Twins, controls, and how to reproduce

`sh qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/scripts/run_all.sh` from the repository root
regenerates every capture; the last line is `QW5_ACTION_TERM CAPTURES OK`.

- Frozen checker `scripts/check.py`: **12/12 PASS** on the lane's own results (`check.out`).
- Twins `twins/TW1..TW6.json`, each a one-field mutation, each caught **by its named test**:
  `T_K_COMPLETE` (drop CH5), `T_K_PHANTOM` (double `W'`), `T_K_DIPOLE` (unmatched ledger),
  `T_K_FOLD` (fold delivers), `T_K_ACTION` (action supplies), `T_K_TRANSIENT` (steady source).
  `twins/run_twins.py`: **6/6 FAIL ON CONTENT** (`twins.out`).
- Controls `twins/controls/C1..C6.py`: independent recomputation of the targets, the `+1`
  coefficients, the surface law on a *different* witness, an exact-rational shell ledger with a
  fold atom, the donor file, and `py_compile` over every lane script. `controls/run_controls.py`:
  **6/6 PASS** (`controls.out`).
- `_scratch/` is untracked and uncommitted; no absolute path is printed in any committed output.

## 9 · Open steps, named

1. **The covariant lift of `S_Sigma`.** The term is written in the record's parent (clock) variables;
   its 3+1 covariant completion is not written here. The seven costs above hold *for the stated
   structure* (radial, transient, metric-neutral, `theta`-coupled); a lift that breaks one of those
   four properties breaks the corresponding zero, and that is the first thing to check.
2. **`P_DON`'s population.** A donor population outside `R_3` with a measured depletion is not on
   disk. The device's patch is not the record's layout.
3. **The energy outlet.** 9.1373e51 / 1.2727e52 J released; OUT1 says no outlet in the action as
   written. Without a second term or a measured dissipation channel, delivering `Q_req` disrupts
   the halo it is meant to build.
4. **The alt one-sided bound.** A configuration that attains `9.99 Q_req` at the fold is not
   excluded by the record's numbers and does not exist on disk. Until it does, alt stays OPEN.
5. **The frozen target's letter.** `D_3 >= 1` needs a charge above the cosmic share; only the
   owner can re-read that target (the charitable clause already exists in `QW5_G0B_POST` P5).
6. **`Delta p` at `R_3`.** The record does not print `p` there; the increment `0.0398 / 0.0416` is
   computed at fixed carrier and is an upper bound on the shift.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
