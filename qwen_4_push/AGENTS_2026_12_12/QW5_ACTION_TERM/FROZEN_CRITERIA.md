# QW5_ACTION_TERM — FROZEN CRITERIA

Lane: `qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/`. Committed alone, before any script,
number or output exists in this folder. Wave: `qwen_4_push` 2026-12-12. Branch `main`.

**Information only. Adopts nothing. Changes no gate word.** kappa = 1/2, the share 5.41 and L*
are FITTED, never derived. Footings canonical (`a0 = 9.3603e-11 m s^-2`) and alt (`1.1312e-10`)
are reported separately and never pooled. No network. No fabricated number: every number this
lane prints will come from a committed script in this folder reading a committed record file,
and will be shown with that file's name and commit pin in `SOURCES.md`.

## 0 · The question, in one sentence

G0b's last framework-move (`QW5_GATE_PATHS` row P_ACTION_TERM, ranked 6th of 9): **does the
record's own action contain a channel that carries the missing charge flux at the formation
surface, and if it does not, what is the minimal new term, which symmetry selects it, and what
does it cost the seven passes the path puts at risk?**

Three frozen outcomes, one word each:

- **W1 ACTION SUPPLIES FLUX** — some *existing* channel's measured delivered charge at `R_3`
  is `>= Q_req` on **both** footings, with a matched donor debit and the phantom counted once.
- **W2 NO-GO (scoped)** — no existing channel delivers `Q_req` on either footing, and the same
  holds for every channel's *in-principle ceiling*, so the action's structure cannot supply it
  in the frozen scope; no admissible minimal term exists inside the record's symmetries.
- **W3 MINIMAL NEW TERM (named, risk quantified)** — no existing channel delivers `Q_req`
  (measured, both footings), at least one footing's in-principle ceiling is `>= Q_req` (so a
  structural no-go is **not** proved), and the minimal new term satisfies every admissibility
  test T1-T8 of section 6 with its cost to all seven at-risk passes of section 7 computed.

A scoped no-go may be reported *inside* W3 (for example: canonical only). It cannot replace the
word, because a no-go on one footing is not a no-go on both and the footings are never pooled.

## 1 · The action, frozen verbatim, with its variables and conventions

From `astra_63_push/THEORY.md` (pin in `SOURCES.md`), verbatim:

    S = int dtau { F[C,Q] + int_0^Lambda dlambda [Xdot^2/2 - (1+lambda)/X] }
    F[C,Q] = int dx [ C_x^2/(2 eta^2 x^2) + x^2 W((Q-C)/x^2) ]
    W(p) = -|p| - log(1-|p|),   W'(p) = p/(1-|p|),   W''(p) = 1/(1-|p|)^2

with, from the same file: `x = r/r_M`, `eta = mu r_M`, `tau = t sqrt(a0/r_M)`, `T = 1+Q`,
`N = rho + div P` (no central polarization flux), `p = (Q-C)/x^2`, `|p| < 1`,
`C_r = 4 pi r^2 rho/M`, `C_rr - 2 C_r/r = -mu^2 (Q-C)/(1-|p|)`, the shell law
`X_tautau = -(1+lambda)/X^2 + W'(p(X))`, the transport statement `Q_tau + V Q_x = 0` with
`V = dX/dtau`, and the energy check `E(tau) = int dlambda [X' f(X) + Xdot^2/2 - (1+lambda)/X]`
with the on-shell identity `dE/dtau = L2 Xdot_max - L1 Xdot_min` (`L1 = f(X_min)`,
`L2 = f(X_max)`; the identity is frozen as A3 of `QW5_FORMATION_ENERGY` and is a control here).

**Frozen reading of the shell term's sign (disclosed, not repaired).** The printed shell term
`-(1+lambda)/X` differentiated directly as `L = T - U`, `U = (1+lambda)/X`, gives
`X_tautau = +(1+lambda)/X^2` (outward), while the same file's printed law is inward. This is a
sign discrepancy in `THEORY.md` of the same class as `QW5_P_ELIM`'s D5. This lane **reads the
printed term as the record's attractive potential** (`V = -(1+lambda)/X`, so the EL reproduces the
printed inward law, the printed energy `E`, and `QW5_CHAIN5`'s `M4`), and notes that **every flux
this lane derives is a charge statement and is independent of that sign**, which enters only the
force. Departure D1.

**Frozen meaning of "the multiplier slot" (the record's own).** `QW5_FORMATION_ENERGY` A2/A4
(pinned): `Q` is not an independent field; `Q_tot(x) = sum_{X_i <= x} c_i` enforces
`Q_tau + V Q_x = 0`, and the slot of its Lagrange multiplier is filled by the field functional's
own `Q`-variation, `delta F/delta Q(x) = W'(p(x))` **exactly**, which is exactly the `+W'(p)`
term of the shell equation; the coefficient of `W'` in `X_tautau` is `+1` and the coefficient of
`W` in `F` is `+1` (the phantom counted once). This lane adopts that identification as the
record's, not as its own.

## 2 · The hypothesis set H (printed with every number)

- **H1.** The action is the printed one, on the smooth class, spherical reduction, `eta` uniform in
  space at an instant (`QW5_FORMATION_ENERGY` A6 measures the `eta(tau)` drift; not this lane's).
- **H2.** `Q` is the label measure (`dQ = dlambda` on the label interval), so `Q_tau + V Q_x = 0`
  is an **identity**, not an equation of motion.
- **H3.** `C` is the carrier's enclosed density (`C_r = 4 pi r^2 rho/M`) and `Q = C + x^2 p` is an
  instantaneous split; there is no independent `P_tau` current in the record (the "polarization
  current" is the bound current inside `N V`).
- **H4.** The surface law of `QW5_CHAIN5` A3 with its sign convention: `dQ/dtau = 4 pi x_s^2 N
  (Xdot_s - V)`, `V` the shell velocity (`V = -d_r xi` in `QW4_G0B_FLUX`'s leaf convention; the
  two forms agree, and `QW4_G0B_FLUX` K1-K4 verified the identity at the record's moving `R_3`).
- **H5.** At a fold the smooth-band flux fails and the exact content is the shell sum of
  `QW5_CAUSTIC_TRANSPORT` (P1-P9, P10); this lane uses the shell sum for every caustic reading.
- **H6.** `M_b = 5.6234132519e10 M_sun` at `log10 M_b = 10.75` (`QW5_G11A_WITNESS` constants);
  `C_law/M_b` at `R_3` = 8.9683 canonical / 9.8998 alt and the share `X = 5.41`, both read from
  `QW5_G11A_WITNESS` pair K2; `Q_req = (C_law/M_b - 5.41) M_b`.
- **H7.** The seven at-risk passes' measured values and margins are the record's, quoted in
  section 7 from `QW5_GATE_PATHS` (row P_ACTION_TERM and the gate table); this lane does not
  re-grade any gate.

Nothing in H is adopted. A departure from any of H invalidates the number that used it and is
reported as such.

## 3 · The five channels, frozen exact-flux definitions

The task's five slots, one frozen definition each. `J` means **charge flux** (charge per unit
`tau` through the surface `x_s`), positive inward.

- **CH1 — the multiplier slot.** Two readings, both frozen: (a) `lambda` as the label: `S` is
  linear in `lambda`, `dS/dlambda = -1/X != 0`, so `lambda` has no Euler-Lagrange equation and is
  not a variational field; (b) `lambda` as the multiplier of the continuity: its value is
  `W'(p)`, a function of the state. Frozen flux: `J_CH1 = 0` identically. Frozen test: the
  `Q`-variation of `S` carries no derivative of the variation (no integration by parts, hence no
  boundary term), residual exactly 0.
- **CH2 — the clock density coupling.** The `-(1+lambda)/X` term: each shell couples to the
  enclosed clock charge `1+lambda`; the field side couples through `N = rho + div P` and `p`.
  Frozen flux: `J_CH2 = 0` identically (the coupling has no `lambda`-gradient and no velocity in
  `lambda`; `d/dlambda[-(1+lambda)/X] = -1/X` is a force term, not a current).
- **CH3 — the boundary term at the moving surface.** Split frozen in two:
  - **CH3a (kinematic).** `J_CH3a = 4 pi x_s^2 N(x_s) (Xdot_s - V(x_s))`, exactly zero at a
    material surface (`Xdot_s = V`). This is the record's own surface law, not a new channel.
  - **CH3b (the field boundary).** At a Dirichlet end the `F`-boundary term is `[Pi_C dC]` with
    `Pi_C = C_x/(eta^2 x^2)`; `dC = 0` kills it. At a natural (free) end it is `Pi_C != 0` — the
    record's own member has `|c3| = 0.0140..0.0187` at the origin and `|C_u(U)| = 98.7..108.4` at
    the outer end (`QW5_CARRIER_STATIONARY`, pinned). Frozen reading: this is a **carrier**, not a
    charge, flux; `Q = C + x^2 p` and the closed-surface polarization charge is zero
    (`OCS1` C1: the phantom's mean over a periodic volume is exactly 0). Frozen flux:
    `J_CH3b = 0` as a charge flux.
- **CH4 — the `F[C,Q]` cross terms.** The only cross term is `x^2 W((Q-C)/x^2)`; it is algebraic
  in `Q` (`dF/dQ = W'(p)`), with no `Q_x` and no `Q_tau`. Frozen flux: `J_CH4 = 0`. Frozen
  corollary: if `Q` were varied freely at fixed `C`, stationarity forces `W'(p) = 0`, whose only
  root in `|p| < 1` is `p = 0`, i.e. `Q = C` — the cross term would pin the charge to the carrier.
- **CH5 — the `Xdot^2/2` kinetic term's surface contribution.** `d(Xdot^2/2)/dlambda = 0` and no
  `Q`-dependence. Frozen flux: `J_CH5 = 0`. Its surface content is **energy**: `Xdot^2/2` at the
  moving end and the boundary work `L2 Xdot_max - L1 Xdot_min` of A3.

**Completeness (frozen).** The channel table must contain exactly these five channels and six
flux entries (CH3 splits), and must state for each entry whether it is identically zero. The
table is complete iff every entry's frozen expression is reproduced and the **conservation lemma**
of section 4 is proved for the frozen `F` class; an omitted channel fails completeness (TW1).

## 4 · The conservation lemma (frozen statement and its exact hypotheses)

**Lemma.** For every action of the frozen form `S = int dtau F[C,Q] + int dtau int dlambda
L(lambda, X, Xdot)` with **H2-H3** (the label identity, `Q = C + x^2 p`), and with `F`
containing no `Q_tau` and no `Q_x`, the enclosed charge inside any surface `x_s(tau)` obeys

    dQ_encl/dtau = 4 pi x_s^2 N(x_s) (Xdot_s - V(x_s))

**exactly**, for **every** choice of `F` and `L` in that class. Proof route (frozen): Leibniz on
`Q_encl = int_0^{x_s} 4 pi x^2 N dx` plus the continuity `N_tau + (x^2 N V)_x/x^2 = 0`; residual
must be symbolically 0 on a smooth witness family.

**Corollary (ceiling).** With `V = 0` (a static field) and a one-way surface sweep, the delivered
charge is the charge of the shells the surface sweeps, so no channel of the frozen class can
deliver more charge than exists outside the surface. The corollary is *not* a no-go by itself; the
numbers of section 5 decide.

## 5 · The numeric targets and thresholds (all quoted from the record, none computed here)

| id | quantity | canonical | alt | source |
|---|---|---|---|---|
| N1 | `C_law/M_b` at `R_3` | 8.9683 | 9.8998 | `QW5_G11A_WITNESS` pair K2 |
| N2 | `Q_req = (N1 - 5.41) M_b` | 2.0010e11 `M_sun` | 2.5248e11 `M_sun` | same (K2) |
| N3 | frozen target | `D_3 >= 1` | `D_3 >= 1` | `QW5_G0B_POST` P4 |
| N4 | frozen `D_3` | 0.08570 | 0.07770 | `QW5_G0B_POST` benchmark |
| N5 | charitable target `1 - 5.41/(C_law/M_b)` | 0.39676 | 0.45352 | `QW5_G0B_POST` P5 |
| N6 | device delivery at `R_3` | 0.76858 `M_b` | 0.76921 `M_b` | `QW5_G11A_WITNESS` C6 |
| N7 | fold one-sided bound / `Q_req` | 0.10772 | 9.99139 | `QW5_G11A_WITNESS` C6 |
| N8 | fold measured `D_fold` / `D_bar` | 0.093532 / 0.025495 | 0.004193 / 0.023443 | same |
| N9 | closed-cycle net (relative) | 1.31e-12 | 2.39e-07 | same (C6) |
| N10 | donor stock `M3(3.5 x_ta) - M3(1.0 x_ta)` | 0.000000 `M_b` | 0.000000 `M_b` | `QW5_G11A_WITNESS` K3 |
| N11 | debit `X M_b` | 59.486124 | 59.502850 | same (K3) |
| N12 | device patch supply | 59.49 `M_b` | 59.50 `M_b` | `QW4_G0B_FLUX` K7 |
| N13 | whole share / `Q_req` | 5.41/3.5583 | 5.41/4.4898 | this lane's arithmetic on N1, N2 |
| N14 | whole share / `C_law(R_3)` | 0.603236 | 0.546476 | `QW5_FORMATION_NORM` A5 |

Frozen tests on the numbers (all recomputed by a committed script from the committed sources, and
required to agree with the table to `<= 1e-6` relative; a mismatch is reported, never adjusted):

- **F1.** `Q_req` positive on both footings; `Q_req = N2` to `1e-6`.
- **F2.** every channel's delivered charge at `R_3` `< Q_req` on **both** footings (the measured
  delivery N6, the fold N8, and CH1/CH2/CH4/CH5 by their exact zeros).
- **F3.** the in-principle ceiling: on canonical, `N7 < 1` (the fold bound itself is below the
  demand); on alt, `N7 > 1` (the bound is **not** a no-go — the frozen reading is then
  `OPEN (no configuration attains the bound)`, and the *measured* `N8` decides F2).
- **F4.** the conservation ceiling on the frozen target: `N14 < 1` on both footings — the frozen
  target `D_3 >= 1` needs more charge than the whole fitted share, so it is unreachable by **any**
  conserving transport, action-free. Frozen reading: the *charitable* N5 is the only physically
  meaningful target, and the frozen N3 is retained as the record's letter (no gate word).
- **F5.** the donor test: a matched debit exists iff `N12 >= Q_req` (device) and the record's own
  layout `N10 > 0` (it is 0). Frozen reading: the debit is available in the device's patch and
  **absent** in the record's graded layout; the donor is a separate postulate (P2 of section 6).
- **F6.** the phantom count: the coefficient of `W'` in the shell equation is exactly `+1` and the
  coefficient of `W` in `F` exactly `+1`, and the candidate channel or term adds **no** second `W`
  or `W'` (reproduced symbolically; TW2 doubles it and must fail).

## 6 · The minimal new term: admissibility tests T1-T8 (frozen before any candidate is written)

The term is admissible only if **all** hold:

- **T1 exact form.** Written in the record's own variables of section 1, with every symbol already
  in the record (no new field unless T4 says so), and with its variation derived, not asserted
  (symbolic residual exactly 0).
- **T2 symmetry selection.** Exactly one named symmetry of the record's action selects the term's
  form (the term is the minimal invariant with the required property). The symmetry must be one
  the record already has (spherical, the clock's shift, the charge--carrier shift, or `tau`-parity),
  and the selection must be shown, not claimed.
- **T3 two postulates, named.** Exactly two postulates, each named, each falsifiable, and neither
  of them a new fit to 5.41 or to any gate.
- **T4 amplitude fixed, not fitted.** The term's amplitude is fixed by a record quantity (here the
  record's own `Q_req` at `R_3`), not by a new fit; if a free amplitude is needed, the term is
  inadmissible.
- **T5 no double phantom.** F6 above holds for the term.
- **T6 dipole.** The source integrates to zero over the volume (a flux, not a creation), so the
  global charge is conserved and OCS1's C1 (the phantom carries no net charge) is not broken.
- **T7 transient.** The term's residue in a `tau`-independent configuration is **exactly** zero, so
  the static limit is the record's own and G0a is untouched.
- **T8 seven costs.** The cost to each of the seven at-risk passes of section 7 is computed and
  classified (exact zero with a named witness, or a number with its ratio to that pass's margin).

If no candidate passes T1-T8, the word is **W2 NO-GO (scoped)**. If exactly one does, **W3**. More
than one admissible candidate that are not the same term under a field redefinition: the lane
reports the set and does **not** choose; the word records `W3 (not unique)` and the frozen word is
withheld to the owner.

## 7 · The seven at-risk passes: frozen values, margins, and the cost definitions

Quoted from `QW5_GATE_PATHS` (row P_ACTION_TERM and the gate table); this lane re-grades nothing.

| pass | what it measures | record's value | threshold / margin | cost to be computed |
|---|---|---|---|---|
| G0a | the static limit re-derived from the action | PASSES | must remain the record's static system | `C_G0a`: the term's `tau`-independent residue (T7) |
| G1 | Cassini quadrupole `|Q2|` at `g_ext = 1.778e-10 m/s^2` | 1.9e-34 `s^-2` | `<= 5.2e-27` (margin 2.74e7x) | `C_G1`: the `l=2` projection of the term's source/stress |
| G3 | PPN `gamma-1`, `beta-1`, planetary anomalous acceleration | `gamma-1 <= 9.8e-14` can / 1.3e-13 alt; Mars 0.173 of its bound | the printed bounds | `C_G3`: the term's contribution at 10 AU and its PPN content |
| G4 | tensor speed `c_T` | `|c_T/c - 1| <= 5.1e-32` can / 6.2e-32 alt | GW170817 window | `C_G4`: derivative coupling to the metric (T2/T1 structure) |
| G5 | lensing slip `Psi_1 - Phi_1` | `slip <= 5.9e-15`; `M_lens/M_dyn = 1` to 6.5e-5 | the printed bounds | `C_G5`: the term's anisotropic stress |
| G8 | health: the `H` domain; the record at `(0,0)` is degenerate | PASSES B / FAILS A as disclosed | `|p| < 1`, `H` unchanged | `C_G8`: the increment `Delta p = Q_req/x_R3^2` and its ratio to the `|p| = 1` line |
| G9 | preferred frame `alpha1 = alpha2 = 0` | `alpha1 = alpha2 = 0` | exact zeros | `C_G9`: the `l=1` projection of the term's current |

Frozen cost rule: a cost classified **exact zero** must carry a named, checkable witness (a
symbolic residual 0, or an exact multipole projection 0). A cost that is a number must be printed
with its ratio to that pass's own margin. A cost that cannot be computed from the frozen variables
is reported `NOT COMPUTED (reason)` and the word is withheld from W3 to `W3 (withheld: cost)`.

## 8 · The word rule (frozen, mechanical)

1. If W1's condition holds on both footings -> **ACTION SUPPLIES FLUX**.
2. Else if W3's admissibility holds (T1-T8) -> **MINIMAL NEW TERM**.
3. Else -> **NO-GO (scoped)**, with the scope printed as the exact list of channels and the exact
   ceiling that fails, per footing.
A scoped no-go inside W3 is printed beside the word, never instead of it. No gate word is written
by this lane; `D_3`, `G0b` and every gate keep the record's words.

## 9 · Twins and controls (frozen)

**Twins — each must FAIL on content** (a twin that passes means these criteria were wrong; that is
reported in `DEPARTURES.md` and the word is withheld):

- **TW1 DROP A CHANNEL** — the table with CH5 (the kinetic term) removed. Must fail completeness.
- **TW2 DOUBLE THE FLUX** — the shell equation with coefficient `2` on `W'` (the double phantom).
  Must fail F6.
- **TW3 UNMATCH THE LEDGER** — the candidate source with `int Sigma dV = A != 0` (no sink). Must
  fail T6.
- **TW4 FOLD DELIVERS** — the claim that the fold channel's *measured* delivery reaches `Q_req`.
  Must fail F2/F3.
- **TW5 ACTION SUPPLIES** — the claim that the existing action delivers `D_3 >= 1`. Must fail F2.
- **TW6 STEADY SOURCE** — the minimal term with a `tau`-independent (steady) source. Must fail T7.

**Controls — each must compile and pass:**

- **C0 COMPILE** — every lane script compiles (`python3 -m py_compile`), exit 0.
- **C1 TARGETS** — recompute N2, N4, N5, N6, N7, N10 from the committed source files; agree to
  `<= 1e-6` relative (the record's rounded prints are quoted, not re-derived).
- **C2 PHANTOM ONCE** — reproduce the `+1` coefficients of `W'` and `W` on the record's reduced
  integrand (symbolic residual 0).
- **C3 SURFACE LAW** — reproduce `dQ_encl/dtau = 4 pi x_s^2 N (Xdot_s - V)` exactly on a smooth
  witness (symbolic residual 0).
- **C4 LEDGER** — reproduce the shell-sum ledger `Q_{k+1} - Q_k = q_in - q_out` on a two-shell
  witness (residual 0), the `QW5_CAUSTIC_TRANSPORT` content.
- **C5 DONOR** — reproduce N10 = 0 from the member's own `C_don` and the constant-`M3` statement
  (`QW5_G11A_WITNESS` member JSON), and N12's patch supply.

## 10 · Honesty clauses

- Every number printed with its source file, its commit pin and the hypothesis set it depends on.
- A negative result is a deliverable. An invented pass is the one fatal error.
- The record's own words are quoted, never upgraded. This lane writes no gate word, adopts nothing,
  and does not touch the record's files.
- `_scratch/` stays untracked and is not committed.
- If a sibling lane's edit appears mid-run: reconcile in `REPORT.md`, never overwrite.
- No absolute repo path in any committed output.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
