# The derivation chain of form B, read for physicists
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Lane RDR1, 2026-12-10. This is a reading of the record, not new work. It adds no physics claim and no number. Every
statement points to the file it comes from. Paths are relative to the repository root. Two abbreviations are used for
folders: `FPC1/` means `closure_2026_12_10/FPC1_first_principles_chain/` and `DRV1/` means
`closure_2026_12_10/DRV1_derivation_spine/`. A name in backticks such as `full_chain` is a Lean theorem or
definition; the file it lives in is given beside it.

Where the record's files disagree, the later assembly wins. For the chain as a whole the later assembly is
`FPC1/FULL_CHAIN.md` (addendum A16), which supersedes `FPC1/CLOSED_CHAIN.md` (A7) for a universe with matter
(`FPC1/FULL_CHAIN.md`, lines 6-7). Other disagreements are named where they occur and listed in section 8.

---

## 1. One page first

**What the chain claims.** One Lean theorem, `full_chain` (`FPC1/FPC1_FULL.lean`), says: given one structure of 73
premises (`FullPremises`), six conclusions follow. They are the expanding background with matter on a time
interval; the clock's conserved charge on that background and its constant share; the static weak-field sector
(the law, its limits, the screen, the constructed spherical solution, the held-clock class); a statement of the
seam between the falling background and held zones; the Jeans relation; and a block that records what is not
derived (`FPC1/FULL_CHAIN.md`, "The word" and Block 2). A separate theorem, `full_chain_bh`, adds the black hole
under its own premises.

**What "closed (conditional)" means.** The record's word is **FULL CHAIN CLOSED (CONDITIONAL, with a matter
witness)**, and its own definition is: "true given the premises below, nothing more" (`FPC1/FULL_CHAIN.md`, line
13-14). It is a closed implication from listed premises, not a derivation of those premises. The record's fixed
paragraph says so in those words (`FPC1/FULL_CHAIN.md`, "Fixed paragraph"). It is not a statement that the theory is
right, and the gate card (the comparison with data) is outside the Lean.

| kind | what | where |
|---|---|---|
| PROVED in Lean | the background on an interval (Friedmann, constant vacuum density, dust dilution) from Einstein's equation; the clock's charge conserved and the share constant in time; the clock's content = dust + a stiff $a^{-6}$ part; the action's static equation and, in spherical symmetry with the cold term absent, the law; the interpolating function and the Lagrangian forced by the cap; kappa = 1/2 from the vacuum postulate; existence and uniqueness of the static spherical solution for a given density; the screen's linear kernel; the Jeans relation (linear, 1+1); Schwarzschild-de Sitter from the cited reduced equations; the seam as an obstruction | `FPC1/RESULT_FULL.md` U2-U8; sections 3.1-3.10 below |
| assumed (principles) | Einstein's equation with a stated content; baryon conservation; the clock's equation of a reduced action; the cap principle inside the AQUAL class; the vacuum postulate; the screen key (the one RULE field); no slip (cited) | `FPC1/FULL_CHAIN.md`, Block 1 |
| fitted to data | kappa = 1/2 (through the vacuum postulate), the share 5.41, the screen length L*; also v*(0) and the R_3 fraction of rule 6 | `FPC1/FULL_CHAIN.md` Block 3; `DRV1/SPINE.md` line 273 |
| fails or open | rule 6 is an input the action cannot produce (the one-stiffness problem, stated not solved); the falling / held join is OPEN; 3-D existence (S2b), S12d and S14b are OPEN in the spine; the spine word is SPINE CLOSED: NO; on data, 4 gates FAIL and G0b is NO-GO (PROVEN) | sections 4, 5 |

---

## 2. The premises in physics language

The premise structure is `FPC1Full.FullPremises` (`FPC1/FPC1_FULL.lean`, lines 45-86). It extends the static premises
of addendum A15 (`FPC1FS.StaticPremises`, `FPC1/RESULT_FS.md`). The record's own count, machine-derived
(`FPC1/fpc1_full_premises.out`): **64 top-level fields (28 own + 36 inherited) + 9 nested = 73. PRINCIPLE 12, RULE 1,
MEASURED 10, CITED STEP 1, EXISTENCE / REGULARITY 49** (`FPC1/FULL_CHAIN.md`, Block 1). For comparison, A7's
`ClosedPremises` had 82 fields.

### 2.1 Principles (12 fields)

1. **Einstein's equation on flat Friedmann-Robertson-Walker (FRW) space**, at every event whose time lies in an open,
   connected time set $I$ containing $t=0$ (field `efe`). The source has energy density
   $\rho_\Lambda(t) + B_0/a^3 + X B_0/a^3$ and pressure $-\rho_\Lambda(t)$. Here $a(t)$ is the scale factor with
   $a(0)=1$, $\rho_\Lambda$ the vacuum density, $B_0$ the comoving baryon content and $X$ the share. The clock's stiff
   remainder (section 3.3) is **dropped** from this source; the record states this as a theorem, not hidden
   (`FPC1/FPC1_FULL.lean`, lines 27-30).
2. **Baryon conservation**: $n_b(t)\,a(t)^3 = B_0$ on $I$ (field `baryons`).
3. **The clock's stiffness** $\mu_c > 0$ (field `μc`), a parameter whose value nothing fixes.
4. **The clock's equation** of the reduced action $L = N a^3 f(\tau'/N)$ with
   $f(Q) = \mu_c^2 (Q-1)^2/(2K)$, $K = 4\pi G$, holds on $I$ (field `clock_eq`).
5. **The cap principle** inside the **AQUAL class** (fields `cap`, `μq`, `Fq`, `Fq_deriv`): the field's excess over
   Newton, $g_d = g - g_N$, obeys $1/g_d = 1/g + 1/a_0$, for a response of the form $g_N = \mu_q(g/a_0)\,g$ with
   Lagrangian $F_q$, $F_q'(s) = \mu_q(\sqrt s)$ (`FPC1/CHAIN.md`, links 1-3).
6. **The vacuum postulate** (field `vac`) and the scale it fixes (`a0`): there is a length $L>0$ with
   $G\rho L = c^2/L$ and $c^2 = 2a_0 L$, where $\rho$ is the footing's density. The record proves it is equivalent to
   kappa = 1/2 (`FPC1/CHAIN.md`, link 4). It is typed PRINCIPLE in the ledger, and kappa = 1/2 is FITTED on the gate
   card.
7. **Two free constants of the static Lagrangian**, $C$ and $\Lambda$ (A9's `C`, `Λ`).

### 2.2 The one rule (1 field)

- **The screen key** `m`, Yukawa form, $0 < m < 1$ (the host-field slope of the stiffness kernel). The screen step
  itself (DRV1's `P14Screen.field`) is carried by an inherited definition (`FPC1/CLOSED_CHAIN.md`, line 91).

Two more rules enter, not as fields: **rule 6** is written into the static action as the stiffness
$\mu_K := 0$ (A9's definition `Aof`), and **rule 5** ("counted once") is the hypothesis of one conjunct
(`FPC1/FULL_CHAIN.md`, lines 42-44 and Block 3). The record: "Rules 5 and 6 are inputs, and action (A) cannot produce
rule 6's condition".

### 2.3 Measured or fitted inputs (10 fields)

`B0` (baryon content), `share0` (the initial condition $a(0)^3 n(0) = X B_0$), `G`, `c`, `H0`, `ΩΛ`, `X`,
`X_measured` ($X = 541/100$), `Lstar` and `footing` (`FPC1/FULL_CHAIN.md`, Block 1). The ledger calls 5.41 and L*
"measured"; the gate card carries them as **FITTED**, together with kappa = 1/2 (`FPC1/FULL_CHAIN.md`, Block 3 and
fixed paragraph). The spine's full FITTED list is: P6 kappa = 1/2, P11 X = 5.41, P14's L*, P16's v*(0) and R_3
fraction (`DRV1/SPINE.md`, line 273).

The scale $a_0$ is computed on one **footing** at a time, never pooled (`DRV1/SPINE.md`, rows S8b, S8c):
- canonical: $a_0 = \sqrt{\Omega_\Lambda}\, c H_0 / Z$, recorded value $9.3603\times10^{-11}$ m/s$^2$;
- alt: $a_0 = c H_0/Z$, recorded value $1.1312\times10^{-10}$ m/s$^2$;

with $Z = 2\sqrt{8\pi/3}$, $5.7888 < Z < 5.7889$ (`Scale.Z_bounds`). The two values are as printed in
`closure_2026_12_10/CTS1_clock_time_stiffness_regrade/VERDICT.md`, line 5.

### 2.4 The cited step (1 field)

- **No slip** (`noSlip`, P12): the lensing potential's gradient equals the dynamical field $g$ for the constructed
  potential. This is the statement $\Phi = \Psi$ in the weak field.

Beyond this field, the record names steps carried by definitions or hypotheses and CITED, not proved in Lean: the
reductions of the covariant action (A) to the static Lagrangian (A5), to the minisuperspace Lagrangian
$N a^3 f(\tau'/N)$ (A10) and to the 1+1 weak-field Lagrangian (A6, used by A12); the reduced field equations of the
black hole (A8); the post-Newtonian clock map and the Foster-Jacobson formulas (`FPC1/FULL_CHAIN.md`, Block 3;
`FPC1/CLOSED_CHAIN.md`, lines 90-97).

### 2.5 Existence and regularity (49 fields)

These fields say that the objects exist and are smooth enough to differentiate: the time set $I$ is open, connected
and contains 0; $a$, $a'$, $a''$, $\rho_\Lambda$, $\rho_\Lambda'$, the clock $\tau$ and its rate $v$ have the stated
derivatives on $I$; $a>0$ on $I$; $B_0>0$; $G, c, H_0 > 0$; the galaxy density $\rho$ is continuous, non-negative on
$[0,\infty)$ and has positive enclosed mass at every radius (`SuppAtZero`); $0<m<1$; the clock fields are smooth
(`FPC1/FULL_CHAIN.md`, Block 1; `FPC1/RESULT_FS.md`, ledger). A physicist normally leaves these unwritten: "take a
smooth solution" covers them. A proof assistant cannot differentiate a function it has not been told is
differentiable, so they must be stated. They are hypotheses about the mathematics, not about nature. Two of them
carry content the record found the hard way: connectedness of $I$ is needed for the charge to be constant
(`charge_not_const_disconnected`, `FPC1/RESULT_A14.md`), and `SuppAtZero` is necessary and sufficient for $g>0$ in
the spherical construction without a central mass (`FPC1/RESULT_A9.md`).

---

## 3. The chain, step by step

Order as the record derives it. Status tags are from a fixed list; "conditional on" names what the step leans on
beyond the premises of section 2.

### 3.1 Action and fields

(a) The theory starts from the record's action (A) (carrier v3s; QX17), with three fields beyond the metric: a clock
scalar $\tau$ whose level sets define the preferred time, a field $P$ carrying the law, and the Newtonian potential in
the weak field. The chain does not start from the covariant action. It starts from three reductions of it.

(b) The static weak-field density (`FPC1/RESULT_A5.md`):
$$\mathcal L_{\rm static} = -\frac{a_0^2}{K}F_j\!\left(\frac{|\nabla\Phi|^2}{a_0^2}\right) + \frac{\mu_K^2(\Phi+C)^2}{2K} - \rho\,\Phi - \frac{\Lambda}{2K},\qquad F_j = F/2,$$
$$F(s) = s - 2\sqrt s + 2\ln(1+\sqrt s).$$
The minisuperspace Lagrangian $L = N a^3 f(\tau'/N)$ (`FPC1/RESULT_A10.md`). The 1+1 weak-field Lagrangian
(`closure_2026_12_10/DJN1_dynamic_join/RESULT.md`, conventions):
$$L = -\rho S - \frac{K\rho^2}{2\mu^2} + P\,\partial_x S - W(P) - \frac{\Phi_x^2}{8\pi G} - \rho_b\Phi,\qquad S = \theta_t + \tfrac12\theta_x^2 + \Phi .$$

(c) The record checked the static reduction by reading: (A) carries $+\mu_K^2(Q-1)^2/(2K)$, and with $Q = 1/N$,
$N = 1+\Phi$, this becomes $+\mu_K^2\Phi^2/(2K)$ at leading order (`FPC1/RESULT_A5.md`, "Cited, not formalised").

(d) **CITED** (all three reductions).

(e) `FPC1/RESULT_A5.md` (QX17, JOINTS J3 sympy); `FPC1/RESULT_A10.md`; `FPC1/CHAIN.md` addendum A6 (sympy).

### 3.2 The clock's equation on the background

(a) The clock's conjugate momentum per comoving volume is a conserved charge. Its energy and pressure follow from the
same Lagrangian.

(b) With $Q = \tau'$ and lapse $N=1$:
$$\frac{d}{dt}\!\left[a^3 f'(Q)\right] = 0,\quad n = f'(Q),\quad \varepsilon = Q f'(Q) - f(Q),\quad p = f(Q),\quad \dot\varepsilon + 3\frac{\dot a}{a}(\varepsilon+p) = 0 .$$
For $f = \mu^2(Q-1)^2/(2K)$: $n = \mu^2(Q-1)/K$, $\varepsilon = n + K n^2/(2\mu^2)$, $p = K n^2/(2\mu^2)$. With $a^3 n = N_0$:
$$\varepsilon = \frac{N_0}{a^3} + \frac{K N_0^2}{2\mu^2 a^6},\qquad p = \frac{K N_0^2}{2\mu^2 a^6}.$$

(c) The Euler-Lagrange equation in the $\tau$ slot is $-\frac{d}{dt}[a^3 f'(Q)]$ (`EL_tau_explicit`); $n$ is defined as
$(1/a^3)\partial L/\partial\tau'$ and $n = f'(Q)$ is a theorem; $\varepsilon$ and $p$ are read from the $N$ and $a$
slots. Constancy on $I$ uses Mathlib's zero-derivative theorem on an open connected set. The clock's cold sector is
dust plus a stiff part ($p = \varepsilon$ part) falling as $a^{-6}$.

(d) **PROVED (Lean, conditional on the cited minisuperspace reduction)**. The equation holding on $I$ is itself a
PREMISE (`clock_eq`). The record: "the HOMOGENEOUS REDUCED ACTION (minisuperspace), not a covariant derivation of the
clock's stress tensor" (`FPC1/RESULT_A10.md`).

(e) `FPC1/FPC1_A10.lean`: `EL_tau_eq`, `nF_eq`, `charge_const`, `eps_eq`, `p_eq`, `continuity`, `quad_eps_scaling`,
`quad_p_scaling`; `FPC1/FPC1_A14.lean`: `charge_const_I`, `continuity_I`, `quad_eps_scaling_I`.

### 3.3 The background with matter on a time interval

(a) Einstein's equation with the content of 2.1 gives Friedmann's equation, a constant vacuum density, dust dilution
and a constant $a_0$, on the interval $I$. A global solution with matter does not exist, which is why the interval
form is used.

(b)
$$\left(\frac{\dot a}{a}\right)^2 = \frac{8\pi G}{3}\left(n + Xn + \rho_\Lambda\right),\quad \dot\rho_\Lambda = 0,\quad n(t) = \frac{n(0)}{a(t)^3},\quad \frac{H^2}{H_0^2} = (1+X)\,\Omega_b a^{-3} + \Omega_\Lambda .$$
Witness: on $(t_b,\infty)$, $a^3 = (M/\rho)\sinh^2\!\big(\beta(t-t_b)\big)$, $M = (1+X)m$, $\beta = \sqrt{6\pi G\rho}$.

(c) The 00 component of ELV1's computed Einstein tensor gives Friedmann. The flat-FRW contracted Bianchi identity
plus conservation of the non-Lambda sector gives $\dot\rho_\Lambda = 0$. The matter density $B_0/a^3$ is built, not
assumed, and its conservation is a theorem (A14 `dust_conserved_I`). A13 proves that every solution defined for all
real times has $n(0) \le 0$ (`no_global_matter`: $a'$ keeps one sign and $a$ reaches 0 on one side).

(d) **PROVED (Lean, conditional on Einstein's equation (`efe`) with the stiff remainder dropped)**. The record gives
the size of the dropped piece: below $10^{-20}$ of the dust term at the stiffness $10^9$/Mpc and at the BBN floor,
but not small at the KiDS-host ceiling (ratio up to about $1.4\times10^{-5}$), and about 0.067 at $\mu = 1.72 H_0/c$
(hand arithmetic, not Lean) (`FPC1/RESULT_A10.md`, F6 and Departures).

(e) `FPC1/FPC1_FULL.lean`: `background`, `background_holds`; `FPC1/FPC1_A13.lean`: `T8_background_on`,
`no_global_matter`, `consistentOn_matter`; `FPC1/FPC1_A1.lean`: `friedmann_of_einstein`, `lambda_const_of_einstein`.

### 3.4 Conservation and the constant share

(a) The clock's charge per baryon is constant in time. Its value is the initial condition. Baryons plus the clock's
full content (stiff part kept) are covariantly conserved.

(b)
$$a^3 n = X B_0 \ \text{on } I,\qquad \frac{n}{n_b} = X,\qquad \nabla_\mu T^{\mu\nu}\big[n_b + \varepsilon,\ p\big] = 0,$$
and the exact content minus the dust content used in Einstein's equation is $K (X B_0)^2/(2\mu_c^2 a^6)$ in density and
in pressure.

(c) Charge constancy (3.2) plus `share0` gives $a^3 n = X B_0$ on $I$; dividing by $n_b a^3 = B_0$ gives the share.
Conservation is ELV1's divergence on flat FRW, localised to $I$.

(d) **PROVED (Lean, conditional on `baryons`, `clock_eq`, `share0`)**. The value $X = 5.41$ is **FITTED**: "the share
is shown to be constant in time; its value is the initial condition N0/B0" (`FPC1/RESULT_A10.md`). Carl's decision
(2026-12-10) reads 5.41 as free (`closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md`).

(e) `FPC1/FPC1_FULL.lean`: `charge_eq`, `clock_frw_holds`; `FPC1/FPC1_A14.lean`: `share_const_I`,
`clock_conserved_full_I`, `exact_content_remainder_I`.

### 3.5 The static weak field

(a) The Euler-Lagrange equation of $\mathcal L_{\rm static}$ is an AQUAL equation with a Helmholtz term. For a given
density, the spherical solution with the cold term absent exists and is unique up to the central mass.

(b)
$$\nabla\!\cdot\!\left[\mu\!\left(\frac{|\nabla\Phi|}{a_0}\right)\nabla\Phi\right] + \mu_K^2(\Phi + C) = K\rho,\qquad \mu(x) = \frac{x}{1+x}.$$
Spherical construction ($\mu_K = 0$): $M(r) = \int_0^r 4\pi s^2\rho\,ds$, $g_N = GM/r^2$,
$g = \big(g_N + \sqrt{g_N^2 + 4a_0 g_N}\big)/2$, $\Phi(r) = \int_1^r g$.

(c) The EL expression is built from Lean derivatives of $\mathcal L_{\rm static}$ in planar and spherical ($r^2$
measure) form; the mass term has the Helmholtz (+) sign, and a twin with the Yukawa sign fails. Existence: the
quadratic $g^2/(a_0+g) = g_N$ has exactly one non-negative root, and the fundamental theorem of calculus gives the
field. Uniqueness needs equal central mass, and a counterexample shows that hypothesis is needed.

(d) Equation and spherical existence: **PROVED (Lean, conditional on the cited static reduction; existence for the
stated class: spherical symmetry, cold term absent)**. In three dimensions without symmetry: **OPEN** (spine row S2b,
narrowed: on boxes PROVED modulo Lieberman 1991, other domains open; `DRV1/SPINE.md`, final table).

(e) `FPC1/FPC1_A5.lean`: `ELplanar_iff`, `ELsph_iff`; `FPC1/FPC1_A9.lean`: `E1_inversion`, `sph_exists`, `E4_unique`,
`E4_needs_central_mass`; `FPC1/FPC1_FS.lean`: `static_chain`, `sphere_holds`.

### 3.6 The law and where its interpolating function comes from

(a) With the cold term absent and in spherical symmetry, the field equation integrates once to the law relating the
Newtonian acceleration $g_N$ and the true one $g$. The interpolating function is not chosen: the cap principle forces
it, and the cap principle is equivalent to the action's $F$.

(b)
$$g_N = \frac{g^2}{a_0 + g}\iff g = \nu\!\left(\frac{g_N}{a_0}\right) g_N,\qquad \nu(y) = \frac12 + \sqrt{\frac14 + \frac1y},$$
$$\frac{1}{g-g_N} = \frac1g + \frac1{a_0},\qquad 0 \le g - g_N \le a_0,\qquad (r g)^2 \to G M a_0 .$$

(c) Gauss's theorem on the spherical equation gives $\mu(g/a_0)g = g_N$ (with the centre condition). The cap
identity is one line of algebra from the law (`T1_cap_iff_law` is an iff). Within the AQUAL class, a response obeying
the cap for every $g>0$ must be $\mu(x) = x/(1+x)$ (`T2_mu_forced`), and then $F$ is unique by the mean value theorem
(`T3_F_forced`). Conversely, the cap holds iff $F_q$ is the action's $F$ (`L5_converse`).

(d) **PROVED (Lean, conditional on $\mu_K = 0$ (rule 6) and spherical symmetry)**. The record: "The link P7 -> P1 is
therefore closed GIVEN rule 6's condition, and cannot be closed without it" (`FPC1/CHAIN.md`, A5). Given the
equation, AQUAL holds on a region iff the cold term is absent there, which for $g>0$ means $\mu_K = 0$; no constant $C$
does it. The record also says the cap and the AQUAL class are themselves postulates: "The law's form is a theorem of
the cap principle, not of anything deeper" (`FPC1/CHAIN.md`, item (v)). Spine row S4: "nu is DERIVED from the action
in spherical symmetry; the action's F is postulated" (`DRV1/SPINE.md`).

(e) `FPC1/FPC1.lean`: `T1_cap_iff_law`, `T1_cap_nu`, `T2_mu_forced`, `T3_F_forced`; `FPC1/FPC1_A5.lean`: `L3_law`,
`L5_link`, `L5_aqual_iff_cold`, `L5_cold_iff_muK_zero`, `L5_converse`; DRV1 `StaticSphere.newton_limit`,
`FormB.btfr_limit`.

### 3.7 The scale: kappa and the footings

(a) The vacuum postulate fixes kappa = 1/2. It is exactly as strong as the number.

(b)
$$a_0 = \kappa\, c\sqrt{G\rho},\qquad \text{vacuum postulate} \iff \kappa = \tfrac12 .$$

(c) From $G\rho L = c^2/L$, $L = c/\sqrt{G\rho}$, and $c^2 = 2a_0 L$ gives $a_0 = \tfrac12 c\sqrt{G\rho}$. For every
$\kappa' > 0$ there is a model of every other premise with $a_0 = \kappa' c\sqrt{G\rho}$ (`T7a_kappa_free`); with
`X_measured` dropped, every $X'\ge0$ and $L'>0$ satisfy all principles (`T7b_X_Lstar_free`).

(d) **PROVED (Lean)** as an equivalence; kappa = 1/2 is **FITTED**.

(e) `FPC1/FPC1.lean`: `T4_kappa_half`, `T4_iff`, `T7a_kappa_free`, `T7b_X_Lstar_free`; DRV1 `FormB.a0_alt_value`,
`FormB.a0_canonical_value`.

### 3.8 The screen

(a) Inside a length L* gravity is Newtonian; outside, the law acts. The form of the screen comes from the action's
stiffness term $\gamma_L F(\Pi)$ in the linear regime. Its length does not.

(b) Linear kernel and point-mass excess:
$$\frac{m}{1 - m + q^2 m/2} = \frac{\chi_0}{1 + \lambda^2 k^2},\qquad \lambda = L^*\sqrt{\frac{m}{2(1-m)}},$$
$$g_x = \frac{G M\chi_0}{r^2}\left[1 - \left(1 + \frac r\lambda\right)e^{-r/\lambda}\right]\ \to\ \frac{GM}{L^{*2}}\ \text{inside}.$$

(c) The kernel is a Lorentzian; the planar kernel and the radial Yukawa smearing are exact for one fixed $m$. The P14
radius step is this curve's idealisation within two proved bounds, not exact; $\lambda = L^*$ only at $m = 2/3$
(`FPC1/CHAIN.md`, A2).

(d) Form: **PROVED (Lean, conditional on the linear regime and one fixed $m$)**. The radius step P14: **PREMISE**
(the spine's word POSTULATE; Carl's decision (2026-12-10) keeps it so). L*: **FITTED**; LSM1 and MCM1 found no
mechanism (`FPC1/CHAIN.md`, item (iii)).

(e) `FPC1/FPC1_A2.lean`: `kernel_lorentzian`, `gx_inner_limit`, `gx_deficit_le`, `lam_eq_Lstar_iff`,
`chain_screen_yukawa`, `Lstar_free`; `DRV1/SPINE.md` row S12b.

### 3.9 Jeans

(a) A uniform clock charge is unstable to clumping with the record's sign of the clock composite. The stiffness sets
the scale at which the growth rate halves.

(b) In A6's regime (the auxiliary field $\chi$ frozen, $\ell = 0$), with $\omega^2 = W_2$:
$$W_2\,(k^2 + \mu^2) = -K N_0\,\mu^2 ,$$
so $W_2 < 0$ at every $k$ and $W_2(k) = W_2(0)/2$ iff $k^2 = \mu^2$. In the locked branch ($\ell=1$) a growing mode
exists iff $k^2 < \mu^2$.

(c) The first-order residuals of A6's continuity and Poisson equations are derived as $\varepsilon$-derivatives at
$\varepsilon = 0$ (not defined), then solved for plane waves and growing modes. Growth iff $s_q = +1$.

(d) **PROVED (Lean, conditional on A6's regime: $\chi$ not perturbed, its own equation not solved; the uniform-source
subtraction $\rho_b = -N_0$; the cited 1+1 reduction)**. The record's word: **JEANS RELATION DERIVED (in A6's
regime)** (`FPC1/RESULT_A12.md`).

(e) `FPC1/FPC1_A12.lean`: `jeans_derived`, `rate_half_at_mu`, `jeans_locked`; `FPC1/FPC1_FULL.lean`: `jeans_holds`.

### 3.10 The black hole

(a) With the clock falling (on Painleve-Gullstrand time), the static spherical hole is Schwarzschild-de Sitter. On
that clock $Q=1$, so the cold term, its charge and the law all vanish: a "stealth" hole.

(b)
$$F = N = 1 - \frac{2m}{r} - \frac{\Lambda r^2}{3},\quad m = \frac{GM}{c^2};\qquad r_{\rm ph} = 3m,\quad b_c = 3\sqrt3\,m;\qquad r_M^2 = \frac{GM}{a_0}.$$

(c) From the cited reduced equations $rF' + F - 1 + \Lambda r^2 = 0$, $N = F$: the quantity $rF - r + \Lambda r^3/3$
has zero derivative on $(0,\infty)$, so it equals $-2m$. Horizons, photon sphere and shadow follow by algebra.

(d) **PROVED (Lean, conditional on the CITED reduced field equations (sympy) and the RULE fields `q_one`, `falling`)**.
The join of the falling clock near the hole to the held clock where the law acts: **OPEN**
(`FPC1/RESULT_BH.md`). The black-hole premises are a separate structure (`BHPremises`, 18 + 2 = 20 fields), not part
of the 73. BHS1 later moved the reduced Euler-Lagrange step into Lean modulo one named premise: word **S18: PROVED
MODULO NAMED POSTULATE (Palais)** (`closure_2026_12_10/BHS1_black_hole_solution/RESULT_A4.md`); the spine keeps S18
**OPEN** under its own rules (`DRV1/RESULT.md`, A15). BHS1 A1: **NO JOINED SOLUTION** in the static class.

(e) `FPC1/FPC1_BH.lean`: `sds_of_fe`, `closed_chain_bh`, `no_third_static_option`; `FPC1/FPC1_FULL.lean`:
`full_chain_bh`; BHS1 `BHS1.A4.stealth_reduced_EL`.

### 3.11 The seam between the falling background and held zones

(a) The background's cold sector needs a positive stiffness. The static sector holds at stiffness 0. On a held clock
one constant cannot do both.

(b) Held clock $Q(r) = C e^{-\Phi(r)}$, cold density $n(r) = f'(Q(r))$. With $f = \mu^2(Q-1)^2/(2K)$:
$$n(r) = \frac{\mu^2}{K}\left(C e^{-\Phi(r)} - 1\right),\qquad n = 0 \text{ on } [r_1, r_2] \iff \mu = 0\quad(\Phi \text{ strictly monotone}).$$
The background needs $a^3 f'(Q) = X B_0 > 0$, so $\mu_c \neq 0$.

(c) $f'$ vanishes only at the single rate $Q=1$, and a held region with non-zero field spans an interval of rates, so
zero density forces $\mu = 0$ (A11 L3, L5). At $\mu_c > 0$ the density is non-zero somewhere in every shell of the
constructed sphere. The same $f$ is used on both sides (`fq_same`, by `rfl`).

(d) The obstruction: **PROVED (Lean)**. Rule 6: **PREMISE**. The record: "Rule 6 is an input; this is the
one-stiffness problem, stated, not solved" (`FPC1/FULL_CHAIN.md`, Block 4). Scope: A11's uniform-rate held clock with a
cold term that is a function of $Q$ alone.

(e) `FPC1/FPC1_FS.lean`: `one_stiffness_seam`, `held_class_holds`; `FPC1/FPC1_A11.lean`: `L3_absent_iff_flat_mono`,
`L5_absent_iff_mu_zero`; `FPC1/FPC1_FULL.lean`: `seam_holds`.

**The time-dependent join (not part of `full_chain`).** DJN1 certifies the 1+1 weak-field sector for any smooth clock
in its own Lean files. Its finding: the cold density is tied to the clock's rate at every event,
$\rho = -(\mu^2/K)S$ (`lock`), so the law is on only where the cold density has a gradient, and a region with no cold
density has no law, falling, held or moving (`no_third_option_any_motion`). The record reads this as: a
time-dependent join does not supply rule 6's condition either (`FPC1/FULL_CHAIN.md`, addendum;
`closure_2026_12_10/DJN1_dynamic_join/JOIN_VERDICT.md`).

---

## 4. What is not derived

### 4.1 Fitted numbers
- kappa = 1/2 (equivalent to the vacuum postulate; ENTROPY1's horizon count cannot give it: `DRV1/SPINE.md`, P6).
- The share 5.41 (an initial condition; Carl's decision (2026-12-10) reads it as free).
- L* (no mechanism; `Lstar_free` shows every $L'>0$ carries a screen).
- v*(0) and the R_3 fraction of rule 6 (`DRV1/SPINE.md`, S16).

### 4.2 Rules that are inputs
- The cap principle and the AQUAL class (equivalent to the action's $F$; `L5_converse`).
- The screen step P14 and its key.
- Rule 5 (counted once: a hot system holds X times its baryons; baryon fraction $1/(1+X) = 100/641$).
- Rule 6 (P16: in systems slower than v*(z), the law's halo inside R_3 and the reference layout outside).

### 4.3 The seam: the one-stiffness problem
Action (A) has one cold stiffness. The background's cold sector needs it positive ($\mu_c > 0$). The law in a held
zone needs it zero there ($\mu_K = 0$, rule 6). The equation that makes these incompatible on a held clock is the
cold density of section 3.11:
$$n = f'(Q),\qquad Q = C e^{-\Phi},\qquad n \equiv 0 \text{ on a held region with } \nabla\Phi \neq 0 \iff f' \equiv 0 \text{ on the rates it spans}.$$
The lanes of 2026-12-10 tried to make the stiffness depend on something (a "key") so that it is positive on the mean
and effectively zero in held zones. Each lane's own word:

| lane | key tried | record's word | main limit |
|---|---|---|---|
| OSP1 | any cold term that is a function of the cold density (a barotrope) | **BAROTROPIC CLASS CLOSED (conditional on H and F) + STATIC LOOPHOLE NAMED**, both footings | H is the lane's extension of the forest cap, F is dust-like formation; the loophole (stiff below the z = 2 mean density, least constant $c_s$ 317.8 to 397.9 km/s at v = 300 km/s, depending on the criterion and footing) is closed by L or F, not called viable or excluded (`OSP1_one_stiffness_barotrope_class/RESULT.md`) |
| OSP2 | stiffness keyed on local densities, $\mu(\rho_b)$ or $\mu(\rho_b, n)$ | **LOCAL-DENSITY KEYS CLOSED (conditional on D and the budget bracket)**, both footings | the forest and KiDS host wells share densities; the overlap holds without D at the forest's mean point (`OSP2_local_density_key_overlap/RESULT.md`) |
| DJN1 | a join that moves, forms or oscillates | **DYNAMIC LOCK PROVED + CHARGE BALANCE + SHALLOW WATER**; join **CLOSED as a keep-out** | 1+1 weak field, smooth clocks, nothing past the first fold (`DJN1_dynamic_join/RESULT.md`, `JOIN_VERDICT.md`) |
| DJN1 A1 | a stiffness of the clock's own time on held zones | **JOIN EQUATIONS PROVED. CLOCK-TIME STIFFNESS = TIME-ONLY SWITCH (PROVED on held zones; the record's closure of time-only switches CITED)** | the cited closure was later found not to hold (CTS1); DJN1's addendum says so (`DJN1_dynamic_join/RESULT_A1.md`, `JOIN_VERDICT.md` addendum) |
| CTS1 | clock-time stiffness $m(\theta)$ | **SPLIT GROWTH LAW PROVED**; **STALE ON THE STANDING KERNEL** (row R11); late window **OPEN (linear response; X-COP unchanged)** [0.912, 1.00] / [0.759, 0.765] per Mpc on the capped host set; **EMPTY BY ROWS** on the uncapped host bound | linear response, one host model, fitted history; nothing nonlinear evolved (`CTS1_clock_time_stiffness_regrade/VERDICT.md`) |
| SHL1 | the same key, evolved as shells (nonlinear, spherical) | **SHELL LAW PROVED**; **RC BAND: LAYOUT NOT REACHED (A1)**; **LENS BAND: LAYOUT NOT REACHED (A1)**; **FOLD FIRST (A1)** | frozen start, histories and masses, isolated galaxy; "The candidate is not a member" (`SHL1_shell_switch_relaxation/VERDICT.md`) |
| TKS1 | stiffness keyed on the clock's expansion $\theta_e$ | **THETA KEY EQUATIONS PROVED**; **LAYOUT UNSTABLE, RATE GROWS WITH k (A1)**; **CLASS CLOSED (smooth theta-keyed stiffness, stiffer at rest) (A1)** | linear, short waves, Newtonian; keys flat to second order at rest and non-smooth keys outside (`TKS1_theta_keyed_stiffness/VERDICT.md`) |
| FLK1 | expansion keys flat at rest | **FLAT KEY THEOREMS PROVED**; **ELLIPTIC BAND: SYMBOL EXACT**; **GROWTH AT GALAXY WAVELENGTHS**; **CLASS CLOSED (twice-differentiable expansion-keyed stiffness, stiffer at rest; flat and plateau keys included)** | local, frozen-coefficient, weak field; keys not twice differentiable, a covariant version, a regulator and anything nonlinear are outside (`FLK1_flat_expansion_keys/VERDICT.md`) |

All lane folders are under `closure_2026_12_10/`. OSP1, OSP2 and DJN1 have no file named `VERDICT.md`; their words are
taken from `RESULT.md` (and DJN1's `JOIN_VERDICT.md`). The record's own reading of closure here is the "member
sense": "a term nobody has written is outside it" (`JOIN_VERDICT.md`, "The one-stiffness list").

### 4.4 Other limits the record names
- The covariant reductions (static, minisuperspace, 1+1, black hole) are CITED.
- The falling / held join is OPEN (A8, BHS1).
- In the static sector and the background, the static solution's density is not the background's; they share only
  $G$, $H_0$, $X$, $a_0$ (`FPC1/FULL_CHAIN.md`, "Outside the implication").
- The witness numbers are placeholders (Lambda density 1, baryons 1, stiffness 1, $X = 5.41$): joint
  satisfiability, "not a physical universe".

### 4.5 The derivation spine's own word
DRV1 grades each step S1 to S18 separately. Its word: **SPINE CLOSED: NO. SPINE COMPLETE: NO.** Counts (A11 onward,
unchanged through A15): 26 PROVED, 1 PROVED-DISCRETE (S10c-disc), 1 COMPLETE-WITH-NUMERICS (S13d), 2 POSTULATE (P14,
P16), 1 FITTED (L*), 3 OPEN (S2b, S12d, S14b); with S18, 4 OPEN over 35 rows (`DRV1/RESULT.md`, A15; `DRV1/SPINE.md`,
final table). The OPEN residuals: S2b, 3-D existence and regularity of the AQUAL field outside boxes; S12d, the
covariant post-Newtonian variation is sympy and a held clock against a moving source is NOT DERIVABLE; S14b, the
continuum health hypotheses H-W, H-R, H-T; S18, the covariant step behind the black hole's reduced equations.

---

## 5. Where the theory stands against data

The gate card is outside the Lean. `STANDING.md` at the repository root does not state the current card (its
predictions line points to the scorecard of 2026-11-12, "not re-counted since"). The current tally is stated in
`closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md` and repeated, unchanged, in
`closure_2026_12_10/CARLS_DECISION_2026-12-10_FRZ1_G11A_ERRATUM.md` (line 33):

- **Tally, each footing:** form B **10 PASSES / 4 FAILS (G2, G10c, G11a, G13a) / 2 NOT DECIDED (G15, G16) / 1 NO-GO
  (G0b)**.
- On the letter, printed beside: **10 / 5 / 2** (G0b's frozen letter, "rule 6's charge derived from the action's own
  clock flow", is unmet: FAILS / FAILS).
- G0b is recorded **NO-GO (PROVEN)**: "the action cannot deliver rule 6's charge from its own dynamics in the
  conserved-charge class".
- G0a PASSES.

The gate-fix lanes of 2026-12-10 that read this card report no change (for example
`closure_2026_12_10/FXG10_g10c_fix/RESULT.md`, line 20; `FXG2_g2_fix/RESULT.md`, line 105). This document does not
describe the gates beyond their names.

---

## 6. How to check it yourself

**Standard axioms only.** Lean prints, for every theorem, the axioms its proof uses. `propext`, `Classical.choice`
and `Quot.sound` are the three axioms of ordinary classical mathematics in Lean and Mathlib. A theorem that lists only
these uses no extra assumption hidden as an axiom. The physics premises are not axioms: they are the fields of
`FullPremises`, visible in the theorem's statement.

**0 sorryAx.** `sorry` is Lean's placeholder for a missing proof; a proof that uses one shows the axiom `sorryAx`.
"0 sorryAx" means no step was skipped. The record also checks the source for the words `sorry`, `axiom` and
`native_decide` (the last trusts compiled code) and finds none in `FPC1_FULL.lean`.

**Twins fail.** A twin (a "mutate" file) imports the built theorem and plants a deliberately false or unsupported
claim, for example the share equal to $X+1$, or a positive stiffness with zero held-clock density. It must fail to
compile. If it compiled, the check would be vacuous. The three twins U-M1, U-M2, U-M3 exit 1 as required
(`FPC1/fpc1_full_mutate.out`).

**The build command** (from the record's build script `FPC1/build_full.sh`):

    bash closure_2026_12_10/FPC1_first_principles_chain/build_full.sh <temp dir>

It runs from anywhere, works inside `fable_independent_2026/lean_2026` (the repository's Lean project, whose
`lake env` supplies Mathlib's path), sets `LEAN_NUM_THREADS=2`, and calls the `lean` binary directly with
`LEAN_PATH = <temp dir> + lake's path`. It compiles from source, in order: `FPC1`, `FPC1_A1`, `FPC1_A2`, `FPC1_A5`,
`FPC1_A6`, `FPC1_CLOSED`, `FPC1_A9`, `FPC1_A11`; BHS1's `Stealth`, `Horizons`, `FarZone`; `BHR1`; then `FPC1_BH`,
`FPC1_FS`, `FPC1_A10`, `FPC1_A14`, `FPC1_A13`, `FPC1_A12`, `FPC1_FULL`. It writes:
- `FPC1/fpc1_full_axioms.out`: the axioms of all 30 declarations, the sorryAx count, and the error / warning count;
- `FPC1/fpc1_full_premises.out`: `#print` of `FullPremises` and its parents (the 73-field ledger);
- `FPC1/fpc1_full_mutate.out`: the three twins, each expected "exit 1 -> FAILS AS REQUIRED".

The record's present outputs show 30 declarations, all on the three standard axioms, 0 sorryAx, 0 errors or
warnings, and the three twins failing. It never imports `ChainCert` and does not edit `lakefile.toml`. Each addendum
has its own script (`build_a9.sh`, `build_a10.sh`, `build_bh.sh`, and so on, in `FPC1/`). The DRV1 spine builds as the
library `DRV1` (`lake build DRV1`, `DRV1/SPINE.md`, line 5).

**Reading a theorem with pen and paper.** Open `FPC1/FPC1_FULL.lean`. Lines 45-86 are the premises; each field has a
comment with its type (PRINCIPLE, MEASURED, ...). Lines 139-158 state the clock's conclusions as equations you can
check by hand against section 3.2-3.4. Each `exact` or `refine` line names the addendum theorem that does the work;
its statement is in that addendum's `.lean` file and its hypotheses in its `RESULT_*.md`.

---

## 7. Glossary

- **Action (A)**: the record's adopted covariant action (carrier v3s, QX17). The chain uses three cited reductions
  of it, not the covariant form.
- **AQUAL class**: field equations of the form $\nabla\cdot[\mu(|\nabla\Phi|/a_0)\nabla\Phi] = 4\pi G\rho$ coming
  from a Lagrangian $F(|\nabla\Phi|^2/a_0^2)$.
- **Cap principle**: $1/(g - g_N) = 1/g + 1/a_0$; equivalent to the law.
- **Charge**: the clock's conserved Noether charge $n$ (per comoving volume $a^3 n$); in the 1+1 sector
  $N = \rho + P_x$, carried by the cold density $\rho$ and the law's phantom $P_x$.
- **Clock**: the scalar $\tau$ whose level sets define the preferred time. Its rate seen by an observer is $Q$.
- **Cold dark energy**: the cold component of the clock's charge, a gravitating field component of the clock, never a
  particle; on the background it dilutes as $a^{-3}$ (dust) plus a stiff $a^{-6}$ part.
- **Cold term**: the part $f(Q)$ of the action that gives the cold density $n = f'(Q)$; quadratic in the record,
  $f = \mu^2(Q-1)^2/(2K)$.
- **Falling clock**: a clock that runs on free-fall time ($Q = 1$); it carries no stiffness charge and the law is
  off on it.
- **Footing**: which density sets $a_0$: canonical ($\rho = \Omega_\Lambda\rho_{\rm crit}$, $a_0 = 9.3603\times
  10^{-11}$ m/s$^2$) or alt ($\rho = \rho_{\rm crit}$, $a_0 = 1.1312\times10^{-10}$ m/s$^2$). One per instance, never
  pooled.
- **Forest bound**: the record's high-redshift (z about 2 to 3) small-scale bound on the stiffness, at least 17.0 per
  Mpc (FLH1, cited by OSP1 and OSP2).
- **Gate, gate card**: the record's pre-registered data comparisons and their tally.
- **Held clock, held zone**: a clock at rest relative to the matter, $Q = Ce^{-\Phi}$ in the weak field; the law acts
  only on a held clock, which needs the cold term absent there.
- **Key**: the variable a stiffness is made to depend on (cold density, local density, clock time, expansion).
- **KiDS host wells**: galaxy-host potential wells probed by the KiDS weak-lensing survey; they bound the stiffness
  from above (at most 1.00 / 0.765 per Mpc in OSP2).
- **The law**: $g_N = g^2/(a_0 + g)$, equivalently $g = \nu(g_N/a_0)g_N$ with $\nu(y) = \tfrac12 + \sqrt{\tfrac14 + 1/y}$.
- **Lean**: a proof assistant; Mathlib is its mathematics library.
- **Minisuperspace**: the action restricted to homogeneous fields on FRW, $L = N a^3 f(\tau'/N)$.
- **Phantom mass**: $(\nu - 1)M$, the extra mass the law's field implies; non-negative for $\rho \ge 0$ (spherical).
- **R_3, v***: the radius and the speed scale named by rule 6; v*(z) $= $ v*(0)$H_0/H(z)$.
- **Rule 5**: counted once; a hot system holds X times the baryons that fell into it.
- **Rule 6**: in systems slower than v*(z), the law's halo inside R_3 and the reference layout outside; at the level
  of the static equation it is $\mu_K = 0$ there.
- **Screen**: Newton inside L*, the law outside (P14); L* FITTED.
- **Seam**: the place where the falling background (stiffness positive) meets held zones (stiffness zero).
- **Share**: $X = n/n_b$, the clock's charge per baryon; 5.41, FITTED.
- **Stiffness**: the coefficient $\mu$ ($\mu_K$ in the static sector, $\mu_c$ on the background) of the cold term.
- **Twin**: a planted false claim that must fail to compile.
- **Witness**: an explicit model satisfying all premises, showing they are not contradictory.

---

## 8. Where the record disagrees with itself or is not current

- `FPC1/FULL_CHAIN.md` and `FPC1/RESULT_FULL.md` say "DRV1's five OPEN rows (S2b, S10c-disc, S12d, S13d, S14b) are
  unchanged". The spine after its addendum A10 has S10c-disc PROVED-DISCRETE and S13d COMPLETE-WITH-NUMERICS, with 3
  OPEN rows plus S18 (`DRV1/SPINE.md`, final table; `DRV1/RESULT.md`). This document uses the spine's own counts.
- The black-hole block in FPC1 treats the reduced field equations as a CITED STEP (sympy). BHS1 A4 later proved them in
  Lean modulo the named premise `PalaisStaticSpherical`; FPC1 was not updated, and the spine keeps S18 OPEN.
- The ledger calls 5.41 and L* MEASURED and types the vacuum postulate as PRINCIPLE; the gate card carries kappa = 1/2,
  5.41 and L* as FITTED. Both appear in `FPC1/FULL_CHAIN.md`; this document reports both.
- `DJN1_dynamic_join/JOIN_VERDICT.md` first said no untested entry of the one-stiffness list was left; its own later
  addendum withdraws that for the clock-time stiffness, after CTS1.
- The current gate card is not in `STANDING.md`; it is in the decision files cited in section 5.
