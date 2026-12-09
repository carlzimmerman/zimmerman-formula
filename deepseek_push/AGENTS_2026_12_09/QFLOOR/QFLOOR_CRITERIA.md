# QFLOOR frozen criteria: a sign-definite charge floor for the static two-Poisson carrier

Written 2026-12-09 before any QFLOOR script, derivation or number of this lane. Information only: adopts nothing,
changes no gate word. kappa = 1/2, 5.41 and ell are FITTED. Footings never pooled. No particle is used. No fetch.

**Not blind.** Read before writing: CONTEXT_BRIEF.md; SEF2 (criteria, RESULT, `sef2_posthoc.py`); SFR1 (criteria,
RESULT, `sfr1_derive.py`, `sfr1_modes.py`, `sfr1_departures.py`, RESULT_A2_A3, addenda A2/A3/A4 and `sfr1_a4.out/.json`);
RGT1 (criteria, RESULT, `rgt1_local.out/.json`); GMA1 (criteria, RESULT); GQS1 (criteria, RESULT); SFR1's committed
`.json` outputs read only. Nothing in those folders is modified.

## 1. The question

SFR1 found the clock charge rho~ negative in the equatorial band of every external field, with a growth rate
Gamma = sqrt(|rho~| / w) unfiltered and Gamma = sqrt(|rho~|/w) / F(k) filtered (unbounded). A4 found the lobe bounded
in form B's carrier where the mu_K dust beats |Pi|, unbounded where it does not. QFLOOR asks: is there a charge floor

    rho_eff = rho~ + |rho~| f(...)   or any sign-definite completion   with   rho_eff >= 0,

that (S2) keeps SEF2's static law Phi = (1 + F m F) phi_N / (1-u)^2 EXACTLY (every m, every F^2, every direction c,
every source), (H2) bounds the negative lobe (no growth unbounded in k), (G1) keeps the solar quadrupole below Park's
line, and what are the linearized growth rate and the binary force of the resulting carrier?

## 2. The carrier, frozen

SEF2's member, C5's quadratic structure (GMA1 sec. 2). Units 4 pi G = 1, c = 1. Frozen-Fourier static model with
P = Phi, chi the two fields, m the secant response, F^2 the filter, u the cross-term coefficient:

    L = -k^2 Phi^2 + k^2 (Phi - chi)^2 + m k^2 F^2 chi^2 + 2 u k^2 Phi chi + 2 rho Phi.

Static equations: the Phi equation gives chi = phi_N/(1-u); the chi equation gives Phi(1-u) = chi(1+m F^2), i.e.
Phi = (1+m F^2) phi_N/(1-u)^2. The **charge** is the object the chi equation reads as its source,

    Pi := -k^2 (Phi - chi) = -k^2 (m F^2 chi + u Phi),   on the solution  Pi = -(m F^2 + u) rho/(1-u)^2,

i.e. (u = 0) minus the filtered phantom density, and in real space Pi = Delta(Phi - chi) = div[(nu-1) grad chi].
The **pencil** is GMA1/SFR1's: modes V xi = omega^2 H xi with V[xi] = int rho~ |grad xi|^2, so
omega^2 = rho~/w and the floor acts on rho~.

## 3. The floor class (frozen)

A floor is a map G: Pi -> Pi_eff = G(Pi), inserted as the source of the chi equation, with G(Pi) = Pi for Pi >= 0
(only the negative part is lifted) and G >= 0. The script studies the two-parameter family that contains every
candidate named in the task,

    G(Pi) = (1+a) Pi + b |Pi| + c,    so  G'(Pi) = 1 + a + b sign(Pi),

(clipping = a = -1/2, b = 1/2, c = 0; offset only = a = 0, b = 0, c > 0; "rho~ + |rho~| f" with constant f = b = f,
a = 0), plus the two-parameter smooth family G_eps(Pi) = (Pi + sqrt(Pi^2 + eps^2))/2 (sign-definite completion).
Nonlocal and pencil-level completions are named in the report, not graded as members.

## 4. Words

| word | condition |
|---|---|
| **A FLOOR KEEPS THE LAW EXACT** | some member has G(Pi) = Pi identically on every static solution with Pi < 0 somewhere, i.e. exactness and a floor coexist |
| **NO FLOOR KEEPS THE LAW EXACT** | the algebra shows the two conditions are incompatible; beside it, per footing, the growth rate, the quadrupole and the binary force of (i) the unfloored carrier, (ii) clipping, (iii) the constant offset |
| **NOT EVALUABLE** | a control fails |

The word is about the static law at the level of the field equations. A completion whose coefficient is a functional of
the background and which is quadratic in the khronon perturbation is outside the class: it is named, given its price and
its numbers, and does not decide the word.

## 5. Controls (a failed control makes the word NOT EVALUABLE)

- **K1 (SEF2):** the unfloored model reproduces Phi = (1+mF^2) phi_N/(1-u)^2 by sympy `simplify`, residual exactly 0.
- **K2 (QUMOND):** at u = 0, F = 1 the model is QUMOND; the nonlinear spherical check (SFA1's equations) gives
  g = g_N nu(g_N/a0), spread 0 over the grid.
- **K3 (charge identity):** Pi = -k^2(Phi-chi) equals div[(nu-1) grad chi] in the spherical nonlinear model (numeric
  spot check against the closed form), and = -(mF^2+u) rho/(1-u)^2 in the linear model (sympy, exact 0).
- **K4 (multipoles):** with the linear EFE pattern rho~ = lambda GM (1-3 cos^2 theta)/r^3, the exact pattern has
  int g dmu = 0 and int g P2 dmu = -0.8; the kept (positive) part gives J0 and J2; the two integrals are computed
  analytically, not tabulated.
- **K5 (SFR1 reproduction):** GA, canonical, Sun: the unfiltered growth time from SFR1's D3 minimum reproduces
  RESULT's 1.0 Myr, and the filtered rates at k ell = 1, 10, 100 reproduce its 0.6 Myr, 2e-16 yr, 0.
- **MUTATE:** drop the exactness requirement and grade only (H2) + (G1). Clipping must then pass, so the word must
  change. Own output files.

## 6. Numbers required (information, per footing, never pooled)

- the committed negative minima (SFR1 D3 N160, A1, A1b; A4's six rows per footing);
- w = nu - 1 at the Sun's and the binaries' fields; the unfiltered and filtered growth times at k ell = 1, 10, 100;
- the offset needed for G >= 0: c = max(-Pi) over the record; its density, its ratio to rho_crit, its uniform
  acceleration at 1, 8, 100 kpc and 1 Mpc in m/s^2 and in a0; its equivalent Lambda against Lambda_obs;
- the multipole ratios J2/I2 and J0/I2; the clipped quadrupole against Park and against the template's 0.657 / 0.745;
- the binary force: the template's committed gamma4, gamma16 and chi2; the clipped lobe's spurious charge and its
  acceleration at 20 and 30 kAU; the response factor in the band.

## 7. By-hand expectation, stated before any number

**NO FLOOR KEEPS THE LAW EXACT.** Reason, before any script: the Phi equation fixes chi independently of the charge,
and the chi equation then fixes Phi = chi + G(Pi)/k^2. The law is Phi = chi(1+mF^2), so it holds for every m and every
source iff G(Pi) = Pi identically on every static solution. The negative lobe is a region of a static solution; a floor
has G != Pi there. Hence exactness and a floor are mutually exclusive. The two horns: a sign-adaptive G lifts the
lobe but multiplies the boost mF^2 by G'(Pi) in [0, 1] there (clipping: 0, i.e. no boost in the band); a constant
G = Pi + c keeps G' = 1 but is a uniform density c, and c >= 3.2e-28 s^-2 (the committed band minimum), which is
thousands of a0 at galactic radii. The exact carrier itself (no floor) keeps Q2 = 0.657 / 0.745 x Park and the
template's binary force; its only defect is SFR1's unbounded negative charge, which is what a floor was meant to cure.

**Risk.** A nonlocal or pencil-level completion that multiplies only the xi-quadratic term could be law-exact (it
vanishes at xi = 0). The script must say so and price it, and the word must be stated for the action class only.

## 8. What this lane does not do

- No new covariant action; no field solve beyond the frozen-Fourier static model, SFR1's committed sign maps and the
  spherical nonlinear spot check.
- No re-grade of G1, G2 or G8; the rows are quoted from RGT1 and SFR1, never changed.
- No Leaning of the physics: Lean (if written) certifies only a finite arithmetic instance of the word logic.
