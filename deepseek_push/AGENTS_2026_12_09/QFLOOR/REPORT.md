# QFLOOR RESULT: no charge floor keeps SEF2's static law exact

**NO FLOOR KEEPS THE LAW EXACT** — canonical and alt read the same word.

Criteria: `QFLOOR_CRITERIA.md`, written and committed in this folder before any QFLOOR script or number. Information
only: adopts nothing, changes no gate word (G1, G2, G8 stay as recorded). kappa = 1/2, 5.41 and ell are FITTED.
Footings never pooled. No particle is used. No fetch. Files inside `deepseek_push/AGENTS_2026_12_09/QFLOOR/` only.

The by-hand expectation in the criteria was this word, with both horns. It held.

## 1. The question and the carrier

SFR1 found the clock's charge rho~ negative in the equatorial band of every external field, with a growth rate
Gamma = sqrt(|rho~|/w) unfiltered and Gamma = sqrt(|rho~|/w)/F(k) filtered — unbounded as k -> infinity. A4 found the
same lobe in form B bounded where the mu_K dust beats |Pi|. QFLOOR asks whether a **sign-definite charge floor**

    rho_eff = rho~ + |rho~| f(...)     or any sign-definite completion,    rho_eff >= 0,

can keep SEF2's static law **exactly**,

    Phi = (1 + F m F) phi_N / (1 - u)^2,                                            (S2)

bound the negative lobe, and keep the solar quadrupole below Park — and what the resulting growth rate and binary
force are.

The carrier is SEF2's member in C5's quadratic structure (GMA1 sec. 2), units 4 pi G = 1, c = 1, frozen-Fourier static
model:

    L = -k^2 Phi^2 + k^2 (Phi - chi)^2 + m k^2 F^2 chi^2 + 2 u k^2 Phi chi + 2 rho Phi.     (1)

The Phi equation gives chi = phi_N/(1-u); the chi equation gives Phi(1-u) = chi(1 + m F^2), i.e. (S2). **The charge is
what the chi equation reads as its source:**

    Pi := -k^2 (Phi - chi) = -k^2 (m F^2 chi + u Phi),     on the solution   Pi = -(m F^2 + u) rho/(1-u)^2.   (2)

At u = 0 this is minus the filtered phantom density; in real space Pi = Laplacian(Phi - chi) and, in the lobe where
there are no baryons (Laplacian(chi) = 0), Pi = div[(nu-1) grad chi]/(1-u) exactly. The pencil is GMA1/SFR1's:
V xi = omega^2 H xi with V[xi] = int rho~ |grad xi|^2, so omega^2 = rho~/w and the floor acts on rho~.

The three identities that decide the lane are (1), (2) and the residual identity below. **The charge is not an
independent coefficient: it is the Laplacian of the field difference whose value the law fixes.**

## 2. The theorem and its algebra (`qfloor_derive.py`, sympy, exact)

The Phi equation fixes chi = phi_N/(1-u) **independently of the charge**. The chi equation then gives

    Phi = chi - G(Pi)/k^2                                                          (3)

for any floor Pi -> G(Pi). Subtracting the law,

    Phi/phi_N - (1 + m F^2)/(1-u)^2  =  -(G(Pi) - Pi)/rho.                          (4)

Equation (4) is exact: sympy returns zero for the difference between the left side and -(G-Pi)/rho (control T1).
It says the law holds for every m, every F^2, every direction c and every source **iff G(Pi) = Pi on every static
solution**. A floor is a map with G != Pi on Pi < 0. The negative lobe is a region of a static solution where
Pi < 0. Therefore:

> **No floor keeps (S2) exact.** The only exact member of the charge class is the identity G = Pi, which does not
> floor anything.

Reading of the frozen word: the criteria's condition ("G = Pi identically ... with Pi < 0 somewhere") is read
operationally, as in the script, as *a member that is exact and has G != Pi on Pi < 0*. The identity is exact but is
not a floor; the script counts exact members that floor and returns 0 on both footings.

The two-parameter family G = (1+a) Pi + b|Pi| + c contains every candidate named in the task (clipping a = -1/2,
b = 1/2; "rho~ + |rho~| f" with constant f, a = 0, b = f; offset a = 0, b = 0, c > 0). Its residual has m-coefficient
F^2 (a + b sign Pi); exactness for both signs of Pi forces a = b = 0, and then c = 0. Sympy's solve returns exactly
one solution, (a, b, c) = (0, 0, 0). The smooth completion G_eps = (Pi + sqrt(Pi^2 + eps^2))/2 fails the same way:
its slope is (1/2)(1 + Pi/sqrt(Pi^2 + eps^2)), which is 1/2 at Pi = 0.

### The two horns

- **Horn A, sign-adaptive (clipping).** On Pi < 0 the floored law value is `1/(1-u)`: the boost m F^2 is simply
  absent (T3; the Lean certificate proves this instance, 10/9 against 200/81). In general the perturbed boost is
  m F^2 G'(Pi_bg), and G' in [0, 1] wherever the background charge changes sign. For clipping G' = 0 on the whole
  band: the MOND response is switched off in 57.7 % of the shell.
- **Horn B, constant offset.** G = Pi + c keeps G' = 1 but adds the residual -c/rho, i.e. an extra field
  -c r^2/6 — a **uniform density c** (4 pi G rho = c). Making Pi + c >= 0 everywhere needs
  c >= 3.21e-28 s^-2 (canonical) / 2.91e-28 (alt).

So the two horns break the law in the two different places it can be broken — the response or the background — and
only the identity survives. **Neither horn is a floor.**

### There is no third horn inside the action class

Any term quadratic in the khronon perturbation xi vanishes at xi = 0 and so never enters the Phi/chi static equations:
that is the only way to change the pencil without changing (S2). Two realisations exist and both cost:

- **f(Q), Q = N the lapse.** With Q - 1 = -Phi + xidot + (1/2)|grad xi|^2 (GMA1 sec. 2), a function f expanded about
  Q = 1 has background -f'(1) Phi + (f''(1)/2) Phi^2 and quadratic f'(1)(xidot + |grad xi|^2/2). The coefficient of
  |grad xi|^2 is f'(1)/2 and the coefficient of -Phi is f'(1): **the same number buys the stiffness and a uniform
  source.** Lifting the charge by Delta needs f'(1) = -Delta, which is a uniform density Delta (FQ1).
- **Pencil level.** A term whose coefficient is a functional of the background, |Pi_bg| theta(-Pi_bg), is law-exact
  (it vanishes at xi = 0) and is sign-adaptive. But the coefficient is a nonlocal, non-analytic functional of the
  background, |Laplacian(Phi - chi)|, and no local term of the C5 action carries it (FQ2). It is a prescription on
  the quadratic action, not a term in an action.

## 3. Numbers

### 3.1 Growth rates (`qfloor_numbers.py`; SFR1's committed minima, read only)

w = nu - 1 at the Sun's field: 0.30837 (canonical), 0.35883 (alt); at the binaries' field 0.36177 / 0.41944.
Unfiltered Gamma = sqrt(|rho~|/w); filtered Gamma = Gamma/F(k).

| cell | rho~ min (s^-2) | unfiltered t_g | k ell = 1 | k ell = 10 | k ell = 100 |
|---|---|---|---|---|---|
| can GA | -3.2137e-28 | 0.982 Myr | 0.60 Myr | 1.89e-16 yr | 0 |
| can Y1 | -1.0779e-28 | 1.70 Myr | 0.85 Myr | 1.68e4 yr | 170 yr |
| can P2 | -1.0641e-28 | 1.71 Myr | 0.76 Myr | 656 yr | 0.068 yr |
| can P4 | -1.0845e-28 | 1.69 Myr | 0.69 Myr | 3.7 yr | 4.3e-8 yr |
| alt GA | -2.3432e-28 | 1.24 Myr | 0.75 Myr | 2.39e-16 yr | 0 |
| alt Y1 | -7.77e-29 | 2.15 Myr | 1.08 Myr | 2.13e4 yr | 215 yr |
| A1 can / alt GA | -2.5852 / -2.9103e-28 | 1.094 / 1.113 Myr | | | |
| A1b can / alt GA | -2.8794 / -2.7568e-28 | 1.037 / 1.143 Myr | | | |

**K5 control:** the GA canonical row reproduces SFR1's RESULT table (1.0 Myr; 0.6 Myr; 2e-16 yr; 0), and A2's
1.093 / 1.111 Myr. The floor changes all of this to zero growth where it bites — that is not the issue; the issue is
what it does to the law.

### 3.2 Horn B's price

| | canonical | alt |
|---|---|---|
| c = max(-rho~) over the record | 3.2137e-28 s^-2 (GA band, D3 N160) | 2.9103e-28 s^-2 (GA at A1) |
| rho = c/(4 pi G) | 3.83e-19 kg/m^3 | 3.47e-19 kg/m^3 |
| rho / rho_crit (H0 = 70) | 4.16e7 | 3.77e7 |
| uniform g at 1 kpc | 3.31e-9 m/s^2 = 35 a0 | 3.0e-9 = 26 a0 |
| uniform g at 8 kpc | 2.64e-8 m/s^2 = **283 a0** | 2.40e-8 = **212 a0** |
| uniform g at 100 kpc | 3.31e-7 m/s^2 = 3.5e3 a0 | 3.0e-7 = 2.6e3 a0 |
| equivalent \|Lambda\| = c/c^2 | 3.58e-45 m^-2 | 3.24e-45 m^-2 |
| \|Lambda\| / Lambda_obs | 3.25e7 | 2.94e7 |

A uniform density of 4e7 rho_crit is a 283 a0 acceleration at 8 kpc: it would dominate every rotation curve. The
record's own dust bound (A4: 3.82e-34 s^-2, 200 x the cosmic dust mean) is 8.4e5 times too small. Horn B is
observationally dead before it is theoretically interesting.

### 3.3 Horn A's price: the EFE multipoles

The negative lobe is the linear EFE pattern rho~ = A (1 - 3 cos^2 theta), A < 0, outside the baryons
(SFR1's KL control, 2 %). Clipping keeps rho~ > 0, i.e. g = 1-3mu^2 < 0 (the polar caps, 42.3 % of the sphere;
the band is 57.7 %). Analytic integrals:

| | exact | clipped |
|---|---|---|
| int g dmu (l = 0, net charge) | 0 | -0.76980 |
| int g P2 dmu (l = 2) | -0.8 | -0.49208 |

So clipping keeps **0.61510** of the l = 2 coefficient (closed form 1 - 2 sqrt3/9) and creates an l = 0 coefficient
of **0.96225** in the same units — a spurious net charge where the exact EFE pattern has none. The law's error in the
band is not a small correction: it is the boost itself.

### 3.4 The solar quadrupole (G1)

Two numbers, two methods. Q2 is in units of Park's line 5.2e-27 s^-2.

**(i) The carrier's own row is RGT2's form B-G** — SFA1's own solver, and SEF2's static law is the same law:
**Q2 = 0.2624 / 0.3072 Park** at ell = 6.978 kAU (0.26-0.31 over the filter lengths on record), with **no S' term**
(this carrier has no screen function). That is a pass with a 3.8 / 3.3 x margin. My own crude 1D filter mode gets
0.0390 / 0.0186 Park, i.e. it under-predicts SFA1's solver by 6.7 / 16; it is quoted as a lower-bound check only and
is never the deciding number.

**(ii) A cross-check of the integral.** Re-implementing RGT1's `tzz_template` with the screen factor switchable
reproduces RGT1's committed values to the last digit — a control:

| mode | canonical | alt |
|---|---|---|
| control: TSS1's screen, recomputed | 0.65670 | 0.74478 |
| RGT1 committed | 0.65670 | 0.74478 |
| bare QUMOND (no screen, no filter) | **6.0525** | **6.5879** |
| carrier (RGT2 form B-G) | **0.2624** | **0.3072** |
| crude filter mode (lower bound) | 0.0390 | 0.0186 |
| clipped (upper bound: 0.6151 x) | 0.1614 | 0.1890 |
| constant offset (no l = 2) | 0.2624 | 0.3072 |
| form B-T (RGT1: template + S') | 1.4284 | 1.6021 |

**The finding that matters here is the bare row: without the filter, the exact carrier fails G1 by 6.1 / 6.6 x.**
The filter, not the exactness alone, is what keeps the quadrupole under Park; form B-T buys the same suppression
with the screen and then pays for it with the S' term. SEF2's carrier gets it from the filter and has no S' term.
Clipping the charge moves Q2 by at most the angular factor 0.6151 (the quadrupole is dominated by r <~ ell, inside the
lobe; this lane's crude mode puts 93 % of it inside 1.9 ell, so the true change is smaller): <= 0.161 / 0.189 Park,
still below Park. **The floor's damage is not in G1.**

### 3.5 The binary force (G2)

The carrier's static law is the template's, so its binary force is the template's. The linear response tensor on the
law gives the range [1 + w_t, 1 + m] = [1.0759, 1.3618] (canonical, g_e = 1.9e-10) and [1.0957, 1.4194] (alt), with
isotropic averages 1.2665 / 1.3115. The committed template values sit inside that range: gamma4 = 1.16250 / 1.21812,
gamma16 = 1.16281 / 1.19828, bins chi2 8.19 / 9.12 against the line 14.07 (RGT1). The separation ladder (1.5 Msun):
g_N = 3.56e-10, 6.18e-11, 2.22e-11, 9.89e-12 m/s^2 at 5, 12, 20, 30 kAU, Kepler periods 2.9e5 to 4.2e6 yr — all
sub-a0, all in the EFE regime.

The floor's back-reaction on the binary, from the clipped lobe (linear EFE profile, 4 ell < r < 12 ell):

- clipped charge 7.23e-2 / 8.13e-2 Msun;
- monopole: zero at 5 and 20 kAU by the shell theorem (nothing enclosed inside 4 ell = 26 / 30 kAU); 6.3e-14 m/s^2 =
  3.3e-4 g_e at 30 kAU on canonical, 0 at 30 kAU on alt (4 ell = 30 kAU there);
- l = 2 tidal field 1.9e-22 m/s^2 (1e-12 g_e);
- interior potential shift -1.24e3 m^2/s^2, constant, no force.

**The binary force is unchanged at the 1e-3 level. The floor does not lose G2; it loses the law.** That is the
lane's sharpest result: the one requirement a floor cannot meet (exactness) is not the one any gate row measures.
RGT2 already reads form B-G G2 PASSES at the edge (post hoc, one draw of sixteen populations, ell searched after the
rows were seen); this lane adds nothing to that word and takes nothing away.

## 4. What the exact carrier does, and what it does not

Without a floor, SEF2's carrier is the best G1/G2 object on record: exact law, no key-variation term, Q2 0.2624 /
0.3072 Park (3.8 / 3.3 x margin), the template's binary force and chi2. Its only defect is SFR1's unbounded negative
charge. QFLOOR shows that defect cannot be cured by a charge floor without paying with the law, and that the two
available payments are both excluded:

- sign-adaptive: the MOND boost is switched off in 57.7 % of the external-field shell, the EFE quadrupole falls to
  0.615 of its value and a spurious EFE charge appears at 0.96 of the quadrupole coefficient;
- constant: 283 a0 at 8 kpc, 4.2e7 rho_crit, 3.3e7 Lambda_obs.

### FSY1 closes the other end of the same door

FSY1 (`closure_2026_12_08/FSY1_floored_filter_symbol`) floored the *symbol* instead of the charge:
Phi = (1-eta)^2 F m F phi + eta x [the unfiltered law's saturated a0]. Its frozen word was withdrawn; the post hoc
reading is **NO FLOOR WINDOW**, short by 1.14 dex (canonical) and 1.29 dex (alt): health needs eta >= 7.2e-5 while
Mars allows <= 5.18e-6 / 3.73e-6, because the identity piece re-admits eta a0 at the planets (5.3 / 6.5 x Mars's
line). FSY1's floor is a floor on the response; this lane's is a floor on the charge. **The response floor dies on
Mars; the charge floor dies on the charge identity.** The floor door is closed from both ends, and the two failures
are independent.

## 5. Rows, quoted and unchanged

| row | line | what this lane computed | word |
|---|---|---|---|
| G1 Cassini | Park 5.2e-27 s^-2 | carrier 0.2624 / 0.3072 Park (RGT2 form B-G); clipped <= 0.1614 / 0.1890; bare QUMOND 6.05 / 6.59 | carrier and clipped **PASS**; bare QUMOND FAILS; form B-T 1.428 / 1.602 FAILS |
| G2 wide binaries | chi2 14.07, Arm A band | template chi2 8.19 / 9.12, gamma4 1.16250 / 1.21812, gamma16 1.16281 / 1.19828; floor back-reaction <= 3e-4 g_e | unchanged: RGT2 reads form B-G **G2 PASSES (AT THE EDGE, POST HOC)**, so the carrier's data side is met on record; the floor does not move it |
| G8 | SFR1's package | floor G' = 0 kills the growth where it bites | **unchanged**: SFR1's UNSTABLE stands for the unfloored carrier; the floor buys health with the law |
| A4 (form B) | G4's rho_tau > 0 | dust wins in 6 of 12 rows; the 6 surviving lobes have Gamma 1.0-3.8e-16 s^-1, 33-120 e-folds / 10 Gyr | quoted, not re-graded |

No gate word is changed by this lane. What QFLOOR contributes to G2 is the statement that the carrier's data side is
already met and that no floor can be added to it: the G2 route must cure the charge elsewhere (SFR1's own "a filter on
the charge term as well" needs an action outside A2's class — FSY1's and this lane's results both say that action is
not a floor).

## 6. What is proven, what is assumed, what is not done

**Proven (sympy exact, `qfloor_derive.py`):** the static law (K1); the charge identity in the linear model and in the
spherical nonlinear model (K3a, K3b, residual exactly 0); the residual identity (4) (T1); the uniqueness of the
identity among exact members of the family (T2, one solution); the clipped and rescaled law values (T3); the f(Q)
coefficient identity (FQ1); the multipole integrals (K4, exact rationals). The Lean certificate proves the clipping
instance and the count logic (exit 0), and its mutant exits 1; axioms [propext, Classical.choice, Quot.sound].

**Assumed / numerical:** the lobe is the linear EFE pattern (SFR1's KL control, 2 %); the u-correction to the charge
identity is O(u) <= 5e-6 in SEF2's window and vanishes exactly in the lobe; the carrier's Q2 is RGT2's committed
form B-G row (SFA1's solver), not recomputed here — this lane's own 1D filter mode is a crude lower bound that
under-predicts it by 6.7 / 16, and it is labelled as such; the clipped quadrupole uses the angular ratio only (an
upper bound); the A4 rows are quoted, not recomputed.

**Not done:** no nonlinear field solve with a floor; no covariant action carrying a floor (none exists — that is the
result); no EFE fit; no re-grade of any row; no kappa claim. The lane's SFR1 Y1 row at k ell = 100 is 170-215 yr
where SFR1's RESULT prints 390 yr for the same cell (a factor 2.3; both are far below any dynamical time and nothing
here depends on it).

## 7. Files

| file | what it holds |
|---|---|
| `QFLOOR_CRITERIA.md` | frozen criteria (written before any script or number) |
| `qfloor_derive.py`, `.out`, `.json`; `_MUTATE.*` | K1-K4, T1-T3, R1-R2, FQ1-FQ2, the word; MUTATE |
| `qfloor_numbers.py`, `.out`, `.json` | growth, offset, multipoles, quadrupole, binary force, A4 rows |
| `qfloor_make_numbers.py`, `numbers.json` | the deliverable, every number with units and provenance |
| `QFLOOR.lean`, `QFLOOR_lean.out`; `QFLOOR_MUTATE.lean`, `QFLOOR_MUTATE_lean.out` | exit 0 / exit 1 |

kappa = 1/2 and 5.41 FITTED; ell FITTED. Cold dark energy, never a particle. Adopts nothing, changes no gate word.
