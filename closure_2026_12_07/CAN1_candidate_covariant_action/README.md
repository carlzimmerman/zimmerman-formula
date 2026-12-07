# CAN1: the candidate covariant action S[g, Phi], graded as one action

**Final word: FAILS AT 4.** Family A first fails at 2, family B at 4, and family B also FAILS LOCALLY at 7. The short
form is `RESULT.md`.

**Process:**
- Criteria `FROZEN_CRITERIA.md` (local 1031709dee, origin d423dc23a7), committed alone before any script or number.
  The record check is `RECORD_CHECK.md`.
- Departures `DEPARTURES.md`:
  - D1: sign slips in two control comparisons; the first run is kept as `can1_symbolic_run1_defect.out`;
  - D2: a method change for 1c and 3 after a sympy simplify stalled.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. **Adopts nothing.** Words change only by the owner's dated decision.

## The candidate and how S was fixed

    S = ∫ sqrt(-g) [ (M_Pl^2/2)( R + 4 a0^2 S(z) [x - ln(1+x)] - 2 alpha (D.a)^2 ) + K(Q) ]

**S was fixed before any number.** S(z) = 1 - exp(-z^-2), in two families:
- **A (literal):** z = L*^2 |D a|. It screens only out to ~81 AU around the Sun.
- **B (record-matched):** z = L* |D a| / |a|. It screens out to ~0.34 pc around the Sun in the 1.778e-10 field.
  - The example form handed to the lane, L*^2 |D a| / a, has units of length, so B is its dimensionless repair.

L* = 25 pc. A family passes only if it passes every computed item; families are never mixed.

## Item by item

### 1. Static weak limit

**1a (sympy, exact spherical metric, eps scaling).** With S = 1, alpha = 0 the Psi equation is lap(Psi - Phi) = 0, and
the Phi equation is (1/4 pi G) d_r[r^2 Phi'^2/(a0 + Phi')] = rho r^2.
- This is div[mu grad Phi] = 4 pi G rho with mu = x/(1+x): **the law**, g = [g_N + sqrt(g_N^2 + 4 a0 g_N)]/2.
- The J coefficient is (M_Pl^2/2) 4 a0^2 = a0^2/K, form B's after eliminating P.

**1b.** The alpha term gives lap Phi - alpha lap^2 Phi = 4 pi G rho.
- That is X14's **C2 with s = +1**.
- Phi = -(GM/r)(1 - e^{-r/l}) at alpha = l^2 solves it (K6).

**1c.** With S general, the Phi equation carries S' terms and becomes 4th order in Phi. Neither family's non-GR
Lagrangian touches Psi at O(GM). At fixed S it is mu_eff = 1 - S/(1+x).

**1d. SPARC, 3389 points in 175 galaxies.** Smooth screen from the tidal norm, and granular Newtonian holes around
stars with fill fraction f, read through Maxwell Garnett.
- **A: LAW KEPT.** z <= 6e-8, f <= 8e-9.
- **B: SMALL SHIFT** on both footings.
  - Median -0.001 dex. SBdisk tercile medians at most -0.0019 dex. p05 -0.020 / -0.021.
  - The tail (`can1_info_1d_tail.out`, information): 5.1 % / 5.5 % of points shift by more than 0.02 dex, and 31 by
    more than 0.1 dex. They sit in the innermost points of dwarfs (CamB, UGC 4305, UGC 5750, NGC 4068, NGC 2366 at
    R < 0.5 kpc, g_obs ~ 0.01-0.05 a0).
  - There both the smooth screen (z ~ 1-3) and the holes (f -> 1) make the core Newtonian, down to -0.85 / -0.89 dex.
  - Four galaxies have a median shift <= -0.02 dex.
  - kappa_f = 2.4 (the uniaxial bracket) gives about 80 % of these shifts.
  - This screen, unlike form B's Pi stiffness (SSG1), does not sum to the law around stars. The effect is small in
    bulk and large in dwarf cores.

The P9 caveat (RTS1 [R28]): at mu_K != 0 the static limit gains +mu_K^2 Phi, so the law holds only at mu_K = 0, as in
form B.

### 2. Solar System

**Cassini Q2** (ARA2 solver; the screen is frozen on Newton plus the uniform external field at 1.778e-10):

| | canonical | alt | word |
|---|---|---|---|
| A | 3.114e-26 | 3.480e-26 | **FAILS** |
| B | 1.468e-30 | 2.004e-30 | **PASSES** |

- A's screen sits at 0.010 r_M, at the solver's inner boundary, so Q2 is the unscreened law's.
- n = 4 changes nothing: A gives the same, B gives 1.9e-30 / 2.6e-30.

**Other Solar System rows, both families:**
- **Planetary tail:** passes. A: Saturn 1.7e-16 / 2.1e-16 against 7.0e-15. B: < 1e-22.
- **alpha1:** passes. |alpha1| <= 7e-27 for A and ~1e-29 for B, because eta_eff = 2 S/(1+x)^2 at 1 AU.
- **alpha2:** X15 is singular at beta = 0, so it carries G9's beta = 0 status.
- **Unscreened information** (from the MUTATE run): eta_eff ~ 5e-16, so even the unscreened law gives alpha1 ~ 2e-15.
- **Double neutron star:** eta_eff <= 5e-44.
- **The alpha term inside a neutron star:** 3.5e-18.

Carried beside item 2: K(Q) at P9 without rule 6 is JDB1 Case A, about 1e7 over the ephemeris bounds.

### 3. Lensing

**PHI = PSI AT O(GM) HOLDS** for both families. The S J and alpha Lagrangian at O(eps^2) has no Psi.

Information: the J term's O(eps^3) Psi coefficient is printed in `can1_symbolic.out`, a slip of order a0 r / c^2.

### 4. DOF and stability

**4a: 3 DOF (UNITARY GAUGE, STRUCTURAL).** sympy, on a 1+1 ADM metric:
- a_x = d_x ln N;
- the projected D_x a_x equals the intrinsic one;
- no d_t appears, so N stays auxiliary.

RGR1 (c) independently has COUNT 3 for C2.

**4b: NO GHOST, but GRADIENT UNSTABLE (new)** as frozen. The run uses X14's disp with C2 and Hm/S0, and K4 (KA1-KA3)
passes. The result:

    omega^2 = K rho0 [M_L M_T (alpha k^4 + k^2 - mu_K^2) - S0 k^2 (M_T - (M_T - M_L) sin^2 theta)]
              / [(1 + alpha k^2)(M_L M_T mu_K^2 + S0 k^2 (M_T - (M_T - M_L) sin^2 theta))]

`can1_info_4b.py` (information) shows what the instability is:
- At M = 1, theta = 0, mu_K = 0 it reads K rho0 (alpha k^2 + 1 - S0) / (S0 (alpha k^2 + 1)).
- Form B's marginal omega^2 = 0 turns negative for rho0 < 0 under either alpha > 0 or S0 < 1.
- The rate is bounded, sqrt(K |rho0| M / S0): the free-fall rate times sqrt(M/S0). It is not Hadamard.
- It is the class form B already has at rho0 < 0, M_theta > 1 (omega^2 = K rho0 (M - 1)).
- What is new is the 1/sqrt(S0) amplification wherever the screen is on.
- RGR1 (origin 13da374a6a) reaches the same word for C2 alone: C2 FAILS (A-UV), a bounded rate, rho0 < 0 only.
- The scan counted S0 = 1 rows with alpha > 0 among the 144, so the line's label "alpha > 0, S0 < 1" means "alpha > 0
  or S0 < 1".

**4c (third derivatives of the clock outside unitary gauge): NOT DONE**, as declared in the criteria.

### 5. Rule 6 from K(Q)

**NOT PRODUCED (CARRIED).**
- sympy confirms a_mu = -h_mu^nu d_nu ln Q for a general clock. S(z) and (D.a)^2 are built from a and D only, so they
  enter the shift current only through a. That is form B's law-halo structure.
- The dust is K(Q) alone. For it the record holds:
  - RTS1 [R23]: "Rule 6 alone keeps the cold dark energy out of them";
  - JDB1 Case A;
  - JCL1's member-sense closure, doors H1 (FLH1), H8 (OUT1 533-1621 km/s) and H10 (CKC1).
- The cluster rows (QX18 +0.210 / +0.189, X-COP +0.467 / +0.435) are untouched.

### 6. Rule 5 ("counted once")

**NOT PRODUCED.** No term refers to a system's thermal state, its infall history or a 5.41 share. The shift current's
conservation is rule 2, which form B already has.

### 7. GW speed

The tensor gradient coefficient picks up -2 JC a0^2 C_SJ from S J on a background with a != 0. The alpha term leaves
c_T unchanged (it adds only a mass-like h^2 term).

Max |c_T - 1| over the scan (x 0.1-1e4, z^2 1e-4-1e4, nine orientations):
- **A:** 9.7e-25 / 2.1e-24, **PASSES**.
- **B:** 1.5e-14 / 2.2e-14, **FAILS LOCALLY** against the 7e-16 line (GW170817's upper side).

Reading for B: |c_T^2 - 1| ~ 1.4e-18 J(x) where z_B ~ 1, so the line is crossed only at x >~ 1e3 (g >~ 1e-7 m/s^2)
with a tidal length ~ L*, as in galaxy nuclei. The path-averaged value for GW170817's 40 Mpc is far below 7e-16. That
is a by-hand estimate, not computed.

## What it means

- The literal candidate (A) is the unscreened law in the Solar System: Cassini kills it, as CQ2X1's pincer says.
- The record-matched screen (B) passes Cassini and the planets. It costs:
  - Newtonian dwarf cores;
  - a local c_T shift in galaxy nuclei;
  - a 1/sqrt(S) amplification of form B's own negative-charge mode.
- Even with those read leniently, the candidate is form B with a different screen plus C2. It still needs rules 5 and
  6 by hand. Nothing in it produces the cold component's placement.

## Files

- Symbolic run: `can1_symbolic.py` → `.out` / `.json`. MUTATE: `can1_symbolic_MUTATE.*`. Defect run:
  `can1_symbolic_run1_defect.out`.
- Numerics: `can1_numeric.py` → `.out` / `.json`, plus `parts/` (cached Cassini solves). MUTATE: `can1_numeric_MUTATE.*`.
- Information scripts, written after the words printed and changing none: `can1_info_1d_tail.py`, `can1_info_4b.py`.
- Lean: `CAN1.lean` (exit 0) and `CAN1_MUTATE.lean` (exit 1), with their `.out` files.

Run from the repo root:

```bash
PYTHONHASHSEED=0 OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/CAN1_candidate_covariant_action/can1_symbolic.py
```

```bash
OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/CAN1_candidate_covariant_action/can1_numeric.py
```

Add `--mutate` to either for the twin. The symbolic run takes about 5 minutes and the numerics about 25 s.
