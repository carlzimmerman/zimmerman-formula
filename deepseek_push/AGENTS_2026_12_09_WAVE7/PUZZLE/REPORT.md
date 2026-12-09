# PUZZLE: one U(1) modulus and a self-gravity band-pass — the unified candidate, and where it breaks

**Status: a candidate, not an adoption. This report changes no gate word.** The record stays
**10 PASSES / 5 FAILS (G0b, G2, G10c, G11a, G13a) / 2 NOT DECIDED (G15, G16)** on each footing.
kappa = 1/2 and 5.41 are **FITTED**. Footings are never pooled. No network; every number below is
read from a committed file or computed from committed numbers by `puzzle_numbers.py`.

**Source of record for the five fails:** `closure_2026_12_09/CLN1_closure_note_DRAFT/CLN1_facts.json`
(pin c990f88f26), which reads `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` and `FREEZE.md`.
The q values are recomputed from the same committed chain as
`deepseek_push/AGENTS_2026_12_09_WAVE6/SELFGRAV/selfgrav.out` (the wave-6 lane, whose verdict is
"no monotone and no band-pass screen in q reproduces the four words").

---

## 0. The answer in nine lines

1. **The action is one U(1) modulus** `Psi = (phi/sqrt 2) e^{i theta}` with the K1_CMB dust condition
   `V(phi) = (1/2) mu^2 phi^2`, current `J^mu = phi^2 grad^mu theta = |q| u^mu`, conservation exact,
   charge per baryon `n/n_b = 5.41` fixed as a boundary condition at the third caustic.
2. **The band-pass is not derived from that action.** It is a **phenomenological diagnostic**:
   `S(q) = [q^n/(q1^n+q^n)] [q2^n/(q2^n+q^n)]`, with `q1`, `q2`, `n` three fitted shape parameters.
   The modulus mass cannot set the edges: the resonance masses at the wide-binary and cluster scales
   are `6.3e-46` and `1.3e-49 eV`, while K1_CMB forces `mu >= 1.06e-24 eV` — 21 orders apart.
3. **The wide-binary Newtonian limit is IMPOSED, not derived.** The law's high-field limit is
   action-backed (G0a: static residuals <= 7e-40), but the low-q limit is `S(q) -> 0`, a rule of the
   form, not a solution of the action. Only the charge conservation and the dust equation of state
   are derived.
4. **`q` is defined covariantly** as the ratio of local field gradients at the measurement radius,
   `q = |grad Phi_int| / |grad Phi_ext|`; no absolute potential. Operationally
   `g_self = G M_b/R^2`, `g_ext = f a0` (f = 0.010-0.020, the record's field-galaxy assignment) or
   the Milky Way field for the binary. The record has no per-object field; for field galaxies q is a
   common rescaling of `g_bar/a0`, so it carries no information the acceleration key did not carry.
5. **The candidate resolves G0b and G10c conditionally, and G13a/G11a only if the charge-profile
   integral closes (not computed here). It does NOT resolve G2.**
6. **G2 is the load-bearing fail.** Remove G2 and the band-pass fits G6 + G10c + SPARC with
   *zero* violation (`q1 = 1.857`, `q2 = 2.716`, `n = 23.2`, `S(105) = 0.159`,
   `S(SPARC) = 0.753`, `S(Pal4) = 0`). Include G2
   and no band-pass fits: the wide binary needs `S = 0.103-0.214` at `q = 0.113`, while Pal 4 at
   `q = 0.234` needs `S <= 0.017` (canonical); to reach down to the binary the lower edge must fall
   below 0.113, which puts Pal 4 and the 105 inside the window and breaks G6/G10c.
7. **The parent's starting point (q1=0.16, q2=4, n=8) fails three of the four acceleration words**:
   S(WB)=0.058, S(Pal4)=0.955, S(105)=0.999, S(SPARC)=0.970. The brief's q table (`105 ~0.05-0.15`,
   `Pal4 ~5-15`) is the q at `12 R_HI` and `r_h/3`, not at the gate radii (`3 R_HI`, 41-49 pc).
8. **The first measurement that kills it is D15**, the registered DR4 wide-binary sample with sigma_b
   small enough to separate the label (early 2027): a confirmed 8-16 % boost at 20 kAU kills the
   band-pass; a Newtonian reading retires G2 as data-contradicted under Carl's G2-R decision and lets
   the rest stand.
9. **The gate table it would produce is 13/2/2 at best on both footings (14/1/2 canonical only)**:
   G0b, G10c, G11a, G13a move, G2 stays, and **G6 splits** (canonical passes with S=0; alt needs
   S=0.075-0.202, so G6 alt fails). The verified table from this lane's own scripts is **11/4/2**
   (G0b and G10c conditional, G2/G11a/G13a/G6 not closed). The record's 10/5/2 is unchanged.

---

## 1. The record and the question

The seventeen-row sheet and its five fails, as `CLN1_facts.json` carries them:

| row | record word (can / alt) | deciding number (can / alt) | source |
|---|---|---|---|
| **G0b** | FAILS / FAILS | the clock's own flow gives **1-7 %** (2-12 % seeded) of rule 6's charge; the conversion member reaches **3.4e-8..8.2e-6** (median 1.5e-6), 5.1-7.5 orders short | JCL1, FORM6, R6CONV |
| **G2** | FAILS / FAILS | form B: `gamma_v - 1 = 8.1e-6` at 20 kAU (Newtonian); DR4 `gamma-hat = 1.1375 +- 0.0629` / `1.1575 +- 0.0572`, +2.19 / +2.75 sigma | CQ2, C6, DR4 |
| **G10c** | FAILS / FAILS | AGC 114905 **-0.727 / -0.765 dex**; HUD median **-0.647 / -0.686**; line -0.10; HCR1's justified corrections J = **-0.422** | RTG10, HCR1 |
| **G11a** | FAILS / FAILS | 0.5-1.1 Mpc short by **+0.142 dex (+6.2 sigma)** / **+0.139 (+6.0 sigma)**; FBR1 central +0.077 (+3.3 sigma) and G3M -0.671 (-14.9 sigma) | FBR1 |
| **G13a** | FAILS / FAILS | ZN4 **+4.41** statistics (+3.0 to +3.5 with systematics); RTG13 **+2.69 / +2.65**; KLC1 Legacy **+3.663 / +3.379**; line Z <= 2 | ZN4, RTG13, KLC1 |

The question the wave-7 brief poses: can **one** structure — one U(1) modulus whose charge is its own
solution, plus a self-gravity band-pass for the law's boost — move all five? The brief's table claims
yes, with `q(105) ~0.05-0.15`, `q(WB) ~0.125`, `q(SPARC) ~1-3`, `q(Pal4) ~5-15`. The table below shows
that those q values are not the committed values at the gate radii.

---

## 2. The action

```
S = S_EH + S_Psi + S_m

S_EH  = ∫ d^4x sqrt(-g) (M_Pl^2/2) R
S_Psi = ∫ d^4x sqrt(-g) [ (1/2)(d phi)^2 + (1/2) phi^2 (d theta)^2 - V(phi) ]
        V(phi) = (1/2) mu^2 phi^2          (K1_CMB's dust condition: V'' = mu^2, m_r = 0)
S_m   = matter (baryons, radiation), minimally coupled
```

The modulus and its charge:

```
Psi = (phi/sqrt 2) e^{i theta},     J^mu = phi^2 grad^mu theta = |q| u^mu
grad_mu J^mu = 0                     (the theta equation; theta is shift-symmetric)
n = phi^2 theta_dot,  rho = n mu,  p = 0   (w = 0 exactly, the cold sector)
n / n_b = 5.41                       (boundary condition at the third caustic; 5.41 is FITTED)
```

This is the K1_CMB/SYNTH2 one-object cold sector: the potential is forced to be quadratic and the
pressure vanishes identically (so `c_s^2 -> 0` at the CMB), at the price of the mass premise
`mu >= 1.06e-24 eV`. The charge is a first integral: `puzzle_numbers.py` certifies the algebraic core
(n' = -3Hn, n_b' = -3Hn_b => d(n/n_b)/dt = 0 and d(n a^3)/dt = 0), and `PUZZLE.lean` certifies it in
Lean (§9).

The boost's screen, in the effective law:

```
g = g_N [ 1 + S(q) (nu(g_N/a0) - 1) ],      nu(y) = 1/2 + sqrt(1/4 + 1/y)
S(q) = [ q^n/(q1^n + q^n) ] [ q2^n/(q2^n + q^n) ],     0 < q1 < q2, n > 0
q = |grad Phi_int| / |grad Phi_ext|  at the measurement radius
```

**The band-pass is not a term in `S`.** No action term on record produces `S(q)`; the action supplies
the charge sector, and the screen is a separate postulate on the law's extra field. This is the
honest reading of the addendum's question (2): the action does not derive the screen, and it does not
derive the Newtonian wide-binary limit. In form B the screen `S(T)` is imposed; in the candidate
`S(q)` is imposed. The wide-binary Newtonian word is compatibility with the data, not an independent
prediction.

---

## 3. The parameter count (addendum requirement 1)

| parameter | status | why |
|---|---|---|
| **5.41** (charge per baryon) | **FITTED** | fitted to the primary CMB (G14); the modulus's integration constant |
| **mu** (modulus mass) | **constrained, not fitted** | K1_CMB: `mu >= 1.06e-24 eV` for `c_s^2 <= 1e-6` at z = 1100; the band-pass does not use it |
| **q1** | **FITTED** | lower edge |
| **q2** | **FITTED** | upper edge |
| **n** | **FITTED** | slope; the brief's list of four omits it |

So the count is **four fitted numbers (5.41, q1, q2, n) plus one constrained mass**, for **four
acceleration words** (G2, G10c, SPARC, Pal 4/G6). A three-parameter band-pass fitted to four words is
exactly the object the addendum rules out as a resolution. **The band-pass is a phenomenological
diagnostic, not a theory.**

Can `q1, q2, n` be derived from `mu`, 5.41 and the action's scales? The only action scale that could
set a band-pass is the modulus mass. The relevant resonance frequencies are the local dynamical
frequencies `omega = sqrt(g/R)`:

| system | g (m/s^2) | R (m) | omega (s^-1) | m_res = hbar omega / c^2 |
|---|---|---|---|---|
| wide binary, 20 kAU | 2.22e-11 | 2.99e15 | 8.6e-14 | **6.3e-46 eV** |
| 105 outer HI, 3 R_HI | ~2.4e-12 | ~2.8e20 | ~9.3e-17 | **6.8e-49 eV** |
| cluster outskirts, 1 Mpc | ~1e-11 | 3.1e22 | ~1.8e-17 | **1.3e-49 eV** |

K1_CMB's premise is `mu >= 1.06e-24 eV`; the ratio at the binary is **1.7e21**. A modulus heavy enough
for the CMB cannot resonate at kAU or Mpc scales, and a modulus light enough to resonate there fails
the CMB sound-speed line by the same enormous factor. **No derivation of the edges exists in this
action; the edges are fitted.** (The 5.41 share is a background normalization; it does not carry a
length.)

---

## 4. `q`, covariantly (addendum requirement 3)

**Definition.** At the measurement radius R, split the potential into the system's own part and the
external part by a sphere of radius R:

```
Phi = Phi_int + Phi_ext,      q(R) = |grad Phi_int(R)| / |grad Phi_ext(R)|.
```

This is a ratio of local field gradients; it is invariant under a constant shift of either potential
and does not use an absolute potential. A fully covariant version would take the ratio of the internal
to external acceleration 4-vectors, or of the electric parts of the Weyl/Ricci tensors; the record's
operational proxy is the Newtonian field-gradient ratio, which is the standard EFE separation.

**Operational values** (`g_self = G M_b/R^2`, `g_ext = f a0` with f = 0.010-0.020 for field galaxies;
the MW field 1.78-2.2e-10 for the binary; the Pal 4 field 0.075-0.135 a0):

| system | radius | M_b | q (canonical) | q (alt) |
|---|---|---|---|---|
| 105 HUDs (median) | 3 R_HI | M_star + 1.33 M_HI | **1.73** (1.30-2.59 over f) | **1.43** (1.07-2.15) |
| 105 HUDs (5-95 %) | 3 R_HI | — | 0.71-4.85 | 0.59-4.01 |
| SPARC faint quartile (n=17) | outer 3 radii | chain g_Nbar | **2.59** | **2.14** |
| SPARC all (n=153) | outer 3 radii | chain g_Nbar | 4.70 | 3.89 |
| wide binary 1.5 M_sun | 20 kAU | 1.5 M_sun | **0.101-0.125** | same |
| Pal 4 | 41-49 pc | 2.94e4 M_sun | **0.135-0.347** | 0.128-0.318 |
| Pal 4 | 45 pc | — | 0.160-0.288 | 0.152-0.264 |
| Pal 4 | r_h/3 = 7.7 pc | — | 5.5-10.0 | 5.2-9.1 |
| cluster (representative) | 1 Mpc | M_gas/0.125 | ~10.9 | ~9.1 |

**The brief's q table is not this table.** The brief's `q(105) ~0.05-0.15` is the value at
`R_out = 12 r_h` (the wave-6 sensitivity prints q = 0.11 at 12 r_h), not at the gate's `3 R_HI`
(q = 1.73). The brief's `q(Pal4) ~5-15` is the value at `r_h/3 ~ 7.7 pc`, not at the gate's measured
41-49 pc (q = 0.14-0.35). Both displacements move the systems across the window edges; they are the
first thing the parent should reconcile with lane 3.

**The structural weakness.** For field galaxies, `g_ext = f a0` is a common assignment, so
`q = (g_bar/a0)/f`: q is a common rescaling of `g_bar/a0`. The wave-2 G10C_KEY result is that the
105 and the SPARC faint quartile sit at the same MOND depth and the same values of every tested key;
SELFGRAV's K5 finds `AUC(q) = AUC(y)` to 5.0e-3. A function of q therefore cannot separate the 105
from SPARC faint; it can only order them. §7 shows that ordering is inverted relative to the required
screen.

---

## 5. Does the Newtonian wide-binary limit follow from the field equations?

**The law's high-field limit is action-backed; the wide-binary Newtonian word is not — it is imposed
by the screen.** Three separate statements:

- **The law's high-field limit** `nu(y) -> 1` as `y -> infinity` is a property of the interpolation
  `g^2/(a0+g) = g_N`. The action's static EFE reproduces the law to residuals <= 7e-40 (G0a PASSES),
  so the law part is not merely a formula: it has an action behind it. The limit itself is still a
  property of the chosen interpolation, and the interpolation is part of the action's ansatz.
- **The wide-binary Newtonian word** in form B is `S(T) -> 0` at the binary's tide. `S(T)` is rule 5,
  a rule of the form, not a solution of the action (`OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC`
  says so explicitly: "Rule 5 and rule 6 are rules, not solutions of the action"). In the candidate it
  is `S(q) -> 0` at `q < q1`, also a rule. **No action term on record produces either screen.**
- **What is derived** is the charge sector: `grad_mu J^mu = 0`, the dust equation of state
  `p = 0`, and the ratio `n/n_b` as a first integral. That is the content of the Lean certificate,
  not the Newtonian limit.

So the honest answer to the addendum's question is: **the action does not produce the wide-binary
Newtonian limit; the screen imposes it.** The G0a PASSES covers the law's static residuals, not the
screen. A G2 word that moves because `S(q)` is tuned is a *compatibility* with the DR4 measurement,
not an independent prediction. If the parent wants a derived Newtonian limit at the binary, the
action must be shown to produce a low-q cutoff; that calculation is not on record and is not in this
lane.

---

## 6. The five resolutions, with numbers

### 6.1 G0b — the charge is the modulus's own solution (conditional)

The 1-7 % clock-flow shortfall is bypassed: the charge is not delivered by the clock's flow, it is the
modulus's own conserved current. `J^mu = phi^2 grad^mu theta`, `grad_mu J^mu = 0` identically, and the
charge per baryon is an integration constant fixed at the third caustic:

```
n/n_b = 5.41   at R_3   =>   n/n_b = 5.41 everywhere (the conservation identity).
```

`puzzle_numbers.py` reads the 5.41 share and the K1_CMB mass premise; `PUZZLE.lean` proves the ratio
and `n a^3` conservation. **What this does not do:** derive 5.41. It is still FITTED to the CMB
(G14). The gate's single thing is worded "rule 6's charge derived from the action's own clock flow";
the modulus's current is not the clock's flow, so a strict reading keeps G0b FAILS. **Conditional
pass** only if the gate accepts a conserved modulus current in place of the clock flow.

### 6.2 G10c — the 105 outer HI (conditional pass)

The required screen from the gate line `|Delta| <= 0.10` (the record's line is one-sided at `-0.10`;
the symmetric reading used here is the stricter one) at `D = -0.647` and `nu = 6.73` is
`S(105) = 0.036-0.159` (canonical) / `0.032-0.143` (alt). The band-pass fits that also carry G6
(canonical) and SPARC are, for example,
`(q1, q2, n) = (2.343, 6.764, 5.60)` or `(1.857, 2.716, 23.19)`, giving
`S(105) = 0.154-0.159`. That is inside the canonical band and just outside the alt band
(0.154 vs 0.143, a 0.011 miss). **Conditional pass** on canonical; a slightly different point can
bring it to 0.14 and pass both, but the point is not unique and the 105 sits at the *lower edge* of
the window, not outside it. The gate's own `-0.10 dex` line is what makes S = 0.15 enough; a
"Newtonian" reading of the 105 would need S = 0, which the data do not require (Newtonian alone reads
+0.19 dex, also outside the line).

**Parser note.** The `-0.647` is the record's graded (UDP1/CDT1) chain. The committed `keydata`
chain in this folder reads `-0.698` (RTG10's "SI second route" value), which would give
`S(105) = 0.012-0.122` and put the band-pass's 0.154 *outside* the band. The q values are identical
(they use M_b and R_out, not V_obs), but the G10c pass is marginal and parser-dependent. The parent
should grade G10c on the same chain as lane 3 and report both.

### 6.3 G2 — the wide binary (LOAD-BEARING FAIL)

The required screen from the addendum's `gamma_v - 1 = 0.08-0.16` and the law's full boost
`nu(0.2376) = 2.611` is `S(WB) = 0.103-0.214` (canonical) / `0.092-0.191` (alt), at
`q(WB) = 0.101-0.125`. The band-pass that fits G6 + G10c + SPARC has `q1 = 1.84-2.34` and gives
`S(WB) = 0`. To reach the binary, `q1` must fall below 0.113; then Pal 4 at `q = 0.234` is inside the
window (`S ~ 0.8-1` for `n = 2-8`) and G6 fails, and the 105 at `q = 1.728` is inside
(`S ~ 0.94-1`) and G10c fails. The fit with G2 included has a **total violation of 0.103**, exactly the
binary's lower band; the fit without G2 has **violation 0.000** at `(q1, q2, n) = (1.857, 2.716,
23.19)`, with `S(Pal4) = 0`, `S(105) = 0.159`, `S(SPARC) = 0.753`. **G2 is the load-bearing fail.**

### 6.4 G13a — the cluster outer shear (target, not result)

KLC1: `pred = 1.0376`, `meas = 1.4568`, `s = 0.1144`. The profile must add

```
+0.1903 in A  (+18.3 %)  to reach Z = 2,
+0.4192 in A  (+40.4 %)  to reach Z = 0.
```

The charge profile at 0.5-1.1 Mpc is the lane-2 integral; it is not computed here. A 1/r^2 profile
that adds 0.19-0.42 at 1 Mpc adds only 0.02-0.05 at 3 Mpc, which is compatible with the 3 Mpc
overshoot (-0.671 dex), but the amplitude at 1 Mpc depends on the cluster's baryon fraction and the
third-caustic radius. **Conditional, not demonstrated.**

### 6.5 G11a — the KiDS outer lensing (target, not result)

The required addition at 0.5-1.1 Mpc is `+0.096 dex` (to 2 sigma) to `+0.142 dex` (to zero), with no
addition at 3 Mpc (where form B already overshoots by -0.671 dex). The same profile integral as
G13a must supply it; the 1/r^2 shape is compatible. **Conditional, not demonstrated.**

**Summary table.**

| row | required | candidate | status |
|---|---|---|---|
| G0b | charge from the action, 5.41 | modulus current, conservation exact, 5.41 boundary condition | conditional pass (strict gate reading: FAILS) |
| G10c | S = 0.036-0.159 at q = 1.73 | S = 0.154 at q1 ~ 1.8-2.3 | conditional pass (edge) |
| **G2** | **S = 0.103-0.214 at q = 0.113** | **S = 0 at q1 = 1.8-2.3; S ~ 0.8-1 if q1 < 0.113** | **FAILS** |
| G13a | +18.3 % to +40.4 % in A at 1 Mpc | profile integral not computed | conditional |
| G11a | +0.096 to +0.142 dex at 1 Mpc | profile integral not computed | conditional |
| G6 (pass) | S(Pal4) <= 0.017 can / 0.075-0.202 alt | S = 0 with q1 = 1.8-2.3 | **can PASSES, alt FAILS** |

---

## 7. The band-pass arithmetic, and why it cannot be a band-pass

The required S values at the committed representative q values, and the q ordering:

| system | q | S required (canonical) | S in the best 3-word fit |
|---|---|---|---|
| wide binary | 0.113 | **0.103-0.214** | 0.000 (fails G2) |
| Pal 4, 45 pc | 0.234 | **0.000-0.017** | 0.000 |
| 105, 3 R_HI | 1.728 | **0.036-0.159** | 0.154 |
| SPARC faint | 2.588 | **0.609-1.000** | 0.633 |

The required pattern is a **valley**: the lowest q (WB) needs a moderate screen, the middle q (Pal 4,
then the 105) needs a small one, and the highest q (SPARC) needs a large one. A band-pass has a single
**peak**, not a valley. Algebraically, with `x = q^n`, `a = q1^n`, `b = q2^n`,

```
S(x2) - S(x1) = b (x2 - x1)(a b - x1 x2) / [(a+x1)(a+x2)(b+x1)(b+x2)].
```

Hence if `x1 < x2 < x3` and `S(x1) > S(x2)`, then `a b - x1 x2 < 0`, so `a b - x2 x3 < 0` and
`S(x2) > S(x3)`. A lower q with more screen forces every higher q to have less. The Lean theorem
`bandpass_single_crossing` proves this, and the two instances
`no_bandpass_fits_WB_Pal4_105` and `no_bandpass_fits_WB_105_SPARC` prove the two valleys are
impossible (§9).

**The subset test.** Dropping each word in turn and re-minimising the violation:

| dropped | best (q1, q2, n) | violation | S(WB) / S(Pal4) / S(105) / S(SPARC) |
|---|---|---|---|
| none | 2.343, 6.764, 5.60 | **0.103** | 0.000 / 0.000 / 0.154 / 0.633 |
| G10c | 1.968, 100, 1.94 | 0.099 | 0.004 / 0.016 / — / 0.629 |
| Pal 4 (G6) | 2.343, 6.764, 5.60 | 0.103 | 0.000 / — / 0.154 / 0.633 |
| **G2 (WB)** | **1.857, 2.716, 23.19** | **0.000** | **— / ~0 / 0.159 / 0.753** |
| SPARC | 0.129, 0.130, 7.31 | 0.036 | 0.205 / 0.013 / ~0 / — |

The **G2** row is the load-bearing fact: **without G2 the band-pass fits the other three exactly.**
With G2, the best violation is 0.103 (the binary's lower band). Dropping G10c alone does not help
(0.099); dropping Pal 4 alone does not help (0.103). The binary is the irreconcilable word.

The parent's starting point `(q1, q2, n) = (0.16, 4, 8)` is not close:

```
S(WB) = 0.058,  S(Pal4) = 0.955,  S(105) = 0.999,  S(SPARC) = 0.970.
```

It fails G2 (0.058 < 0.103), G6 (0.955 >> 0.017), and G10c (0.999 > 0.159); only SPARC passes. The
band-pass must instead sit at `q1 ~ 1.8-2.3` to pass G6 + G10c + SPARC, and then it cannot reach the
binary.

**Why the brief's table looked like it worked.** The brief places the 105 *below* the binary
(q ~0.05-0.15) and Pal 4 *above* the window (q ~5-15). Then a band-pass with `q1 ~0.16` gives the
105 S ~0 and the binary S ~0.12, and `q2 ~4` gives Pal 4 S ~0 — the design works. The committed
values at the gate radii are the opposite: the 105 is 13.8x *above* the binary (q = 1.73 vs 0.113),
and Pal 4 is only 2x above it (q = 0.234), inside the window, not above it. The brief's q values are
the q at `12 R_HI` and `r_h/3`; the gates measure at `3 R_HI` and 41-49 pc. **The q-radius convention
is the first kill, and it is a choice, not a measurement.**

The wave-6 SELFGRAV lane reached the same conclusion from its own grid: "no monotone and no band-pass
screen in q reproduces the four words; the q ordering is inverted." This report sharpens it: a
band-pass *does* reproduce G6 + G10c + SPARC (the 105 is at the lower edge, not inside), and the one
word it cannot reproduce is G2. The load-bearing fail is G2, not G10c.

---

## 8. The gate table it would produce

The record's words are unchanged. The candidate's column is a **projection** with three statuses:
`unchanged`, `conditional` (moves only if a named number closes), `fails`.

| row | record | candidate | status | the number |
|---|---|---|---|---|
| G0 | FAILS | PASSES* | conditional | modulus current replaces the 1-7 % clock flow; 5.41 still FITTED |
| G1 | PASSES | PASSES | unchanged | q(Cassini) >> q2, S -> 0 |
| **G2** | **FAILS** | **FAILS** | **load-bearing fail** | S(WB) needed 0.103-0.214; band-pass at q1~1.8 gives 0 |
| G3 | PASSES | PASSES | unchanged | PPN/planets |
| G4 | PASSES | PASSES | unchanged | c_T = c |
| G5 | PASSES | PASSES | unchanged | slip |
| **G6** | **PASSES** | **PASSES can / FAILS alt** | **conditional, splits** | S(Pal4) 0 can (<=0.017) / alt needs 0.075-0.202 |
| G7 | PASSES | PASSES | unchanged | field, not particle |
| G8 | PASSES | PASSES | unchanged | health of the modulus not certified here |
| G9 | PASSES | PASSES | unchanged | alpha1 = alpha2 = 0 |
| G10 | FAILS | PASSES* | conditional | via G10c; G10a/b/d unchanged |
| G10c | FAILS | PASSES* | conditional | S(105)=0.154 at q1~1.8; canonical band 0.036-0.159 |
| G11 | FAILS | PASSES* | conditional | via G11a |
| G11a | FAILS | PASSES* | conditional | +0.096 to +0.142 dex at 1 Mpc; profile integral not computed |
| G12 | PASSES | PASSES | unchanged | MW curve |
| G13 | FAILS | PASSES* | conditional | via G13a |
| G13a | FAILS | PASSES* | conditional | +18.3 % to +40.4 % in A; profile integral not computed |
| G14 | PASSES | PASSES | unchanged | 5.41 FITTED; mu >= 1.06e-24 eV |
| G15 | NOT DECIDED | NOT DECIDED | unchanged | sigma_b 0.0629/0.0572 still cannot separate the label |
| G16 | NOT DECIDED | NOT DECIDED | unchanged | Carl's decision 12-07n |

`*` = conditional; the strict gate reading of G0b (the clock's own flow) keeps it FAILS.

**Tallies** (17 rows, each footing):

```
record:                  10 PASSES / 5 FAILS / 2 NOT DECIDED
candidate, best case:    13 PASSES / 2 FAILS / 2 NOT DECIDED   (G2, G6 alt)
candidate, canonical:    14 PASSES / 1 FAIL  / 2 NOT DECIDED   (G2 only)
candidate, verified here: 11 PASSES / 4 FAILS / 2 NOT DECIDED  (G2, G11a, G13a, G6 alt)
```

The best case is **not** 14/1/2 on both footings: G6's Pal 4 target is footing-split (canonical
`S <= 0.017`, alt `S = 0.075-0.202`), and one band-pass value cannot satisfy both while also fitting
the 105 and SPARC. The candidate trades **G6** for **G10c**: the net over the record is **+3 at best**
(G0b, G10c, G11a, G13a move; G6 is lost), and +2 if only one of G11a/G13a closes.

---

## 9. The Lean certificate

`PUZZLE.lean` (compiled with `lake env lean` in `fable_independent_2026/lean_2026`, Lean
4.34.0-rc2 + cached Mathlib):

- `bandpass_pos`, `bandpass_lt_one`: `0 < S(q) < 1` for `0 < q1 < q2`, `q > 0`.
- `bandpass_sym`: `S(q1) = S(q2)` — the two edges carry the same value.
- `bp_diff`: the exact difference identity (the sign is the sign of `(x2 - x1)(a b - x1 x2)`).
- `bp_single_crossing`, `bandpass_single_crossing`: the single-peak/single-crossing theorem.
- `no_bandpass_fits_WB_Pal4_105`: the load-bearing instance — with the committed q values
  `q(WB)=0.113`, `q(Pal4)=0.234`, `q(105)=1.728`, a band-pass cannot give both the binary and the
  105 more screen than Pal 4 (a valley).
- `no_bandpass_fits_WB_105_SPARC`: the second valley — the binary and SPARC cannot both have more
  screen than the 105.
- `charge_ratio_deriv_zero`, `comoving_charge_conserved`, `charge_is_first_integral`: the FRW charge
  core (`n/n_b` and `n a^3` are first integrals).

**Compile result:** exit 0; nine theorems; every `#print axioms` line reads
`[propext, Classical.choice, Quot.sound]`; no `sorryAx`; no `sorry` in the proof terms.
**Mutant:** `PUZZLE_MUTATE.lean` flips the single-crossing conclusion and asserts that the 105 lies
outside the parent's `(0.16,4,8)` window. It **exits 1** with
`linarith failed to find a contradiction` at the flipped conclusion (line 65) and
`unsolved goals ⊢ False` at the numeric assertion (line 69). The certificate bites.
`puzzle_lean_check.py` re-runs both files and checks the exit codes, the `sorryAx` absence and the
axiom set; its own run is reported beside this file (`puzzle_lean_check.out` when the parent runs it).

**Scope:** the certificate is algebra, conditional on the committed q values. It does not certify
that q is the right physical variable, that the screen is a law, or that the action derives it. That
is stated in the file's header and is the point of §3 and §5.

---

## 10. The first measurement that would kill the whole structure

**D15, the registered DR4 wide-binary sample** (`sigma_b` small enough to separate the label; the
record's current `sigma_b` is 0.0629 / 0.0572, and the deciding data are due early 2027). The
candidate's band-pass predicts `S(WB) = 0` at `q = 0.113`, i.e., a Newtonian wide binary. The current
DR4 reading is `gamma-hat = 1.1375 +- 0.0629` / `1.1575 +- 0.0572` (+2.19 / +2.75 sigma), not
decisive. Two outcomes:

- **A confirmed boost of 8-16 % at 20 kAU** (D15 lands on the boost side): the band-pass is dead.
  No `q1` can give the binary its boost without putting Pal 4 and the 105 inside the window and
  breaking G6/G10c (§7). Under Carl's G2-R decision the row is already read as data-contradicted on
  the boost side; the structure would have no carrier.
- **A Newtonian reading** (D15 lands on the Newton side): G2 retires as data-contradicted under
  G2-R, and the band-pass's `S(WB)=0` is consistent. The structure then stands on G0b, G10c, G11a,
  G13a — conditional on the profile integrals.

**A nearer-term, sharper test:** the wide-binary boost versus separation at 5-10 kAU, where
`q = 0.03-0.06` and the band-pass predicts `S = 0` (Newtonian). The `q1 ~ 1.8` window that fits
G6+G10c+SPARC puts the 5-10 kAU binary far below its lower edge. A measured boost there — even at
2 sigma — excludes that window without waiting for D15. The DR4 sample's Arm A band is
`1.1614-1.1814` (canonical), and the CQ2 prediction for the screened form B is Newtonian, so the
data to bin by separation are on record.

**The addendum's three-way test** (EFE_MATCH: isolated dwarfs vs satellites vs wide binaries at
matched `g_bar`) is the structural version of the same kill: if the anomaly tracks `g_ext`, the
self-gravity screen dies; if it tracks potential depth after controlling for `g_ext`, a structural
screen is supported. The candidate's `q = (g_bar/a0)/f` is a common rescaling of `g_bar/a0` for field
galaxies, so it cannot produce a class separation that `g_bar` does not already produce.

---

## 11. What this lane did not compute, and what the parent must reconcile

- **G13a and G11a's profile integrals.** The targets are +0.1903 to +0.4192 in A at 1 Mpc (G13a) and
  +0.096 to +0.142 dex (G11a), with no addition at 3 Mpc. The modulus's charge profile at cluster
  outskirts is lane 2 / lane 5's number; this lane only states the target and the sign. If the
  profile undershoots, G13a/G11a stay FAILS and the candidate's best case drops to 11/4/2.
- **The G0b value.** 5.41 is still FITTED; the modulus current makes the layout a solution but does
  not derive the number. A strict gate reading keeps G0b FAILS.
- **The health of the new modulus.** G8's PASSES is unchanged; the modulus's own perturbations
  (ghost/gradient conditions) are not certified here. K1_CMB's `c_s^2` pass covers the background
  dust mode, not the full health.
- **The full covariant q.** The field-gradient ratio is the record's operational proxy; a Weyl/Ricci
  ratio is not computed. The q values are sensitive to the radius convention (the 105 moves from 1.73
  at 3 R_HI to 0.11 at 12 R_HI; Pal 4 from 0.23 at 45 pc to 8 at r_h/3).
- **The band-pass's action origin.** No term in `S` produces `S(q)`. If the parent wants a theory
  rather than a diagnostic, the next calculation is a coupling of `J^mu` to the acceleration 4-vector
  whose static solution gives a band-pass in `q`; that is not on record.

---

## 12. Files and reproduction

| file | what |
|---|---|
| `REPORT.md` | this report |
| `numbers.json` | every number: the five-fail record, q per sample, S targets, the band-pass fits, the resonance masses, the G13a/G11a targets |
| `puzzle_numbers.py` | recomputes `numbers.json` from `CLN1_facts.json` and the committed `keydata` chain; no network |
| `puzzle_gate_table.py` | reads the seventeen words, writes `gate_table.json`, prints the three tallies |
| `PUZZLE.lean` | the band-pass + charge-core certificate (zero sorry, axioms subset) |
| `PUZZLE_MUTATE.lean` | the flipped-expectation twin (must exit 1) |
| `puzzle_lean_check.py` | compiles both files and checks exit codes, `sorryAx`, and the axiom set |
| `gate_table.json` | the 20-row detail table and the three tallies |

Run order (from the repository root):

```
python3 -B deepseek_push/AGENTS_2026_12_09_WAVE7/PUZZLE/puzzle_numbers.py
python3 -B deepseek_push/AGENTS_2026_12_09_WAVE7/PUZZLE/puzzle_gate_table.py
python3 -B deepseek_push/AGENTS_2026_12_09_WAVE7/PUZZLE/puzzle_lean_check.py
```

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing; changes no gate word.
