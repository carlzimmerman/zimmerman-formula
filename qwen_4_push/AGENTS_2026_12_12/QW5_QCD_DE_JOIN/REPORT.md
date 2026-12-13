# QW5_QCD_DE_JOIN — REPORT

**Can the QCD-vacuum dark energy of Lee, van de Bruck, Di Valentino, Van Waerbeke & Zhitnitsky
(arXiv:2606.20036, ApJ 1012 172) supply the evolving rho_DE(z) that the framework's
`a0(z)/a0(0) = sqrt(rho_DE(z)/rho_DE(0))` requires?**

Criteria `FROZEN_CRITERIA.md`, committed alone as **5f9dc38863** before this lane held a script,
number or capture. Run: `python3 -B qcd_de_join.py` (1.2 s, exit 0). Independent checker:
`python3 -B controls/check_qcd.py` (exit 0). Twins: `MUTATE=dropbeta|wminus1|swapfoot`, each exit 1.
No network. No fabricated number: every figure below is printed by a committed script and its
capture. Footings are reported separately and never pooled. kappa = 1/2, the share 5.41 and L*
are FITTED. This lane adopts nothing and changes no gate word.

## 1. Verdict

**PARTIAL (where).** With the word-bearing clauses as frozen:

| clause | word | number |
|---|---|---|
| S1 scale, canonical a0(0) = 9.3603e-11 | **PASS** | needs `c_H = 0.021167`, i.e. 5.8 % above the paper's stated top 0.02 |
| S1 scale, alt a0(0) = 1.1312e-10 | **PASS** | needs `c_H = 0.025580`, i.e. 27.9 % above 0.02 (inside the frozen 3/2 freedom) |
| S2a shape at z = 1 and z = 2 | **PASS** | A1: +0.0030 / -0.0104 dex; A2: +0.0194 / +0.0100 dex |
| **S2b shape at z = 3** | **FAIL** | A1: **-0.0912 dex** (18.9 % low); A2: -0.0700 dex |
| S2c declines (R(3) < 0.90) | **PASS** | R(3) = 0.597411 (A1) / 0.627334 (A2) |
| S3b w route + phantom crossing | **PASS** | w(0) = -0.955, w(3) = -2.048, one crossing at z = 0.6305 |
| S4 footing separation | **PASS** | ratio 1.208508274 at every z, both columns at their own level |
| S5 the record's DESI DR2 rows | **NOT EVALUATED** | z ~ 0, no z-evolution content (sec. 5) |

No kill fired: no INCOMPATIBLE trigger (S1 passes on both footings, S2a passes, S2c passes); the
word is PARTIAL on S2b alone. In one sentence: **QCD-DE supplies the framework's rho_DE(z) in
scale, in sign, and in shape out to z = 2 — at z = 3 the central fit is 18.9 % below the record's
CPL-based prediction, which is 1.8x the frozen design ceiling and 1.2x the record's own looser
z_max = 3.5 ceiling; the paper's own 68 % parameter box contains a passing background.**

## 2. The mechanism, in the paper's own equations (nothing added, nothing repaired)

Eq. (16) `H^2 = (8 pi G/3) rho_t + Hbar H beta`; Eq. (17) the positive root; Eq. (19)
`rho_DE = 3 Hbar H beta/(8 pi G)`; Eq. (22) a sigmoid `beta(z) = A_q/(1 + exp((z-z_q)/Delta z_q))`
with `A_q = 1 + exp(-(1+z_q)/Delta z_q)` from `beta(-1) = 1`; Eq. (20) for Hdot; Eq. (18) for
`w_DE = P_DE/rho_DE`. On the paper's central fit `z_q = 0.68`, `Delta z_q = 0.82`,
`Lambda_QCD = 100 MeV`, `H_0 = 67.74`, `beta(0) = 0.78593`, `A_q = 1.12889`.

Because the paper derives `Hbar` from its own closure `1 = sum Omega_i` (its Sec. II.5), the only
free shape parameter is `Omega_m`; every arm below is closed exactly, `h(0) = 1`, and the
Friedmann residual is <= 3.7e-16 (C6). Four arms: A1 and A2 are the paper's own `Omega_m` bracket
(word-bearing), A3 and A4 are the two ends of its Eq. (10) `Hbar` bracket (info: at a fixed
`H_0` those are not fit-consistent cosmologies, because closure forces `Omega_m = 0.385` and
`0.698` respectively).

## 3. rho_DE(z) and w_DE(z) (Q1)

| arm | z | beta | rho_DE [kg/m3] | rho_DE/rho_crit,0 | rho_DE^(1/4) [eV] | w_DE |
|---|---|---|---|---|---|---|
| A1 (Om 0.306, Hbar 59.81) | 0 | 0.78593 | 5.980913e-27 | 0.693909 | 2.253276e-03 | -0.95473 |
| | 0.5 | 0.62615 | 6.336444e-27 | 0.735158 | 2.286041e-03 | -0.97396 |
| | 1 | 0.45569 | 6.169520e-27 | 0.715791 | 2.270834e-03 | -1.11030 |
| | 2 | 0.18810 | 4.236841e-27 | 0.491561 | 2.067203e-03 | -1.55994 |
| | 3 | 0.06295 | 2.134584e-27 | 0.247656 | 1.741610e-03 | -2.04792 |
| A2 (Om 0.373, Hbar 54.03) | 0 | 0.78593 | 5.403429e-27 | 0.626909 | 2.196797e-03 | -0.90814 |
| | 0.5 | 0.62615 | 6.024162e-27 | 0.698927 | 2.257339e-03 | -0.93910 |
| | 1 | 0.45569 | 6.012455e-27 | 0.697569 | 2.256241e-03 | -1.08778 |
| | 2 | 0.18810 | 4.203644e-27 | 0.487709 | 2.063142e-03 | -1.55202 |
| | 3 | 0.06295 | 2.126511e-27 | 0.246719 | 1.739961e-03 | -2.04564 |
| A3 (Hbar 53, info) | 0 / 3 | | 5.300077e-27 / 2.118691e-27 | 0.614918 / 0.245812 | 2.186216e-03 / 1.738359e-03 | -0.90028 / -2.04528 |
| A4 (Hbar 26, info) | 0 / 3 | | 2.600038e-27 / 1.395033e-27 | 0.301658 / 0.161853 | 1.829648e-03 / 1.565917e-03 | -0.73422 / -2.03894 |

Three structural facts fall out of the paper's own equations and matter for the join:

- **rho_DE(z) is not monotone.** It rises from z = 0 to a maximum near z ~ 0.5 (A1: +5.9 %), then
  declines. `w` crosses -1 exactly at that maximum (below it w > -1, above it w < -1),
  which is the paper's "quintessence-like today, phantom in the past": w(0) = -0.95473,
  w(3) = -2.04792, crossing at **z = 0.630542** (A1) / **0.743323** (A2). The paper's quoted
  "z ~ 0.67" is reproduced at `Omega_m = 0.3251`, inside its own 0.306-0.373 bracket — an
  independent check that the implementation is the paper's model and not a lookalike.
- **The two w routes agree**: route A (`-1 - (1/3) dln rho_DE/dlna`) and route B (Eq. 18 with
  Hdot from Eq. 20) agree to 1.3e-14 relative at every grid point (C3), and the independent
  5-point finite-difference route in `controls/check_qcd.py` agrees to 3.2e-11. So Eqs. (16)-(20)
  are mutually consistent as implemented, and Eq. (23)'s "a d beta/dln a" is `a x d beta/dln a`
  (= -dbeta/dz), verified to 4.9e-11 (C9); reading it as `d beta/dln a` would put a (1+z) error
  into w.
- **The model's own adiabatic justification fails from z ~ 1.** Eq. (14)'s
  `(3/2)(H/Hbar)|1+w_tot|` = 0.5735 (z=0), 2.2641 (z=1), 4.5899 (z=2), 7.3798 (z=3) on A1. The
  paper knows this: beta(z) is introduced as a stand-in for a suppression it says "is not
  currently feasible" to compute. So rho_DE(3) is an extrapolation of a switch function, not a QCD
  computation. The scale (Eq. 8-10) is a QCD computation; the z-shape above z ~ 1 is not.

## 4. a0(z)/a0(0) = sqrt(rho_DE(z)/rho_DE(0)) (Q2)

`R(z)` is footing-independent under the shared law `a0 = kappa c sqrt(G rho_DE(z))` (the
record's own reading, `A0ZB5_CRITERIA.md` sec. 0). Each footing's absolute column is its own
level times R(z); both are printed, neither is pooled.

| z | QCD A1 R(z) | QCD A2 R(z) | record (CPL DES5) | rival a0 ~ cH | LambdaCDM | a0 can, A1 | a0 alt, A1 | a0 can, A2 | a0 alt, A2 |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 1.000000 | 1.000000 | 1.00 | 1.00 | 1.00 | 9.360300e-11 | 1.131200e-10 | 9.360300e-11 | 1.131200e-10 |
| 0.5 | 1.029293 | 1.055878 | (+0.025 dex) | — | 1.00 | 9.634492e-11 | 1.164336e-10 | 9.883332e-11 | 1.194409e-10 |
| 1 | 1.015645 | 1.054851 | 1.01 | 1.79 | 1.00 | 9.506742e-11 | 1.148898e-10 | 9.873724e-11 | 1.193248e-10 |
| 2 | 0.841661 | 0.882020 | 0.87 | 3.03 | 1.00 | 7.878202e-11 | 9.520872e-11 | 8.255968e-11 | 9.977405e-11 |
| 3 | **0.597411** | **0.627334** | 0.74 | 4.56 | 1.00 | 5.591942e-11 | 6.757908e-11 | 5.872038e-11 | 7.096406e-11 |

**The z = 3 number, exactly: `a0(3)/a0(0) = 0.5974105694` (A1) and `0.6273343457` (A2); the
record's CPL template gives 0.7370362342. Ratio 0.810558, i.e. 18.94 % low, -0.0912 dex.**
Absolute: `a0(3) = 5.5919421530e-11` (canonical) and `6.7579083613e-11` m/s^2 (alt) on A1;
`5.872038e-11` / `7.096406e-11` on A2. `w_DE(3) = -2.0479213552`. `rho_DE(3) =
2.1345841104e-27 kg/m3 = 0.2476556878 rho_crit,0 = 9.2003361390e-12 eV^4`,
`rho_DE(3)^(1/4) = 1.74161006e-03 eV`.

What the table says, stated exactly:

- **z = 1 and z = 2 are delivered.** Against the exact CPL curve (which C1 validates to 2.6e-4
  against the record's 3-dp targets) A1 is **+0.69 %** high at z = 1 and **-2.36 %** low at
  z = 2, i.e. +0.0030 / -0.0104 dex — 15 % and 52 % of the frozen 0.020 dex ceiling. A2 is +4.57 % / +2.33 % (0.0194 / 0.0100 dex); note A2's z = 1 value sits at
  97 % of the frozen 0.020 dex ceiling, i.e. it passes by 3 % of the threshold.
  (The printed `DQCD-record` column is against the record's 2-dp table 1.01/0.87/0.74:
  +0.0056 / -0.0283 / -0.1426 in R; the dex column and this bullet use the exact CPL curve.)
- **z = 3 is not delivered by the central fit.** -0.0912 dex (A1) is 1.82x the frozen 0.050 dex
  and 1.23x the record's own z_max = 3.5 design ceiling (0.074 dex). A2 is 1.40x and 0.95x
  respectively — **A2 would pass at the looser 0.074 dex ceiling and the word would read
  SUPPLIES on A2 alone.** The frozen rule takes the worse arm, so the word is PARTIAL; the
  parent is given both readings rather than one.
- **The decline is delivered** (S2c): 0.5974 is 1.674x below LambdaCDM's 1.000 and **7.46x below
  the rival rising branch evaluated on the same background** (H(3)/H_0 = 4.4559). The framework's
  distinctive direction survives on QCD-DE with room.
- **The bump is half the record's.** At z = 0.5 A1 gives +0.0126 dex against the record's
  +0.0251 dex (R = 1.029293 vs 1.059485). The record's registered two-bin design anchors at
  z = 0.45 precisely on that bump, so the QCD-DE bump is a different target: same sign, half size.

## 5. Consistency (Q3)

**(a) The record's own DESI DR2 rows — quoted, not rerun.** They are three, and all three are
20-80 kpc, z ~ 0 tests:

- **gamma(20-80 kpc) = -2.097 +- 0.147** (DESI DR2 Results III, Table 4: 13 radii, 10,036 RR
  Lyrae + BHB halo stars, 6D phase space). The framework kernel gives -2.100 (0.0 sigma); the
  paper's own NFW gives -2.002; the registered constant P-A is -2.000 +- 0.02 (G157's
  registration, "gamma = -2.00 +- 0.02 constant across 20-100 kpc, kill if steeper than -2.05 at
  r >= 3 r_M"); the kill does not fire (-0.42 sigma in the 20-40 kpc bin, -2.159 +- 0.257).
- **DW1:** one amplitude fits the 13-radius profile at 2.9 % / 2.7 % rms; the measured
  `M(<80 kpc) = 6.36 (+0.53/-0.48)e11 Msun`; `M200c = 1.19 (+0.14/-0.12)e12 Msun`; the framework's
  plateau is `5.26e11` (canonical) / `5.27e11` (alt) Msun at A = 1 (G239), i.e. 2.26x below the
  paper's NFW extrapolation — the registered tension, unchanged.

All three are local, z ~ 0 statements about the kernel, the baryon amplitude and the outer slope.
**None contains a redshift, so no dark-energy background can pass or fail them: the word for this
row is NOT EVALUATED (no z-evolution content), and QCD-DE neither earns nor loses anything on it.**
The cheap version was run (C5): a 3.5 % shift in a0(0) — larger than any word-arm supplies —
moves `gamma(30.63 kpc)` by 0.0028 through the record's own kernel `gamma(r) = -(2 + r_M/(2r))`,
1.93 % of the 0.147 measurement error. The rows cannot see the join either way.

**(b) Is the meV^4 scale supplied?** Yes, on both footings, and the statement needs splitting into
a tautology and a test:

- *Tautology (printed, no threshold):* any DE model that closes the universe supplies
  `rho_DE(0) = Omega_DE rho_crit,0`. At the paper's own `Omega_m` that is
  `rho_DE(0)^(1/4) = 2.253276e-03 eV` (A1) / `2.196797e-03 eV` (A2). Against the framework's
  required `rho_req^(1/4) = 2.240117e-03 eV` (canonical) / `2.462609e-03 eV` (alt), the closure
  supplies `a0(0)` to 1.0118 / 0.9617 of canonical and 0.8372 / 0.7958 of alt. Carries no QCD
  information.
- *The test (frozen S1):* the QCD scale itself, `Hbar = c_H 8 pi G Lambda_QCD^3/3` at
  `Lambda_QCD = 100 MeV`, is `26.35 km/s/Mpc` per 0.01 of `c_H` (C4 reproduces the paper's own
  Eq. 10: `c_H = 0.01 -> Hbar = 26.35, rho^(1/4) = 1.5397e-03 eV`; `c_H = 0.02 -> 52.70,
  2.1775e-03 eV`, both within 3 % of the paper's (26, 1.5e-3) and (53, 2.2e-3)). The framework's
  a0(0) therefore **fixes the QCD coefficient**: `c_H_req = 0.021167` (canonical) and `0.025580`
  (alt). The paper's stated range is `c_H ~ m_q/Lambda_QCD ~ 0.01-0.02`. So the join needs the
  QCD coefficient at its top edge (canonical, +5.8 %) or 28 % beyond it (alt) — inside the paper's
  stated O(1) freedom, and *not* a free parameter: **the framework converts the DE scale into a
  measured value of c_H.** That is the strongest positive result of this lane.
- Two honest limits on it. (i) **The alt footing cannot be supplied at any viable Omega_m**: its
  `rho_req` is `0.9900 rho_crit,0`, which forces `Omega_m = 0.0099` — excluded by every BAO/CMB
  measurement in either paper. At the paper's fitted `Omega_m` the alt's a0(0) comes out 16-20 %
  short (0.8372 / 0.7958). The frozen S1 passes it on the paper's coefficient freedom; the strict
  reading does not, and both are printed (`controls/controls.out`). (ii) The paper's own
  introduction quotes `Lambda_QCD ~ 170 MeV`, its model section 100 MeV. At 170 MeV the required
  coefficient drops to `c_H_req = 0.004308 / 0.005207`, below the paper's own 0.01 floor: **the
  join requires the 100 MeV reading.**
- The canonical footing's required `Omega_DE = 0.6778` (i.e. `Omega_m = 0.3221`) is the record's
  own DESI DR2 `Omega_m = 0.32` to 0.7 % — the record's a0(0) and the QCD-DE closure agree on the
  cosmic budget as well as on the density.

## 6. Falsifiers (Q4)

| pair | the observation that separates it | size of the separation | status of that observation |
|---|---|---|---|
| QCD-DE vs LambdaCDM, equation of state | `w(z)`: -1 identically vs -0.955 (z=0), -1.110 (z=1), -2.048 (z=3), crossing 0.63 | d w = 0.05-1.05 over 0 < z < 3, smooth and monotone after the crossing | DESI DR2 + SNe already report 2.8-4.2 sigma for w != -1 (the paper's own footing); Bayesian evidence is the disputed step, and this lane does not re-run it |
| QCD-DE vs LambdaCDM, expansion rate | `H(3)/H_0`: 4.4559 vs 4.5057 | **1.11 %** | not separable by BAO at z = 3 at current precision — the DE is subdominant there |
| QCD-DE vs LambdaCDM, dark-energy density | `rho_DE(3)/rho_DE(0)`: 0.3569 vs 1.0000 | **2.80x** | invisible in H(z) (previous row), visible only through w(z) or through **a0(z)** |
| framework's declining a0 on QCD vs on CPL | `a0(3)/a0(0)` = 0.5974 vs 0.7370 | **18.9 % = 0.0912 dex** | a z ~ 3 deep-MOND a0 measurement; the record's own registered design reaches 0.049 dex at z_max 2.5 and 0.074 dex at z_max 3.5 (90 objects at 0.20 dex scatter) -> 1.2 sigma for this separation |
| declining vs rival rising, SAME QCD background | 0.5974 vs `H(3)/H_0` = 4.4559 | **7.46x** | trivially separated by any z ~ 3 a0 measurement |
| phantom crossing vs a0(z) | the crossing is exactly the maximum of rho_DE(z), hence of a0(z) | +2.9 % bump at z = 0.5, then decline | a0(z) sees a **turnover**, not a kink: the crossing leaves no feature in a0(z) at all |

The last row is the one worth carrying. **The phantom crossing is a w(z) signature only.** Because
`a0 ~ sqrt(rho_DE)` is smooth and stationary at the crossing, an a0(z) survey can measure the bump
(`R(0.5) = 1.0293`, `R(1) = 1.0156`, both > 1) but can never see the crossing itself; conversely a
w(z) reconstruction sees the crossing and is nearly blind to the fact that rho_DE is only 36 % of
its present value at z = 3. The two observables measure different halves of the same model.

The "hostage" logic therefore gets a number: at z = 3 the DE density differs from LambdaCDM by
2.80x while H(z) differs by 1.11 %. **A background-only survey cannot decide this model; a0(z) can.**

## 7. Robustness inside the paper's own 68 % box (W3)

`R(3)` over `z_q in {0.54, 0.68, 0.99}` x `Delta z_q in {0.64, 0.82, 0.95}`:

- A1: range **[0.364785, 0.807294]**; the record's 0.7370 is inside; the central fit 0.597411 is
  the 5th of 9 values. Corners that pass the frozen z = 3 clause: (0.68, 0.95) -> 0.729699,
  0.0043 dex from the record; (0.54, 0.95) -> 0.698885, 0.0231 dex; (0.99, 0.82) -> 0.678320,
  0.0361 dex; (0.99, 0.95) -> 0.807294, 0.0395 dex.
- A2: range **[0.383193, 0.847336]**; record inside; (0.54, 0.95) -> 0.733739 is 0.0019 dex from
  the record.
- The most discrepant corner, (0.54, 0.64), gives 0.364785 (A1), 0.3055 dex low.

So the z = 3 miss of the central fit is **not a property of QCD-DE**: `z_q = 0.68, Delta z_q = 0.95`
(within 1 sigma of the paper's own width) delivers the record's z = 3 value to 0.0043 dex. What the
central fit shows is that the paper's best-fit switch is a little too sharp and a little too early
for a CPL-shaped a0(z) at z = 3 — a 1-sigma-level statement about the paper, not a failure of the
join.

## 8. Twins and controls (Q5)

Twins, each failing on content (each run exits 1, captures in `twins/`):

| twin | what it asserts | clauses it fails | witness line |
|---|---|---|---|
| T1 `dropbeta` | `beta(z) := 1` | S2a, S2b, **S2c**, S3b | R rises to 3.322811 by z = 3, a0(3) = 2.048289e-10 (canonical level), no w crossing: the model becomes the rival branch |
| T2 `wminus1` | `w_DE := -1` | S3b (and S2b) | w = -1.0000 at every z, 0 crossings: the paper's own crossing claim is destroyed |
| T3 `swapfoot` | score canonical with the alt level | **S4** | footing ratio broken; levels no longer their own |

Controls C1-C9: **ALL PASS** (`qcd_de_join.out`), and the independent checker **9/9 PASS**
(`controls/controls.out`), with separate code paths and separate constants (GeV^4 chain for
rho^(1/4), `G = 1/M_Pl^2`, 5-point finite differences for w, the a-form CPL curve). C3 caught a
real transcription error in my first Eq. (20) implementation (a missing factor 3 on rho_t, which
made w_B wrong by 273x at A4, z=3); the frozen criterion did its job before any number was
reported. C1 reproduces the record's table 1.01 / 0.86 / 0.74 (the record prints 0.87 at z = 2 —
a 0.01 printing difference, 0.004 dex, that moves no clause). C8 reproduces the record's rival
column 1.79 / 3.03 / 4.56 to 0.8 % / 0.2 % / 0.2 %.

## 9. Findings (each with its number)

- **F1 — the join is real on scale.** The framework's two a0(0) values fix the QCD coefficient at
  `c_H = 0.021167` (canonical) / `0.025580` (alt) against the paper's stated 0.01-0.02: the QCD
  vacuum energy lands on the observed DE density with an O(1) coefficient, and the framework makes
  that coefficient a measured number rather than a free one.
- **F2 — the join is partial on shape.** Delivered at z <= 2 (0.0030 / 0.0104 dex, A1), missed at
  z = 3 by 0.0912 dex (18.9 % in a0). PARTIAL, with the miss at z = 3 named.
- **F3 — the miss is inside the paper's 1 sigma.** (0.68, 0.95) gives 0.729699 (0.0043 dex).
- **F4 — the crossing is reproduced.** w(0) = -0.95473, w(3) = -2.04792, crossing 0.630542 (A1) /
  0.743323 (A2); the paper's z ~ 0.67 is recovered at `Omega_m = 0.3251`.
- **F5 — the crossing is invisible in a0(z).** It sits at the a0 maximum (+2.9 % at z = 0.5).
- **F6 — the alt footing is not supplyable at viable Omega_m.** It needs `Omega_DE = 0.9900`
  (`Omega_m = 0.0099`); at the paper's fit it is 16-20 % short.
- **F7 — the record's three DESI rows are blind to this join** (z ~ 0; a 3.5 % a0(0) shift moves
  gamma by 0.0028 against a 0.147 error).
- **F8 — the z >~ 1 shape is an ansatz, not a computation.** The paper's own Eq. (14) reads 0.5735
  (z=0) to 7.3798 (z=3); beta(z) is the declared stand-in for the suppression it cannot compute.
- **F9 — two internal tensions in the paper.** (i) `Lambda_QCD = 100` MeV (Eqs. 4, 10) vs 170 MeV
  (Introduction): the 170 MeV reading puts `c_H_req = 0.0043-0.0052`, below its own 0.01 floor.
  (ii) Its Eq. (10) band (1.5-2.2)e-3 eV and its late-time `Omega_m = 0.306` are mutually
  exclusive: A1's closure gives `rho_DE(0)^(1/4) = 2.253276e-03 eV`, 2.4 % above the band's top.
- **F10 — the form-B obstruction is the record's own.** AZT1 (`closure_2026_12_03`) proved that in
  form B's adopted action a0 and Lambda are constant coefficients. The `sqrt(rho_DE(z))` reading
  lives in the record's DESI-evolving reading, not in its action; this lane therefore joins QCD-DE
  to the *reading*, not to form B, and says so.

## 10. What this lane does not claim

- It does not claim QCD-DE is the framework's DE. It claims the background it computes is
  compatible with the framework's declining a0(z) at z <= 2 and 19 % low at z = 3 on the central
  fit.
- It does not re-fit the paper, re-run its MCMC, or recompute its Bayesian evidence. The paper's
  text available here ends mid-sentence in Sec. IV.1, so its fitted `Hbar`, its full-combination
  `Omega_m` and its `w(z)` figure values are NOT in the source (D2); the lane uses its quoted
  brackets as arms and says which arm carries the word.
- It does not touch any gate word, does not adopt the model, and does not move the record's
  1.01 / 0.87 / 0.74 table (which is a CPL-based prediction, verified by C1 to 2.6e-4).

## 11. Open steps, named

1. **A z ~ 3 a0 measurement that separates 0.597 from 0.737** (0.0912 dex). The record's registered
   design needs ~90 objects at 0.20 dex scatter to reach 0.074 dex at z_max 3.5, i.e. 1.2 sigma for
   this separation; a decisive (2 sigma) separation needs ~4x that sample or a smaller per-object
   scatter, with the baryon-mass systematic held below 0.045 dex (A0ZB5's own ceiling).
2. **The paper's fitted Hbar and full-combination Omega_m** (from the untruncated paper) — this
   single number decides whether the central fit is A1 (0.5974) or A2 (0.6273), i.e. whether the
   z = 3 miss is 1.8x or 1.4x the frozen ceiling.
3. **The alt footing's 16-20 % density deficit** — either the record re-reads the alt level, or the
   QCD coefficient must be 0.0256 (28 % above the paper's top).
4. **Whether the record wants the 0.050 dex or the 0.074 dex z = 3 ceiling** (D3): A2 passes the
   looser one and would give SUPPLIES on that arm alone.
5. **A QCD-DE perturbation sector is absent by construction** (the paper: "purely a background
   effect"). That is a virtue for a coefficient a0(z) and a dead end for anything that needs DE
   clustering — worth stating in any later use.

## 12. Files

`FROZEN_CRITERIA.md` (5f9dc38863), `qcd_de_join.py`, `qcd_de_join.out` (206 lines, exit 0),
`qcd_de_join_results.json`, `twins/twin_dropbeta.out|.json`, `twins/twin_wminus1.out|.json`,
`twins/twin_swapfoot.out|.json`, `controls/check_qcd.py`, `controls/controls.out`,
`DEPARTURES.md`, `SOURCES.md`, this report. Run order: criteria commit, then
`python3 -B qcd_de_join.py` (1.2 s), then the three `MUTATE=` runs, then the checker.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
