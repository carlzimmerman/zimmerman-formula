# HSX2 RESULT: is there a stabiliser for model A other than a constant -lambda K^2?

**Lane word: CONDITIONAL.** The best candidate is S-b3: a scale-dependent K term, lambda(k) ~ (D^n K)^2, with the cold dark
energy as a separate dust field. At linear order it is healthy on every frozen background. But it keeps all four of SHO30's
failed rows (G10, G11, G13, G14) on both footings, so it is no better than the constant lambda.

**What was closed (NO-GO):**
- Every stabiliser at lambda = beta = 0 (class S-a, below).
- A beta K_ij K^ij term.

**One opening, NOT EVALUABLE:** S-b1. This is a near-step (D^n K)^2 term with the clock-borne charge, form B's own carrier.
- In this model it passes B2 and FRW.
- Its moving-body response could not be computed here.

Standing terms:
- Information only. No gate word moves, nothing is adopted.
- kappa = 1/2, 5.41 and L* are FITTED; model A's lengths are FITTED. A stabiliser's own length and power are new FITTED or
  CHOSEN numbers.
- Footings are never pooled (canonical / alt).
- No particle is used.

Commits: CANDIDATES 5860b982c4 (committed alone, before any number); lane commit, see git log. Departures: `DEPARTURES.md`
(D1: the S-b1 expectation was wrong).

## 1. The working model (`hsx2.py` section 1, sympy, 8 checks)

Per mode: L = A z'^2 + (a/2) pi'^2 + 2 K2 pi' z + K2 z^2 - (b/2) pi^2, with A = (2 + 3 lam)/lam.

Where the pieces come from:
- the reduced action is SHO30's;
- the law plus the mixing reduce to a = alpha_F K2, with alpha_F = 2wF^2/(1 + wF^2);
- b = -|Pi| K2 is the clock's charge tilt (SFR1);
- a clock-borne K(Q) charge adds 2 mu_K^2 to a.

The dispersion is a A W^2 + (a K2 - b A - 2 K2^2) W - b K2 = 0. It reproduces three known results:
- SFR1's unbounded pencil at lam = 0;
- SHO25's speed;
- SHO30's clock-borne instability.

Two exact facts follow.
1. **Constant lambda, filter fully on.** The short-wave root is |Pi| K2 lam / (2 K2 lam - |Pi|(2 + 3 lam)). Once lam K2 exceeds
   about |Pi|, this root is stable. Below that threshold, the other root runs away.
2. **At lam = beta = 0.** The static response is G_eff/G = 2/(2 - alpha(k)) = 1 + W(k), and the squared rate is
   |Pi|(1 + W(k))/(2 W(k)). Wherever the screen switches the law off (W -> 0), the rate goes up, whatever term was added to a.

Which terms can reach the tilt sector (sympy, slices t + pi in a weak-field metric):
- The lapse and the acceleration carry the clock only through pi'.
- The tilt pi^2 k^4 enters only through K.
- The lapse's second order holds |grad pi|^2. That reaches b only as a background charge (a source density).

So at lam = beta = 0, no foliation-invariant term without K adds a positive k^4 to b.

## 2. Candidates

Rates are in units of the unfiltered class rate (SFR1's B2 charges). Ordinary clumping at the Sun's band e-folds in 13 Myr.

| id | stabiliser, carrier | word | class / condition | deciding number, canonical / alt |
|---|---|---|---|---|
| C0 | constant lam, clock-borne (control) | UNSTABLE, as required | | rate 2.2e9 H0 at k = mu_K (lam 1e-6) |
| C1 | none (control, SFR1) | UNSTABLE, as required | | rate 85 x class at k l = 3, 7e21 at 10 |
| C2 | constant lam, separate dust (reference) | bounded | | needs lam >= 3.7e-15 / 4.1e-15 (Sun), 4.5e-15 / 3.2e-15 (binaries) |
| S-a | lam = beta = 0: sigma l^2 (D_i A^i)^2, any a(k), filter on A, filter floor, polynomial filter plus a-type term | **NO-GO** | every addition to the acceleration sector at lam = beta = 0 (identity above; premise: G9's alpha1 = -4 alpha) | G9 caps alpha at 2.5e-5 at Solar-System k, so B2 grows at >= 137-146 / 145-154 x class (e-fold 7-8 kyr) |
| S-a1 | sigma (D_i A^i)^2 itself | **NO-GO** | as S-a | sigma > 0 puts a pole in the static response (alpha = 2); sigma < 0 is a ghost |
| S-a3 | filter floor f_inf | **NO-GO** | as S-a | Saturn needs f_inf^2 <= 7.4e-5 / 6.1e-5, so B2 runs at 102 / 110 x class |
| S-a2 | beta K_ij K^ij ("gradient term on the charge") | **NO-GO** | G4 (c_T^2 = 1/(1 - beta)) | G4 allows beta <= 1.4e-15; B2 needs 3.7e-15 / 3.2e-15. Moving bodies need a wave speed that beta of 1e-15 cannot give (lam-equivalent >= 9.2e-4) |
| S-c1 | filter on the charge too | carried: **CHANGES THE LAW** (SFR1 A2); at lam = 0 it falls inside S-a | | |
| S-c2 | polynomial filter plus a high-order stabiliser | with lam: as C2 (the shape does not matter); with lam = 0: inside S-a | | |
| S-b1 | lam(k) = lam_g (k l)^(2n), clock-borne | **NOT EVALUABLE** | missing: the moving-body response and static limit of a clock-borne carrier (the frozen model cannot reproduce form B's static limit with K(Q); the record has no moving-body solution of form B) | at form B's mu_K, B2 needs lam only from k l = 65-70 (about 1/(100 AU)); FRW limits lam only up to k l = 33-35 (= mu_K l). A function of k exists pointwise; a power law needs n >= 5.9-6.8 (strict class line) or 2.1-2.3 (3 x class). At the floor mu_K 8.89e6/Mpc: n >= 3.8-4.0 / 2.1-2.2 |
| S-b2 | as S-b1, lam keyed off on the web | **NOT EVALUABLE** | same as S-b1 | B2 best 0.49-0.54 x class |
| S-b3 | lam(k), separate dust (SHO30's S1) | **CONDITIONAL** | one premise: the cold dark energy is a separate dust field | healthy for n = 2, lam_g 8.1e-3 at 10/Mpc; fails G10, G11, G13, G14 |

## 3. S-b3 in detail (the lane's word)

The new sympy reduction adds (D_i K)^2 to SHO30's action and eliminates the lapse and shift.
- At ls = 0 it has SHO30's field equations exactly (residual [0, 0]).
- Run through the new code with constant lambda, it gives SHO30's growth numbers: 1.000 with the law off, 1.35 at lambda 1e-4.

| line | result |
|---|---|
| H1 ghost | none: A = (2 + 3 lam(k))/lam(k) > 0 and a > 0 |
| H2, uniform field and B2 (both fields, both footings, k l from 1 to 100) | largest rate 0.000 x class (lam(1/l) ~ 6e23) |
| H2, FRW (W 0.1, 1, 10; k 300 and 3000 H0) | growth power never above ordinary growth with G(1 + W) (largest ratio 0.999) |
| moving bodies | the Sun needs 4.3e-5 and has 1.5e35; at 600 km/s / 0.01 a0 it needs 9.2e-4 and has 8.1e-3; at 3000 km/s / 0.1 a0 it needs 8.1e-3 and has 8.1e-3 (at the line, by choice) |
| G4 | c_T = c (only the trace K enters) |
| static limit | unchanged, since (D^n K)^2 vanishes for a clock at rest; model A's rows are carried: G1 1.69e-27 / 1.78e-27, G2 in band, G3 0.902 / 0.988, G6 consistent, G10a SPARC part 0.0567 / 0.0563 |
| background | lam(k = 0) = 0, so the cosmic G is unchanged and the element-formation limit is gone |

**Breaking our own pass.** lam(k) falls as k^4 toward larger radii. The 600 km/s line is lost for the pull beyond 172 kpc.
Holding it out to 1 Mpc needs lam_g >= 9.2. Health sets no upper limit, but a larger lam_g only raises the web growth.

**Rows, both footings:**
- **The double count stays** (carried from SHO30 / DCS1; it does not depend on lambda): G10a 0.105 / 0.120 (line 0.066),
  G11a 1832 / 2515 (line 73.7), G13 Z -19.9 / -22.4. All FAIL.
- **G14 fails for every n tried.** The term is in physical k, so at fixed comoving k lambda grows as (1+z)^(2n). The clock
  relaxes early, and the law switches on in the web before z = 2. Growth at z = 2 against standard:

| n | k = 0.05/Mpc | k = 0.2/Mpc |
|---|---|---|
| 1 | 1.61 / 1.68 | 4.27 / 4.80 |
| 2 | 1.31 / 1.35 | 2.86 / 3.14 |
| 3 | 1.26 / 1.30 | 2.34 / 2.55 |

The line is 1.02. The constant lambda (SHO30) gives 4.4-6.5.

**Fitted count:** SHO30's six, with lambda replaced by lam_g, n and k_g. That is one more than SHO30.

## 4. The opening: S-b1 with form B's own carrier

This is a finding against the CANDIDATES expectation (D1). Form B's K(Q) mass already caps the B2 rate below k ~ mu_K,
because the lapse mass enters a. So the clock needs lambda only at scales below about 100 AU. There the web's clock mode is
stable, since model A filters the web at 30 pc.

A steep high-pass term therefore heals B2 without touching FRW: K(-l_s^2 Delta)^n K with n of about 6-7, or about 2 if
3 x class is allowed.

On every scale above about 200 AU lambda is then zero. So the following stay form B's:
- the linear web (FMC2's geodesic clock);
- galaxy dynamics;
- the static limit (model A's).

Exactly what is missing:
1. The moving-body line for a clock-borne carrier at lambda = 0. In this frozen model, any lambda = 0 theory gives
   G_eff -> 0 for a moving source, form B included, so that model cannot decide it. The record has no moving-body solution
   of form B (SFR1 A5).
2. Strong coupling and non-linear health of a sixth-order term.
3. An extra length l_s and power n, both CHOSEN or FITTED.

This is a pointer, not a result.

## 5. Not computed

- CMB peaks.
- G11b, G12, G15, G16.
- G1, G2, G6 for S-a, whose health already fails.
- Non-linear stability.
- Strong coupling.
- S-b3's growth for n > 3 and for shapes that are not power laws.
- The literature check (Langlois-Mancarella-Noui-Vernizzi 2019; Takahashi-Kobayashi 2017), read from a search summary only:
  mimetic / projectable dust with higher-derivative terms carries a gradient instability or a ghost. That agrees with C0 and
  S-a, and no number rests on it.

## 6. Lean and runs

- `HSX2.lean`: exit 0, 13 theorems, no sorry, axioms propext / Classical.choice / Quot.sound.
- `HSX2_MUTATE.lean`: exit 1; all 13 altered statements fail.
- `hsx2.py`: 0 FAIL, exit 0, about 4 min.
- `MUTATE=1` (S-b3's stabiliser dropped): the word changes to NOT HEALTHY (B2 unbounded, moving bodies fail), exit 1.

## Files

| file | what it holds |
|---|---|
| `CANDIDATES.md`, `DEPARTURES.md` | the candidates (before any number) and the departures |
| `hsx2.py` | the script |
| `hsx2.out`, `hsx2.json` | the run's output |
| `hsx2_MUTATE.out`, `hsx2_MUTATE.json` | the MUTATE run |
| `HSX2.lean`, `compile.txt` | Lean, exit 0 |
| `HSX2_MUTATE.lean`, `compile_MUTATE.txt` | Lean twin, exit 1 |
