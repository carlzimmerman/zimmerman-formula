# ANOTHER_KAPPA follow-up — P-G under the uniformity of a0 (frozen before the script)

Lane `deepseek_push/another_kappa_attempt`, follow-up to `FROZEN_CRITERIA.md` (`4f0d5f963a`).
Information only; adopts nothing; changes no gate word; **kappa = 1/2, 5.41, L\* FITTED**;
footings never pooled.

## What this follow-up asks

The main lane introduced P-G as a **CONDITIONAL** principle: the vacuum acceleration field is an
isotropic 3D Gaussian with mean magnitude a_T = k_B T_dS c / hbar and rms a0. Two questions a
believable version of P-G must face:

### 1 · The uniformity test (classical single draw)

If P-G were a *classical* random field sampled once per galaxy (correlation length larger than a
galaxy), each galaxy's effective a0 would be a draw from the chi_3 law of |X| for
X ~ N(0, sigma^2 I_3). Declared exact consequences to test:
- mean/rms = mean/|X|_rms = sqrt(8/(3 pi)) = 0.921318;
- coefficient of variation CV = std/mean = sqrt(3 pi/8 - 1) = 0.422014;
- log-scatter std(log10 |X|) = sqrt(Var(ln R))/ln 10 with Var(ln R) = psi_1(3/2)/4 = pi^2/8 - 1
  (psi_1 trigamma), i.e. 0.209938 dex;
- deep-MOND RAR: g_obs = sqrt(a0 g_bar) gives delta log10 g_obs = (1/2) delta log10 a0, so a
  single draw alone gives **0.104969 dex** RAR scatter.

Test: against the record's own per-galaxy-Upsilon SPARC grader rms (QX8/G10a: 0.054087 algebraic /
0.056047 exact-field dex, a TOTAL rms and therefore an upper bound on the intrinsic scatter).
Word **W1**:
- `SINGLE-DRAW-EXCLUDED` if predicted scatter >= 1.5 x observed total rms (variance >= 2.25x);
- `SINGLE-DRAW-ALLOWED` otherwise.
Declared expectation: `SINGLE-DRAW-EXCLUDED`.
Then report the minimum number of independent correlation cells per galaxy
N_c = (pred/obs)^2 (observed rms attributed entirely to a0 fluctuations — conservative), and the
bound ell_c/R_gal <= N_c^{-1/3}. A quantum/ensemble P-G is unaffected; a classical field whose
correlation length is the de Sitter scale is dead.

Cross-check (reported, no word): BTFR v_f^4 = G M_b a0 gives delta log10 v_f =
(1/4) delta log10 a0 = 0.052485 dex, against G087's curve-median rms 0.1031 dex (n = 171,
M/L 0.5/0.7) and its RAR white-noise analogue 0.045-0.052 dex; systematics dominate, so this is
consistent with the intrinsic floor, not decisive.

### 2 · Rival max-entropy principle P-ME (is 1/2 automatic from a_T?)

Keep the single thermal scale a_T as the fixed **mean magnitude** of the field, but take the
maximum-entropy distribution at fixed mean magnitude instead of fixed variance. The radial law is
then the 3D exponential (Laplace) p(r) ~ r^2 exp(-lambda r), a Gamma(shape 3) radial law, with
rms/mean = 2/sqrt(3). Its prediction is
  kappa_ME = (2/sqrt(3)) kappa_PT = sqrt(8 pi/3)/(pi sqrt(3)) = 0.531927...
Exact test: kappa_ME != 1/2 (equality would force pi = 32/9, rational). Empirical z against the
record's combined kappa = 0.530146 +- 0.037425 (k05's two measurements, recomputed in the main
script). Declared expectation: `ME-NOT-HALF`, |Delta z| < 1 (data cannot separate it from 1/2).
Consequence to state: the exact 1/2 is selected by the Gaussian (fixed-variance / canonical)
premise, not by a_T alone; a fixed-mean maximum-entropy field would predict 0.5319 and falsify
the framework's 1/2 once a0 reaches ~3% precision.

### 3 · Flux-weighting equivalence

Weighting the 3D Maxwellian by v^p maps the radial law to the radius of a (3+p)-dimensional
Gaussian; rms/mean = R_{3+p}, so kappa = kappa_{3+p}. Test p in {-1, 0, 1, 2, 3}: only p = 0
equals 1/2 exactly. Word **W3**: `ONLY-P0` / `OTHER-P-HIT`. Declared expectation: `ONLY-P0`.

## Words (pre-registered)

- **W1** `SINGLE-DRAW-EXCLUDED` (expected) / `SINGLE-DRAW-ALLOWED`.
- **W2** `ME-NOT-HALF` (expected) / `ME-IS-HALF`.
- **W3** `ONLY-P0` (expected) / `OTHER-P-HIT`.
- Overall: `P-G CONDITIONAL; CLASSICAL SINGLE-DRAW EXCLUDED; 1/2 SELECTED BY GAUSSIANITY
  (P-ME gives 0.531927); kappa = 1/2 still FITTED`.

## Checks the follow-up script (`kappa4_pg_uniformity.py`) must print

- **K1** chi_3 moments exact (mean sqrt(8/pi), E[R^2] = 3, CV = sqrt(3 pi/8 - 1), E[ln R],
  Var(ln R) = pi^2/8 - 1) and by quadrature (epsabs=0) to 1e-10 relative.
- **K2** single-draw RAR scatter vs the record's grader rms (both 0.056047 and 0.054087 dex):
  ratio, variance ratio, W1 word, declared expectation printed separately.
- **K3** N_c = (pred/obs)^2, ell_c/R_gal bound; statement that it does not apply to a quantum /
  ensemble reading.
- **K4** BTFR cross-check 0.052485 dex vs G087 0.1031 dex and floor 0.045-0.052 dex.
- **K5** P-ME exact kappa_ME, exact inequality vs 1/2 with the pi = 32/9 contradiction, empirical z;
  W2 word.
- **K6** flux weighting p = -1..3 table, exact 1/2 test; W3 word.
- **K7** record census: grep the RAR grader numbers (0.054087/0.056047) and G087 rms 0.1031 in
  their committed files so the inputs are traceable.

Honest scope unchanged: P-G is a named statistical premise, not derived from the v3s action; this
follow-up adds a second falsifier and rules out the literal classical-field reading.
