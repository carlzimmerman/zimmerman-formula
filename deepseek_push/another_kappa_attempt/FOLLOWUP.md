# ANOTHER_KAPPA follow-up — P-G under the uniformity of a0, and the P-ME rival

> **Corrected 26 December 2026.** One classical draw of a0 per galaxy is **not** excluded by the scatter of the radial-acceleration relation (W1 falls). The 0.056 dex is what is left after each galaxy's
> star masses were fitted, and that fit hides a galaxy's own a0: a planted draw leaves 0.034 / 0.037 dex (canonical / alt). The measured kappa used here, 0.530146 +- 0.037425, is superseded;
> in force is 0.417 +- 0.095 canonical / 0.345 +- 0.078 alt (CFG493), 1/2 lying 0.80 / 1.63 errors **above** it. [K19](K19_DATA_SIDE.md) governs; the text below is left as written.

Lane `deepseek_push/another_kappa_attempt`, follow-up to `FROZEN_CRITERIA.md` (`4f0d5f963a`).
Charter `FROZEN_CRITERIA_FOLLOWUP.md` committed alone (`432edda782`) before this script.
Script `kappa4_pg_uniformity.py` 8/8 PASS (exit 0); MUTATE (`KAPPA4_MUTATE=1`) 5/8, W1 flips as
declared (exit 1). Information only; adopts nothing; changes no gate word; **kappa = 1/2, 5.41,
L\* FITTED**; footings never pooled.

## 0 · Answer first

- **The literal classical reading of P-G is excluded by the record's own RAR scatter.** If the
  3D Gaussian acceleration field were sampled once per galaxy (correlation length larger than a
  galaxy), a0 would have the chi_3 law: coefficient of variation CV = sqrt(3 pi/8 - 1) = 0.422016,
  log-scatter std(log10 |X|) = sqrt(pi^2/8 - 1)/ln 10 = **0.209949 dex**. In the deep-MOND regime
  g_obs = sqrt(a0 g_bar) gives half of that = **0.104975 dex**. The record's own per-galaxy-Upsilon
  SPARC grader (QX8/G10a, canonical) has a TOTAL rms of 0.056047 dex (exact field) / 0.054087 dex
  (algebraic): ratio **1.873 / 1.941** (variance ratio **3.51**). W1 as frozen:
  **`SINGLE-DRAW-EXCLUDED`** (threshold ratio >= 1.5).
- **Refinement, reported openly:** the deep-MOND 1/2 is the maximum sensitivity; averaging the
  record law's sensitivity s = d ln g / d ln a0 = 1/(y + 2) over the committed SPARC RAR export
  (3389 points) gives rms s = 0.361188 and a predicted scatter of **0.075831 dex** — ratio 1.353
  (variance ratio 1.831) to the total observed rms. This does not meet the frozen 1.5x criterion
  on its own, but it still exceeds the total observed rms; the frozen W1 word stands on the
  declared deep-MOND test, and the honest reading is: a classical single draw is excluded /
  strongly disfavoured even with the sample-averaged sensitivity.
- **What survives:** P-G as a *quantum/ensemble* statement (the rms defines the constant; the
  per-galaxy value is not a random draw). A classical field must average over independent cells:
  N_c >= **3.51** (deep-MOND max) / **1.83** (sample-averaged) to keep the total <= observed; for
  the a0 fluctuation to contribute <= 30 % of the observed rms, N_c >= **39.0 / 20.3**, i.e.
  ell_c/R_gal <= **0.295 / 0.366**. A field correlated on the de Sitter scale is dead.
- **Rival max-entropy-at-fixed-mean principle P-ME: not 1/2.** With the single thermal scale a_T
  fixed as the *mean magnitude* and maximum entropy at fixed mean magnitude, the radial law is
  3D exponential (Gamma shape 3): rms/mean = 2/sqrt(3) = 1.154701, and
  **kappa_ME = 2 sqrt(2)/(3 sqrt(pi)) = 0.531923041**. Exact: kappa_ME^2 = 8/(9 pi);
  kappa_ME = 1/2 would force pi = 32/9 (rational) — impossible. W2 = **`ME-NOT-HALF`**.
  Empirically z(kappa_ME) = **+0.047** vs z(1/2) = **-0.805** (combined 0.530146 +- 0.037425);
  |Delta z| = 0.853 — the data cannot separate them. So **the exact 1/2 is selected by the
  Gaussian (fixed-variance / canonical) premise, not by a_T alone**; a max-entropy-at-fixed-mean
  field would predict 0.5319 and falsify the framework's 1/2 once a0 reaches ~3 %.
- **Flux weighting / dimensions:** weighting the 3D Maxwellian by v^p maps chi_3 to chi_{3+p};
  kappa(3+p) equals 1/2 only at p = 0 (p=-1: 0.519798; p=1: 0.490070; p=2: 0.484123;
  p=3: 0.480169). W3 = **`ONLY-P0`**.
- **BTFR cross-check:** delta log10 v_f = (1/4) std(log10 a0) = 0.052487 dex versus G087's
  curve-median rms 0.1031 dex (ratio 0.509) and its RAR white-noise analogue 0.045-0.052 dex —
  consistent with the intrinsic floor, not decisive.

## 1 · Frozen-value rounding departures (recorded, no word changes)

The frozen charter printed three rounded numbers; exact values computed by the script:
- std(log10 |X|): charter 0.209938 -> exact **0.209949** dex (sqrt(pi^2/8 - 1)/ln 10);
- deep-MOND scatter: charter 0.104969 -> exact **0.104975** dex (half);
- kappa_ME: charter 0.531927 -> exact **0.531923** (2 sqrt(2)/(3 sqrt(pi))).
Neither the thresholds nor the words depend on the 5th-6th digit; the frozen file is left
unchanged (append-only discipline) and this note records the corrected values.

## 2 · Checks (script `kappa4_pg_uniformity.py`)

| check | result |
|---|---|
| K1 | chi_3 moments exact + quadrature (rel err <= 3.6e-16): E[R]=sqrt(8/pi)=1.595769122; E[R^2]=3; Var=3-8/pi=0.453520911; CV=sqrt(3 pi/8 - 1)=0.422015693; E[ln R]=1 - (gamma+ln 2)/2=0.364818577; Var(ln R)=pi^2/8 - 1=0.233700550 (polygamma(1,3/2)/4 - exact = 0 to 40 digits) |
| K2 | W1 `SINGLE-DRAW-EXCLUDED`: pred 0.104975 dex / obs 0.056047 dex = 1.8730 (algebraic 0.054087: 1.9408); variance ratio 3.508 |
| K2b | sample-averaged sensitivity over 3389 SPARC RAR points: rms s = 0.361188, pred 0.075831 dex, ratio 1.3530 (variance 1.831) — still above total observed rms, below the frozen 1.5 criterion |
| K3 | N_c = 3.51 (max) / 1.83 (sample); ell_c/R <= 0.658 / 0.817; <=30% contribution: N_c >= 39.0 / 20.3, ell_c/R <= 0.295 / 0.366 |
| K4 | BTFR 0.052487 dex vs G087 0.1031 dex (ratio 0.509), floor 0.045-0.052 dex |
| K5 | W2 `ME-NOT-HALF`: kappa_ME = 0.531923041; exact equality to 1/2 forces pi = 32/9; z_ME = +0.047, z(1/2) = -0.805, |Delta z| = 0.853 |
| K6 | W3 `ONLY-P0`: flux weighting p = -1..3 table; only p = 0 gives 1/2 exactly |
| K7 | inputs traceable: A0_PREFACTOR note holds 0.056047/0.054087; G087 output holds 0.1031; RAR export present (3389 rows); no fetch |

MUTATE (`KAPPA4_MUTATE=1`): observed total rms replaced by 0.20 dex — W1 flips to
`SINGLE-DRAW-ALLOWED`; K2, K2b and K3 fail as knock-ons of the flipped input; 5/8 PASS, exit 1,
as declared.

## 3 · Status and what this changes

- P-G remains **CONDITIONAL** (named statistical premise; not derived from the v3s action).
- Its **classical single-draw reading is excluded**; it survives only as an ensemble/quantum
  statement, or with ell_c/R_gal <= 0.30 (a0 fluctuation <= 30% of the observed rms).
- The exact 1/2 requires the **Gaussian (fixed-variance)** premise; the rival fixed-mean
  maximum-entropy principle P-ME gives **0.531923**, not 1/2, and is currently empirically
  indistinguishable (z +0.05 vs -0.81). A future ~3% a0 determination separates them.
- kappa = 1/2 remains **FITTED**; nothing adopted; no gate word changed.

## 4 · Lean certificate for the P-ME inequality

`AnotherKappaFollowup.lean` (installed as the separate lake library `AnotherKappaFollowup`,
defaultTargets unchanged; `lake build AnotherKappaFollowup` exit 0, `lake env lean` exit 0):

- `laplace_rival_sq`: (2 sqrt(2)/(3 sqrt(pi)))^2 = 8/(9 pi);
- `laplace_rival_not_half`: 2 sqrt(2)/(3 sqrt(pi)) != 1/2 (equality forces pi = 32/9, rational;
  uses `irrational_pi`).

Both theorems print axioms `{propext, Classical.choice, Quot.sound}`, no `sorryAx`. This certifies
the P-ME inequality only (scope: the script-level scatter test and P-ME's premise remain named
statistical statements, not derivations).

Files added: `FROZEN_CRITERIA_FOLLOWUP.md`, `kappa4_pg_uniformity.py`,
`kappa4_pg_uniformity.out`, `kappa4_pg_uniformity_MUTATE.out`, `kappa4_results.json`,
`kappa4_results_MUTATE.json`, `FOLLOWUP.md`, `AnotherKappaFollowup.lean`,
`AnotherKappaFollowup_axioms.out`, `AnotherKappaFollowup_build.out`.
