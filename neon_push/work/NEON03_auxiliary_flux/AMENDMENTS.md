# NEON03 amendments

## A1, before any number (written 2026-11-29 after CRITERIA.md was hashed, before any script of this lane had run)

**What was wrong.** CRITERIA.md section 4, check KA-B3, prints the contracted Gauss relation as
R^(3) = h h Riem + K^2 - K_ab K^ab. The sign of the K terms is wrong. The contracted Gauss equation for a spacelike
slice with unit timelike normal is

    R^(3) = h^ac h^bd R_abcd - K^2 + K_ab K^ab,

equivalently R^(3) + K^2 - K_ab K^ab = 2 G_ab n^a n^b (the Hamiltonian constraint). Check: de Sitter in flat slicing has
h h Riem = 6 H^2, K_ab = H h_ab, K^2 - K_ab K^ab = 6 H^2 and R^(3) = 0, which only the corrected sign satisfies. The
error was found while writing the code, before any number of this lane existed.

**What A1 does.** The script evaluates KA-B3 both ways and prints both: as printed (expected to FAIL, since the printed
relation is false) and with the corrected sign. The lane word is reported twice: by CRITERIA.md read literally (where a
failed KA-B3 forces NO VERDICT) and under A1 (KA-B3 with the corrected sign). KA-B3 is a check of the code's Riemann
tensor only; R^(3) enters one term (I6), which is outside the c_T = c reading anyway. No other line changes.

**Status.** Pre-data. It is not POST HOC in the record's sense (no number had been seen), but it changes a hashed line,
so it is disclosed here and kept apart. (The hash of AMENDMENTS.md in CRITERIA_SHA256.txt is of this file as it stood
with A1 alone; A2 and A3 below were appended later.)

**Outcome.** KA-B3 as printed: FAIL (largest residual 1.76). KA-B3 under A1: PASS (residual exactly 0). So the lane
word read literally is NO VERDICT, and under A1 it is FLUX FOUND. Every other check passed as frozen.

## A2, POST HOC (written after the main run had been read): a numerical check of the EXIT reading

The frozen criteria decide EXIT ZERO / EXIT NONZERO from the closed form S_k = D^b Pi_bk, which KA5 verified. After
the main run, a flag `--exitcheck` was added to `neon03.py` that reruns Part C for K1-K8, C1, C2 on falling-region
configurations: P = 0 (all jets), lapse N = N(t) only (so A = 0), shift and time dependence on. The flag does not touch
the default path: a rerun of the main command after the edit reproduces `neon03.out` line for line (timing lines aside).
Result (`neon03_A2_exit.out`): K1-K8 and C2 give |S_r| = 0 (at most 1.5e-51 of the scale); C1 (K^2) gives
|S_r|/M = 0.13-3.0. This agrees with the frozen analytic reading and changes no word.

## A3, POST HOC (written after the main run had been read): the K-terms' stress in a decelerating skin

KA-T shows that on a static face a K-coupled term exerts no stress (its T-even components are proportional to K, and
K = 0 where the clock stands). On a moving front the clock stops across the skin, from the stream speed v_k to rest over
a length delta, so |K_rr| ~ v_k / (c delta) there and the term does exert a stress, of order |Pi^rr| |K_rr|.
`neon03_A3_skin_posthoc.py` evaluates this at the coefficient l_need of Part D, with P at its law-face value (an upper
estimate for that factor, since P falls to 0 across the skin) and delta = 0.11 pc (ACT2's skin, as quoted in OUT1's
RESULT.md; a K-term would itself change the skin). Ratio to the edge tension W(R_k) (`neon03_A3.out`):
K1 0.84-31 / 1.0-38; K2, K3, K4, K6 0.023-1.7 / 0.026-1.9; K5 54-1200 / 72-1500 (canonical / alt). Graded against
nothing. It says only that a K-coupling strong enough to matter for the energy line is not negligible in a moving skin.
That is the momentum line (the edge tension), not an outlet, and it needs a solved moving skin with the term in place.
