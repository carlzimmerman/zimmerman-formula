# WBM10, second program: what it found

Written blind to the first program. Information only; adopts nothing; no gate word moves. kappa = 1/2 and 5.41 are FITTED. Canonical and alt never pooled. Same pairs as WBM2 to WBM9, not new evidence.

**Word by the rules: KIND, FRAGILE.** Near alone, middle pairs alone and close pairs alone each give CANNOT TELL. Everything comes from the far pairs. The other way (a smoother trained on middle and close pairs only) does not back the size: it predicts about a seventh of the strong pairs' contrast (0.05 of 0.33 canonical, 0.03 of 0.24 alt), 2.8 to 3.5 errors too little.

Shares of the law's boost, minus the contrast, near and far together:

| | T strong | I others | middle | close | T - I | word |
|---|---|---|---|---|---|---|
| canonical first | 0.115 +- 0.047 | 0.058 +- 0.047 | 0.116 +- 0.070 | 0.003 +- 0.061 | 0.056 +- 0.068 | CANNOT TELL |
| canonical second | 0.268 +- 0.117 | 0.215 +- 0.102 | 0.170 +- 0.122 | 0.262 +- 0.169 | 0.052 +- 0.151 | KIND |
| canonical whole | 0.382 +- 0.124 | 0.284 +- 0.112 | 0.286 +- 0.139 | 0.264 +- 0.178 | 0.099 +- 0.160 | KIND |
| alt first | 0.089 +- 0.039 | 0.028 +- 0.035 | 0.060 +- 0.055 | -0.006 +- 0.045 | 0.061 +- 0.054 | CANNOT TELL |
| alt second | 0.165 +- 0.093 | 0.172 +- 0.078 | 0.109 +- 0.095 | 0.228 +- 0.130 | -0.007 +- 0.116 | KIND |
| alt whole | 0.254 +- 0.099 | 0.211 +- 0.085 | 0.169 +- 0.106 | 0.222 +- 0.137 | 0.043 +- 0.125 | KIND |

Joined reading, all errors in (counting only in brackets):

| | share | from Newton | from the law | word |
|---|---|---|---|---|
| canonical together | 0.55 +- 0.28 (0.23) | +2.0 | -1.6 | CANNOT TELL |
| canonical near / far | 0.26 +- 0.42 / 0.68 +- 0.30 | +0.6 / +2.4 | -1.8 / -1.1 | |
| alt together | 0.50 +- 0.24 (0.18) | +2.2 | -2.1 | CANNOT TELL |
| alt near / far | 0.25 +- 0.32 / 0.67 +- 0.26 | +0.8 / +2.6 | -2.4 / -1.3 | |

Checks on made-up skies: balancing, nothing planted, five planted kinds, joined reading: all passed (`checks2.out`). Choices: `WAYS.md`. All numbers: `read2.out`, `ways2_real.out`; looks made after the reading, without a vote: `after2.out`.

## What is weak in it

1. **Near and far disagree about the others.** I whole: near -0.13 +- 0.13, far +0.48 +- 0.15 (canonical); -0.12 +- 0.11 and +0.42 +- 0.12 (alt): 3.0 and 3.4 errors apart. The rules test middle against close, never near against far. A fault of our masses that hangs on kind of star should show in both zones.
2. **"Slow" is relative.** Against Newton's skies the far strong pairs as a whole are 5 per cent fast, and those like the weak ones sit at Newton. The other kinds are the fast ones. So the open question is why most far pairs run fast.
3. **The size is not settled.** Far, the dependence on kind is there: over 150 made-up target kinds strong and other pairs agree with a correlation of 0.84 (skies 0.0 +- 0.2), and 100 partners in place of 3 still give 0.42 +- 0.05 there on skies' scatter. But the other pairs move only about half as much as the strong ones (slope 0.53).
4. **The words are lenient.** I passes at 2.5 errors. KIND asks only that I lies within 2 errors of T, and T - I has an error of 0.16, so I at half or at nearly twice T would pass as well.
5. **T was chosen by its size.** The gap that started the lane is T. Joined with middle and close pairs only, the shares are 0.51 and 0.50.
6. **The skies were not run again.** Planted kinds were put on after the cut on fast pairs.
