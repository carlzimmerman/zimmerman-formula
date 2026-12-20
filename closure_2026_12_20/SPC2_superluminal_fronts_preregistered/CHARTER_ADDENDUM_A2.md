# SPC2 — charter addendum A2 (committed alone, before the graded run)

Append-only. One repair to A1 sec. 3 (F2's convergence rule), found by a scratch smoke test of three points. No graded
check, threshold, word or mutation target changes. Information only; frozen v3s κ = 1/2 FITTED.

## What the smoke test showed

Three points were run through `spc2_fronts.py` as committed in the next commit, with the A1 rule:

| Point | F1 (P1) | F2 under the A1 rule | Detail |
|---|---|---|---|
| canonical, y = 0, θ = 0, η/γ_L = 0.99 | passes | not converged | |
| alt, y = 1e8, θ = π/4, η/γ_L = 0.99 | passes | converged | F1/F2 agree to 1e-32 |
| canonical, y = 1e8, θ = π/2, η/γ_L = 0.1 | passes | not converged | |

**Why two points fail the A1 rule.** The tensor modes' successive relative changes sit at the round-off floor of C5's
dps 120: from 1e-88 to 2.5e-58, rising and falling by small factors as k grows. Every non-tensor change falls by about
1e6 per step, down to 1e-39 or less. The A1 rule asks that changes be non-increasing over the last three steps, so it
fails on round-off alone.

No F1/F2 comparison at the two unconverged points was looked at.

## Repair

In the non-increasing condition, a relative change ≤ 1e-30 counts as zero. That is:
- two successive changes both ≤ 1e-30 satisfy it;
- a change ≤ 1e-30 following a larger one satisfies it.

The last-change bound ≤ 1e-12 is unchanged. 1e-30 lies 18 dex below that bound and more than 20 dex above the round-off
floor seen.

The smoke test outputs are not kept. The graded run is the whole run of `spc2_fronts.py` after this commit.
