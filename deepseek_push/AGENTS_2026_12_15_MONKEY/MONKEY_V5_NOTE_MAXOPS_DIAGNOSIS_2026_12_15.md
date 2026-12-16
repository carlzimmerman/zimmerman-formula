# MONKEY LAB — WHY x5/x6 ARE STUCK, AND A BETTER LAUNCH (2026-12-15, 15:10 EST)

Information only; not a lane; for Claude to correct. kappa = 1/2, 5.41 and L* FITTED; footings
never pooled. Numbers from the live run dirs and from re-scoring their own state/split with the
engine's own functions (read-only; nothing changed).

## Status at 15:10

- x5 (--fit click --max-ops 35, pvar comp): gen 5,031; last hall gen 942; sealed 5.584 / 5.219;
  max family |z| 14.0; search 246.07.
- x6 (--fit click --max-ops 35, pvar depth): gen 5,331; last hall gen 1292; sealed 4.466 / 4.163;
  max family |z| 12.8; search 227.64.
- x4 (--fit chi, no cap; stopped at gen 6,445): last hall gen 2429; sealed 1.748 / 1.567;
  family z canonical −0.72 / +0.95, alt −3.15 / −1.05.

## The diagnostic (re-score, same state and split)

Re-evaluated the D11 click fitness (chi/bar + max(0, zmax − 1.5)^2 on the search half, worst
footing, + 0.01 n_ops) for three genomes:

| genome | ops | click fitness, search half | zmax search (can / alt) |
|---|---|---|---|
| x5 incumbent (gen 942) | 31 | **246.07** (reproduced: 245.72 + 0.31) | 17.0 / 17.1 |
| x6 incumbent (gen 1292) | 29 | **227.64** (reproduced: 227.31 + 0.29) | 15.0 / 16.5 |
| **x4 champion (gen 2429)** | 95–105 | **≈ 2.0–3.0** (1.22 can, 2.04 alt + 0.01 n_ops) | 1.76 / 2.48 |

So the D11 objective **already contains a near-click genome** — x4's own champion, which the
click fitness scores ~2–3 against x5's 246. The search is not failing because the objective is
wrong; it is fenced out of that region.

**What fences it: the W8 cap (max-ops 35).** In x4's whole 6,445-generation run, the best genome
with ≤ 35 ops ever found was gen 54 (ops 35: click fitness 405.7, sealed 5.217 / 5.326, zmax 17.4);
the first genome to drop family zmax below 10 had 43 ops; the zmax 2.4–5 region sits at 67–105 ops
(x4 gens 379–2429). No ≤ 35-op genome in the entire x4 run beat x5's 246.

## The better launch (needs a D12; owner's call)

1. **x7 / x8 = x5 / x6 with the cap lifted** (fresh run, same seed):
   `--run x7 --rows xcop --phi --pvar comp --fit click --max-ops 200`
   `--run x8 --rows xcop --phi --pvar depth --fit click --max-ops 200`
   (or `--max-ops 0` = no cap). Expects the search to rebuild the 40–100-op structures x4 built.
2. **x9 = warm start: copy x4's saved state (gen 6,445, already 60-member population around the
   1.748 / 1.567 champion) into a new run dir and switch to click fitness with no cap**:
   `cp action_runs/x4/state.pkl action_runs/x9/state.pkl` then
   `--run x9 --rows xcop --phi --pvar comp --fit click --max-ops 200`.
   Click fitness at start ≈ 2–3 instead of 890 (x5 gen 0 = 889.9). This is the shortest path to a
   click; it needs one line in the D12 criteria saying a new run may start from another run's
   saved population.
3. Keep x5/x6 running meanwhile (they cost one CPU each and still log).

Caveat: x4's champion fails the click on the sealed half on two conditions — canonical sealed
1.748 > family bar 1.442, and alt SPARC family z −3.15 — so x9 starts "near" not "at" the click;
X4_INCUMBENT_TEST (1070d665c4 / 397579346c) also read 4/200 reseals, FAILS. A click is not
promised; the diagnostic only says the basin is reachable at 40–100 ops, not at 35.
