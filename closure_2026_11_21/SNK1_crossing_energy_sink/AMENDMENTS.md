# SNK1 amendments (FROZEN_CRITERIA.md sha256 afd81b7822e8430abdee2a172a7fb2fa6ee30ed3710433b9ef108b4ea8b19ced)

## A1 (written 2026-11-23T03:35:56Z, before any graded number; only KA0's bitwise comparison of positions and n_peri was seen)

Reason: the first sink run took 566 s of wall against CLA4's 158 s for the same run, step for step (KA0: positions and
n_peri bitwise identical to CLA4's R2 s0 at both outputs). Three other lanes' CPU jobs (closure_2026_11_22 FRW1, PRF1,
PMX1; not this lane's, left untouched) hold every core, and this lane's nice 19 job, which copies positions to the CPU
each step, is starved. The GPU work per run is unchanged.
- (a) Budget: the no-start limit becomes 16,000 s of summed wall (about the 7,800 s of the frozen plan times the
  observed slowdown, capped); the GPU-equivalent spend is still about 2 h, and the tally reports both.
- (b) Order (lead's rule: extra eps drop before 9.0 or 10.45): eps 0.5 at every mass first, then the checks, then eps
  0.25, then eps_mid: 1 KA0 (done); 2 9.4 s0, 8, 19 eps 0.5; 3 9.0 s1, 3, 6 control and eps 0.5; 4 10.45 control and eps
  0.5; 5 E3 9.4 s0 eps 0.5; 6 MU-S and MU-D runs; 7 eps 0.25 at 9.4 s0, 8, 19, 9.0 s1, 3, 6, 10.45; 8 eps_mid (unchanged
  rule, all seven runs); 9 E3 at eps 0.25, then eps_mid.
- (c) An eps is graded only if its runs are complete at all three masses (9.4 x3, 9.0 x3, 10.45); an incomplete eps is
  reported, not graded, and does not enter the lane word. eps_mid is chosen only if both 9.4 eps 0.25 / 0.5 sets exist.
- (d) The run in progress at the change (9.4 s0 eps 0.5) is stopped by SIGTERM and resumed from its checkpoint
  (CLA4's mechanism); a resumed run is not bitwise equal to an unbroken one (disclosed).
No threshold, rule or word changes.
