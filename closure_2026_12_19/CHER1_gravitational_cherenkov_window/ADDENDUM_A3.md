# CHER1 — ADDENDUM A3 (after a crashed first run; before the graded re-run)

**What happened.** The first graded run (script `79194222f6`) never reached the grid. On macOS, multiprocessing starts
workers by re-importing the script; the script had no `if __name__ == "__main__"` guard, so every worker re-ran the
whole script and the run spawned repeatedly until stopped. No grid point, D_loss or verdict was produced. Its log
(deleted, 18 MB of repeated headers) had printed only the two pre-grid checks:
C1 PASS (L33 control 1.0675e22 m, rel dev 4.3e-4; Moore–Nelson (4.1) recomputed 1.88e-15; reference v²sin⁴θ law to
1.5e-120) and the C2 tensor comparison (theory 2.8125e-7 ×2 vs GR block 2.8125e-7 ×2).

**Changes (no threshold, grid or verdict word moves).**
1. The run is wrapped in `main()` behind a main-module guard.
2. A sibling lane (LVUV1, `f1b2b1685e`) found C5's `modes()` raising mpmath `NoConvergence` at zero field and
   kL★ = 1e12, where roots are exactly repeated. CHER1's grid includes that point (y = 0). On `NoConvergence` only,
   the solve is retried at k × (1 + 1e-6); the strength is smooth in k, and the point keeps its grid label.
Frozen v3s κ = 1/2 FITTED; footings never pooled.
