# SKY1 DEPARTURES (written after the runs; criteria origin 77900c49de)

- **D1 (M1 check coding; post result).** The frozen definition (criteria section 4) says M1 counts as a mechanism iff
  some mode of delta Q decays for every real k (a damping toward Q = 1). Run 1 coded the stricter test "no root with
  Im omega < 0". Case ii (held clock in a uniform field) has a conjugate pair omega = +-i s k, a decaying root paired
  with an equally growing one, so the run-1 coding printed FAIL. Run 2 keeps that line (renamed
  `M1_*_as_coded_run1_no_root_below_axis`, still FAIL for case ii) and adds the frozen definition's test
  (`M1_*_no_attractor`: no damping of every mode), which passes. A conjugate pair is not an attractor; the word is
  unchanged. The pair itself comes from a **test-field** reading: the metric is held fixed, coefficients are frozen at
  x = 0 (WKB, k >> g), and the setting is 1+1 D. With gravity coupled, the record's H2 analysis (FBR1; H2N1-H2N5;
  DOF1 section 4) finds omega^2 > 0 with the screen on and omega^2 < 0 in its no-screen twin. SKY1 makes no health
  claim. Whether the held clock about a P0 != 0 galaxy background is stable once gravity is coupled is the record's
  open item (DOF1: "not computed here"), and SKY1 does not close it.
- **D2 (M3 check's expected form; post result).** Run 1 compared sympy's W''(p) with a0/(K (a0 - p)^2), a typo in
  the check. Sympy's result is a0^2/(K (a0 - p)^2), and run 1 printed it. Run 2 compares against a0^2/(...) and
  passes. Positivity was never in question. Run 1's output is kept as `sky1_derive_run1.out`.
- **D3 (K0 sign; before any graded number).** The first launch crashed in M1, before M2 to B3 printed. That launch's
  K0_rhoQ check used n.n T = +L_K + Q L_K'. QX17 K5's projection is -L_K + Q L_K', because g_mn n^m n^n = -1.
  Corrected; K0 passes.
- **D4 (method).** sympy's `series` cannot expand mixed derivatives of undefined functions. After the crash, M1 was
  rewritten on jet variables (derivatives as symbols, Taylor coefficients by d/d eps), and the Fourier matrix was built
  from the Hessian. The equations are the same.
- **D5 (Lean target).** No `[[lean_lib]] SKY1` block was added to the shared `lakefile.toml`, which other lanes are
  editing. `SKY1.lean` and its twin were checked with `lake env lean <file>` (Mathlib import). The axiom audit
  appends `#print axioms` for the 11 theorems to a temporary copy, elaborated the same way and then removed.
- **D6 (M2 potential).** Q = 1/N on the held branch used the Newtonian potential. On the law branch |Phi| is larger,
  so every term only grows. gamma_L F(Pi) >= 0 was left out of Delta E; it would add a positive term. Neither
  changes a sign.
