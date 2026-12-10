# EGA1 departures from FROZEN_CRITERIA.md (origin of the criteria: local 9c0688086a)

- **D1 — a0 per footing in the law runs (found and fixed before any V or VA cluster number was read).** The first
  launch of `ega1_g13a.py` and `ega1_g11a.py` set a0 = c H0 / 5.79 from the harness's H0 (G13a: H0 = 100 h of the h
  cell; G11a: the KRR1 harness's H0), the same on both footings. The record's a0 differs per footing (9.3603e-11
  canonical, 1.1312e-10 alt; `law2_core.A0`). Both scripts now take the record's a0 per footing; EG keeps RVL1's
  convention (K1). Numbers seen from the first launch, kept in `first_run_h_cell_a0/`: BLAW G-OUT-M3 Z +4.00 / +3.44
  (canonical, f* 0.034, h0672 / h0686) and +3.87 / +3.31 (f* 0.0615); BLAWPT G11a CENTRAL chi2 133.0 on both footings.
  No V or VA cluster job had finished.
- **D2 — G10b and G10d NOT RE-GRADED.** Their harnesses (QX11 tilt, QX18 ellipticals) were not adapted. The G10 word is
  set by G10c (FAILS for every member), and G10a now FAILS for V and VA as well, so neither row could move the word.
- **D3 — VA on SPARC.** The frozen choice phi'(X) = k sqrt(a0 X) is not suppressed at high acceleration: the pieces
  -u phi''(u) and -(r/2) d phi'/dr cancel only for a point mass in vacuum. Inside galaxies VA gives g <= 0 at 11.4 % /
  11.7 % of SPARC's points (Upsilon 0.5; `ega1_va_sign.out`), where the baryon density falls steeply. A beside run with
  X floored at 0.1 g_N and dlnX/dlnr clipped to [-6, 4] does not help (rms 62.3 / 62.5). No further regulator was
  tried: it would be a second new function.
- **D4 — VA's G1, G3, G6 NOT GRADED.** VA's uncancelled piece is (k/2) sqrt(a0 g_N): 1.1e-6 m/s^2 (1.8e-4 of g_N) at
  1 AU, 1.1e-7 m/s^2 (1.7e-3 of g_N) at 9.6 AU. It cancels exactly only in spherical vacuum; the non-spherical (planets,
  Galactic field) residual needs a 3D solve that was not run. Any residual of order one would fail the ephemerides.
- **D5 — two readings of V on the card.** (i) V as a rule on form B's carrier, inheriting its metric rows the way rules 5
  and 6 do; (ii) V strictly as a law with no action, as RVL1 graded EG (G3's gamma, G4, G5, G9, G11 NOT PREDICTED). G8
  FAILS for V in both: the reciprocity test finds no action with metric-coupled matter. G12 is NOT GRADED for V and VA
  (spherical estimate: v_c +6 % at 8 kpc for V, `ega1_core.out` section 5).
- **D6 — G10c profile.** As frozen, the record's g_N (all baryons enclosed) is kept and only X = g_N (1 + s) changes, s
  from the frozen exponential profiles. The record's rows carry no measured profile; s is a model input, stated per
  group in `ega1_core.out` (HUD median 0.233).
- **D7 — the reciprocity statement and its exits.** The numeric test is spherical (9 smooth shells). The general
  statement is standard: with L_m = -rho Phi and any auxiliary fields, the on-shell action obeys dS/drho = -Phi, so
  dPhi(x)/drho(x') is symmetric. The exits, not built: (i) rho_b inside the gravitational Lagrangian (non-minimal
  coupling). That gives a force on baryons that is not from the metric (WEP / action = reaction), and a w nonlinear in
  rho is ill-defined for point masses. (ii) A non-local action keyed to a centre. That is not covariant.
- **D8 — candidates (a) and (c) were not built as separate harnesses.** An elastic / strain medium, or the cold charge
  redistributing on the baryon profile, coupled to matter through the metric only, falls under D7's statement: it is
  symmetric, so it cannot give EG's algebraic slope law. Its local slope response enters as a gradient (the VA form),
  as section 3 of RESULT.md shows. JLS1's (e2) machinery was not touched (JLS1 still running).
- **D9 — `ega1_va_sign.py` imports `ega1_core.py`**, which reruns the core and rewrites `ega1_core.json` / `.out`
  with identical numbers (deterministic; checked by diff after the rerun).
