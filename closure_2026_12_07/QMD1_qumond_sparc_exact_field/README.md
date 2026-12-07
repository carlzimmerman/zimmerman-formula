# QMD1: QUMOND does not rescue G10b canonical; its thin-disc field is within about 10 % of AQUAL's

Kappa = 1/2 FITTED; not theory closed. Footings never pooled. Adopts nothing. Criteria `QMD1_CRITERIA.md`
(4ee6008c2a, committed alone first). Opened on the owner's "Open QUMOND lane", after SPD1 showed the canonical G10b
tilt fail belongs to the exact AQUAL field and not to the algebraic law.

## Plainly
QUMOND (Milgrom 2010: lap Phi = div[nu(|grad Phi_N|/a0) grad Phi_N], with the standing law's nu) has the same
spherical limit as AQUAL but a different field for flattened sources. On SPARC it behaves like AQUAL:
- G10b canonical: tilt +0.180 (AQUAL +0.170). FAILS, the same word. Alt +0.090 (AQUAL +0.090): PASSES.
- G10a passes on both footings (0.0562 @ U 0.58; 0.0560 @ 0.52), as AQUAL does.
- The exact-field deficit below the algebraic law in low-surface-brightness discs is real physics of flattened sources
  in both field theories, not a property of AQUAL alone: the per-galaxy minimum of T at U 0.5 is -0.175 (QUMOND) vs
  -0.196 (AQUAL) in the faintest bin and -0.023 vs -0.025 in the brightest, 7-11 % smaller in QUMOND everywhere.
- No tilt reading is resolved (bootstrap sd 0.09-0.12); the line has no error on it.
- My guess (QUMOND about half of AQUAL, G10b passes) was wrong.

So the canonical G10b fail is not specific to the choice of MOND field equation: both standard classical completions
of the law put it 0.02-0.03 over the line. The algebraic law (tilt +0.020) passes; a field theory that matched the
algebraic law in thin discs would need a different structure (the curl of nu g_N would have to be removed, not just
moved between equations).

## Controls (qmd1_checks.out, qmd1.out)
KQ1 nu = 1 reproduces Newton (1.7e-13). KQ2 Plummer vs algebraic 6.2e-4. KQ3 Kuzmin disc vs algebraic 0.0053 (AQUAL
0.0047 on the same disc). KQ4 ladder 240x72 vs 160x48 on QX8's 12 galaxies 0.0038 / 0.0039 (line 0.005). KQ5 the
grader reproduces QX8 / QX11 exactly on AQUAL's parts. Mutations (qmd1_MUTATE.out): Newton rms 0.253 fails G10a;
planted g_obs x 1.5 at Vflat < 100 reads +0.66 / +0.69: both bite.
Lean: QMD1.lean exit 0; QMD1_MUTATE.lean exit 1.

## Not covered
No relativistic completion, lensing or PPN for QUMOND; footing-consistent distances (SPD1 H2) not re-run; G10c / G10d
are spherical or point statistics where QUMOND equals the law. The minimum-T statistic is per-galaxy extreme, not a
typical point; QX8's g_bar-binned T is the typical one.

Files: qmd1.py, qmd1_checks.out/.json, qmd1.out/.json, qmd1_MUTATE.out/.json, run_solve.txt, parts/, Lean files.
