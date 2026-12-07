# SBN1 archive: a smooth, convex screen for the relativistic a0 law, graded

This archive goes with the note "A Smooth, Convex Screen for the Relativistic a0 Law Fails at Well-Posedness: a Graded
Negative Result" (version 1.0, 7 December 2026). AI-assisted research programme; not peer reviewed.

**The result.** The candidate stiffness G(Pi) = c_G K L*^2 Pi^6 / (b^4 + Pi^4), with c_G = 1/4 and L* = 25 pc, proposed
by an outside AI model, FAILS AT 1 under criteria frozen before any number, on both scales graded (b = rho_DE and
b = a0/(K L*)) and both footings. Being even and convex, it is nonzero for Pi < 0, where the squared sound speed of the
polarization mode is negative (a Hadamard instability). It is not a new route. Items 2-5 (tensor speed, background,
degrees of freedom, Solar System) pass; item 6 (SPARC) reads GRADER FAILED because one of its controls was mis-specified
in the criteria (departure D3).

**What is here**

- `SBC1_lane/FROZEN_CRITERIA.md`: the criteria, committed and pushed alone before any script or number.
- `SBC1_lane/DEPARTURE_D1.md`, `DEPARTURE_D2_POST_RESULT.md`, `DEPARTURE_D3_POST_RESULT.md`: the three departures, each
  committed alone.
- `SBC1_lane/sbc1.py`: the lane script (Python 3, numpy, scipy, sympy). `sbc1.out` / `sbc1.json`: the graded run;
  `sbc1_run1.out`: the first run; `sbc1_MUTATE.out` / `.json`: the mutated twin (`--mutate`).
- `SBC1_lane/SBC1.lean`, `SBC1_MUTATE.lean` and their outputs: the Lean 4 check (exit 0) and its mutant (exit 1).
- `SBC1_lane/RESULT.md`: every word and deciding number.
- `SBN1_sources.py` and `SBN1_facts.json`: every number and quoted word of the note, read from the record at one commit,
  with its file and line. `SBN1_facts_macros.tex`, the TeX source, `SBN1_build.py` (makes the PDF and this archive) and
  `SBN1_audit.py` (checks the note against the facts).

The lane script needs the SPARC rotation-curve files and the record's earlier lanes (X3, AC21, RTS1, CAN2, C6) that it
reads; those are in the public research record, not in this archive.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
