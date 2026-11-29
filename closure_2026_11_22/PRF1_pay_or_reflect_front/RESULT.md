# PRF1 RESULT (A1 closed-form arm; 2026-11-23; criteria 7c64e368...): FAILS / FAILS (0/5 each footing)
The exact arm (prf1_shells.py) was stopped unfinished; the A1 arm's words stand (AMENDMENTS.md).
- Energy closes: unpaid cost 0.002-0.012 v_f^2 per unit held charge (G-PAY passes in all ten cells).
- But A3 as built does not deliver: 52-250 million reflections per run; 5.3-6.0 M_b of falling charge stays inside x_k, bouncing
  inside the held region; the RAR is lifted +0.19 to +0.46 dex at 0.25-1 x_k (G-RAR fails everywhere); D_k 1.22-2.98, layout 0.22-0.44.
- The held layout does not stop at the predicted edge (0.3-0.96 x_k): R_e95 36-63 x_k. The count seed converts shells at their
  apocentres wherever they are, cheaply at large radius, so "the held region" (r < max held radius) becomes huge and reflection
  at its edge no longer separates the states.
Reading: energy-closed pay-or-reflect with a seed-defined region recreates coexistence. A3 needs a sharp front (a held region
defined by the law layout itself, not by the outermost held shell) to keep reflected charge out. Not run.
Adopts nothing. kappa = 1/2 FITTED; not theory closed.
