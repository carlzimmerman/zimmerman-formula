# D0PN1 departures D-pre (committed alone, before any Form D0 number is read)

What was run before this file: the controls only (GR; Einstein-aether at three generic points), and four
diagnostic Einstein-aether points plus Foster-Jacobson's alpha_1 = alpha_2 = 0 point. No Form D0 output was
produced or read (the first run stopped at the control).

1. Reference alpha_2 corrected. The criteria quoted Foster & Jacobson's alpha_2 from memory, and the memory
   formula was wrong. The printed Eq. (11) of gr-qc/0509083v2 (read from the arXiv HTML) is
   alpha_2 = (2 c13 - c14)^2 / [c123 (2 - c14)]
             - [12 c3 c13 + 2 c1 c14 (1 - 2 c14) + (c1^2 - c3^2)(4 - 6 c13 + 7 c14)] / [(2 - c14)(2 c1 - c1^2 + c3^2)].
   alpha_1 (Eq. 10) and G_N (Eq. 3) were quoted correctly. Evidence the solver was right and the memory wrong:
   at (c1, c2, c3, c4) = (1/5, 1/3, 0, 0) the solver gives -7/24, Eq. (11) by hand gives -7/24, the memory
   formula -1/6; at Foster-Jacobson's Eq. (12) point (alpha_1 = alpha_2 = 0) the solver gives 0 and 0.
   Eq. (11) at c1 = K_B, c3 = -K_B, c4 = 0 still has c123 = c2 in a denominator.
2. c4 sign. Foster-Jacobson use signature (+---) with +c4 u^a u^b g_mn; in this lane's (-+++) that is
   s4 = -1. The control with s4 = -1 matched G_N and alpha_1 exactly at all three points; it is the one
   alternative the criteria allowed, and c4 = 0 in Form D0.
3. GR control. In pure GR the aether and scalar amplitudes have no terms and are free; the control counts
   as passed when no free amplitude reaches h00 or h0x (the same rule as the H1 word below).
4. H1 word, made precise: UNIQUE IN THE METRIC if no free amplitude reaches h00, h0x or hyy (free aether or
   scalar amplitudes are printed); UNDETERMINED if one does; INCONSISTENT if the system has no solution.
