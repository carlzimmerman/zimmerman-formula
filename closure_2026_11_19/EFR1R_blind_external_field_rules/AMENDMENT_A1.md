# EFR1R amendment A1 (post hoc, written after the first full run, before any re-run)

1. **Bug fix, SPARC control.** The first run turned 0 of 175 SPARC galaxies Newtonian at every R8 threshold because
   `SPARC_Lelli2016c.mrt`'s data bytes are shifted relative to its header's byte table, so L[3.6] was read from the wrong
   columns and every row failed to parse. The parser now reads whitespace-separated fields (name, T, D, e_D, f_D, Inc,
   e_Inc, L[3.6], ...). Criteria, lines and every rule are unchanged; only the control's input reader changed.
2. **What the first run showed (disclosed, so this amendment is not blind to it):** lane label NO RULE WORKS; R8 at its
   frozen 1e8 FAILS ON 37 (Coma SE2 main +0.698 [+0.207, +1.206] / +0.669 [+0.157, +1.178]); in the reported R8 scan,
   thresholds log M* 8.15 (inside the window 1.37e8 < M* threshold <= 1.5e8, set by Coma's 1.37e8 UDG and DF4's 1.5e8)
   read WORKS on the graded rows with the SPARC control unread. That window is a fitted constant, not a principle; the
   SPARC control decides whether it also breaks a control. No criterion is moved because of it.
