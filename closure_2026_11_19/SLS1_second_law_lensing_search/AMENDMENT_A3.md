# SLS1 AMENDMENT A3 (2026-11-19, after graded run 2; forced by the frozen check MU1)

Run 2 (with A1, A2) passed every known answer (KA1-KA4, R0) and the halves nulls, and FAILED MU1 for the tertile slopes
again (M_b: mean S/sigma +1.35; z: +0.56), with the tertiles placed at the real positions. Cause traced (debug run, not
kept): labels shuffled inside (z, colour) cells keep each cell's tertile proportions, so a shuffled "top M_b tertile" is
still redder (and the z tertiles differ in colour); within early types A rises with colour (run 1: colour halves
+3.3 sigma), and the frozen tertile weights matched only z (M_b for the z tertiles). The binding lane brief asks that
splits by a variable other than colour match colour too; the frozen text omitted colour for the tertiles. Fix: the
log M_b tertiles are reweighted to the type's joint (z 0.05) x (u-r 0.15) histogram, the z tertiles to the joint
(log M_b 0.1) x (u-r 0.15) histogram; the nulls then shuffle inside the same cells. No threshold or label rule changes.
Disclosure: run 2's tertile numbers under the frozen z-only weights were seen (they equal run 1's: early M_b slope
+1.309 +- 0.836 canonical, z slope +3.54 +- 1.14); they are reported beside the A3 numbers in RESULT.md. Run 2's
output is overwritten by run 3 except for this note.
