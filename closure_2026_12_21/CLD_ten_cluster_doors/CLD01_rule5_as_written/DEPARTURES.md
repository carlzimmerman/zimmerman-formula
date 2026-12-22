# CLD01 departures from PLAN.md
1. **After the numbers were seen, and it changed the word.** The first shape run failed its own known answer (KA2: my KiDS rows 0.046 dex off LSC1's graded cells, limit 0.02) and read
   p 0.078 / 0.098 (0.46-3 Mpc) and 0.014 / 0.021 (every bin), which by the plan is SHAPE BROKEN [INNER ONLY]. Two causes, both differences from the record's own grader: (a) it moves each
   cluster's centre by a stored offset (X2's `off_deg`, median 0.03 Mpc), mine did not; (b) it stacks the galaxies in the framework's distances, I had used the 0.7 stack. With (a) alone:
   0.095 / 0.118 and 0.051 / 0.068. With both: 0.260 / 0.207 and 0.141 / 0.248, and KA2 passes at 0.011. No other choice was touched. Standard cosmology gets (a) as well; its distances are the 0.7 stack rescaled.
2. After: KA3 as planned (every HSC radius) fails, 0.0065 dex at the two innermost points (0.12 and 0.16 Mpc). They are in neither range. At the radii used it is 0.0013 (limit 0.002).
3. After: JCF1's KiDS rows for standard cosmology carry no centre offsets, form B's do. `shifts.json` puts them in (inner stack +0.025 dex, the rest at most +0.002).
4. After: the crude joint check with hydrostatic loss is also printed without the KiDS inner stack and without XXL. It uses one median mass per row; CLD02 grades this properly.
5. Before: the floor's 20,000 draws use a vectorised projection, checked against the standard solver (4e-12). The mutation moves X-COP together with the four pointed rows.
6. Before: the reduced-shear factor is cut at 0.05, so that very large lambda stays defined in the innermost bins. Layout 1 (printed only) is still undefined there for KiDS: not evaluated.
7. Not done: power, stretch, plant and mutation of the shape test at h 0.686 (done at 0.672); standard cosmology's floor in the framework's distances; X-COP cluster by cluster (RB1 quoted); sources shared by neighbouring KiDS clusters.
8. Checked at the end: JCF1's rival model passes no centre offset to its shear function (read in its KiDS block); the patch leakage (`leakP`) is the only one used here, never the per-tile one (`leakT`).
