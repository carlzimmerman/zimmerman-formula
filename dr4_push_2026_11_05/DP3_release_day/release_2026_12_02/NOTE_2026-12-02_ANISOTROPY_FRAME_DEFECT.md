# Note, 2026-12-02: the frozen pipeline's anisotropy split mixes two sky frames (lines reported verbatim, no reading)

Found by the second session's post hoc lane `closure_2026_12_02/DR4AN1_split_direction_null/` (origin bc781073b3),
confirmed in the code by this session:

- `build_catalog.py` (frozen) writes `pa_deg` from RA/Dec: the position angle east of **celestial** north.
- `wide_binary_pipeline.py` `anisotropy_split` (frozen) compares it with `pa_gc`, the great-circle bearing from (l, b)
  to the Galactic centre, measured from **Galactic** north.
- The two norths differ by 25.9 / 67.4 / 106.9 degrees at the 16 / 50 / 84 % points of the 7,416 DR4 pairs; with both
  angles in one frame 4,257 of 7,416 pairs (57.4 %) change half.

Consequence, stated before any label is read: the pipeline's `proj-PARALLEL`, `proj-PERPENDICULAR` and `[aniso]`
lines are reported verbatim and **carry no reading** (not the "PRE-DECLARED SIGN" statement, not A2(f) / A11(d2) /
A20's anisotropy rule, not the history row P7). With one frame the DR4 split is -0.0175 +- 0.0911 (canonical) and
+0.0250 +- 0.0946 (alt): no split; the lane's null test reads SPLIT NOT SPECIFIC TO THE FIELD DIRECTION. That
frame-consistent split is information only until the owner decides whether to register a corrected rule. No frozen
file is edited.

**Not affected:** the main fit per footing (gamma-hat 1.1375 +- 0.0475 canonical, 1.1575 +- 0.0487 alt), sigma_fit, the
[7(e)] and [gated] lines, sigma_sys(b) and everything downstream; none uses orientation.

Correction of this session's chat statement to the owner (2026-12-02): the anisotropy was described as "the sign
predicted in advance" and as a pattern contamination would not produce. That reading is withdrawn: the split was an
artefact of the frame mix.
