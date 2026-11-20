# GLC3 amendments (each written before the result it affects)

## A1 (before any number; 2026-11-19): KA4 tolerance
KA4 reads the installed model on the record's radial grid (RG, 3000 points, 0.001-30 Mpc) by linear interpolation, so the frozen
|d| <= 1e-6 is not reachable by construction for anchors that fall between grid points. Line for KA4 becomes |d| <= 1e-3 (0.1 %).
The model formula itself is analytic beyond R500; nothing else changes.
