# FXG13 A1 departures (append-only; each written before the run that uses it)

## D1. Slicing OTA1's driver text at the wrong marker (code fault; no criterion changed)

The first run stopped when it loaded OTA1's driver: `index('if __name__ == "__main__":')` found the marker inside
OTA1's own string literal (its line `K = T3.index('if __name__ == ...`). The text was cut mid-line, which raised a
SyntaxError. The fix is `rindex` (the last occurrence, i.e. OTA1's real main block). Numbers already printed before the
stop:
- K0 / K1 checks;
- the window edges;
- the G11a group rows, with chi2 13231.9 / 15718.1 (W1) and an unheld fraction of 0.79 / 0.80.

The second run recomputes everything from the start; the stages before the chain are deterministic.

## D2. The collapse bracket's "to the centre" written as a point mass (representation fault; disclosed after numbers)

The frozen bracket C says unheld charge falls inward to the centre. The second run wrote it as a point mass, i.e. as a
constant offset in the enclosed mass M(r).
- ZN4's chain projects lensing through the density `rho = np.gradient(ML, RM)/(4 pi RM^2)`
  (X30 line 125), so a constant offset drops out of the shear. The moved charge vanished from the lensing instead of
  sitting at the centre.
- The G11a harness reads M(r) directly, so its rows carried the point mass. Neither harness graded the frozen sentence
  as intended.

Numbers seen before this change (second run, 13/13 checks):
- bracket C at f* 0.034, canonical: G-OUT-M3 +9.293 / +8.736;
- X-COP mean -0.52;
- G11a W1 chi2 13232 / 15718.

The unheld fractions and r_*/r_ta are not affected: they are computed before the layout is written.

Fix: in both harnesses the moved charge is laid down as a uniform core, M_moved(r) = moved * min(1, (r / r_c)^3), with
r_c = 0.01 r_ta (primary) and r_c = 0.05 r_ta (sensitivity). The total at r_ta is unchanged, so the charge is still
counted once. No criterion, threshold or word changed. The third run recomputes everything.

## D3. Two control tolerances looser in the code than in the frozen text (found after the third run; disclosed)

Two checks in the code used looser tolerances than the frozen controls (section 5).

1. **K1, planted SIS.**
   - Frozen: u matches T2's closed form to 1e-3. The code used 1e-2 on a 4000-point grid; the median relative error
     was 2.5e-3.
   - The gap is discretisation: a shell-averaged density against the point formula. A scratch test gives 2.53e-3 at
     4000 points, 6.3e-4 at 16000 and 1.6e-4 at 64000, falling as 1/n^2.
   - The check now runs at 16000 points against the frozen 1e-3. The hosts' 3000-point grids carry a ~0.3% error in
     u, far below the window edges (0.0014 / 1.9986), so no fraction moves.
2. **K0, chain base.**
   - Frozen: OTA1's BASE_0.034 cells reproduce to 1e-6. The code used 5e-3.
   - Canonical now checks against VG13's six-decimal record (+4.408134 / +4.073681) to 1e-6.
   - Alt has no separate chain record on disk. Its cells (+4.407494 / +4.069612) are printed as information, beside
     OTA1's printed alt line (12 of 15 keys, the same three keys over 2, X-COP +0.0129 / 0.0750), which they match.

The fourth run recomputes everything. No word, threshold or bracket changed.

D3 addendum: the first attempt at the fourth run stopped on a NameError in the edited K1 line (my edit had commented
out the planted mass). It printed only the window edges and K0 SHELL1, which match the earlier runs. The line was
fixed, and the run was repeated from the start.
