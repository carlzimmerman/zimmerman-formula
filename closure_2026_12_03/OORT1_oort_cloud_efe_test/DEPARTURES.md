# OORT1 departures (append-only)

- **D-OORT1-01 (2026-12-03, on opening the file, before the test ran).** The JPL table gives e to 4 decimals and q to 3.
  At q >= 3 AU the rounding of e moves 1/a by up to about 2e-5 AU^-1, so the barycentric 1/a cut [-2e-4, 1e-4) is
  blurred at that level. No cut changed; the effect is one more source of sample contamination, already the main
  confounder (C_MAX = 0.40).
