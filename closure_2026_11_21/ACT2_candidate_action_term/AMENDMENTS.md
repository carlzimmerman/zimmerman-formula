# ACT2 amendments (all POST HOC: written after the numbers)

- **A1 (reported, not gated).** The vacuum row of the E4 channel table quotes a background size computed with MBS1's
  own BG formula (MBS1 FROZEN_CRITERIA.md row BG: Delta Omega = 0.006 B (v_f/c)^2, xi = Delta Omega / 0.26) at the largest
  switch work over both layouts and cells: canonical B = 9.63, v_f 177.2 km/s: Delta Omega = 2.0e-8, xi = 7.8e-8; alt
  B = 10.22, v_f 185.8 km/s: Delta Omega = 2.4e-8, xi = 9.1e-8 (one-line python, numbers from act2_numbers.json). Not in
  the frozen checks; it changes no word.
- **A2 (reading of C4 for L2).** The law's own profile around a point-mass baryon has s = y/(1+y) -> 1 at the centre
  (printed as 1.000). s < 1 holds strictly at every grid point (smallest radius 1e-6 x_k), so C4 is met as frozen; the
  saturation is the point-mass idealisation (W3 is reached only at r -> 0). Stated so the 1.000 is not misread.
- **A3 (MUTATE M3 detail).** M3 bites through C1 (kinetic (mu^2 - k^2)/(2K), ghost for k > mu) and C3 (negative Hessian).
  Its C2 line prints "growth bounded: True" from the k -> infinity limit only; omega^2 has a pole at k = mu there, so that
  line is not a health statement for M3. No word depends on it.
