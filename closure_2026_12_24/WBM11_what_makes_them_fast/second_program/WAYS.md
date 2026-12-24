# WBM11, second program: the ways, fixed before any real direction is looked at

2026-12-24. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED.
Seen so far: the frozen criteria, the DR4RW1 population program, and lengths only (stored speeds, errors, cuts). No direction of a
real motion against an error ellipse, and none against the line between the stars.

Seen in the lengths: my vector correction for the two directions (with radial velocities where there are any) gives back every
stored speed. All pairs pass the finder's cut when the error is taken along the plain motion without the correlation term. The
never-used lists stop at an error of 0.197 of the circular speed.

## Part A, directions

One number for each pair is not used. Instead the likelihood of the ANGLE of each motion, given its LENGTH:
- true scaled motions: alike in all directions, lengths from the real old strong pairs with errors below 1 per cent (smooth fit of
  v exp(polynomial)); smeared by the error ellipse times k; density at the seen length as a function of the angle to the long axis
  (terms cos 2, 4, 6 phi, from a table);
- made one over only those angles that the finder's cut allows for that length (plain motion, error along it);
- multiplied by the lining up of orbits with the line between the stars, 1 + c(v) cos 2 psi, c(v) from the old sharp pairs;
- k^2 is free, below 0 too (terms change sign), so that nothing piles up at an edge. Best k^2 = top of the summed curve.
The length enters only as known, so the rise of the speeds with the error cannot make a result.
Error: the larger of the scatter of 40 made-up versions and of 200 resamplings of the pairs.
Null: the long axis turned by 45 degrees; k^2 must then be 0 within 2.5 errors.
Planted: k = 1, 1.25, 1.5, 2; and an extra motion alike in all directions, as large as k = 1.5 and 2 would make.
Rows: list; no star redder than bp_rp 2.3 (the rules name no number); both RUWE below 1.05; ratio above 0.07; ratio in steps;
fainter star above/below G 17.5; distance 350 pc; separation on the sky 2 to 3, 3 to 5, above 5 arcsec; slower than 1.4; Newton's
speeds; with correlation in the cut; no lining up with the pair; no perspective correction.

## Part A, speeds

Middle scaled speed in steps of the ratio (0 .03 .05 .07 .09 .11 .13 .15 .175 .2), each list a free level, made-up pairs with the
hidden stars of my part B and errors times k; least squares in k^2. Also without hidden stars.

## Part A, another check

Parallax differences over their stated errors: a normal curve cut off at 3 (wide) and only its middle part (below 1.5) used, width
free. By the same rows. This weighs the errors of parallax, not of motion; same instrument, so a hint only.

## Part B

Base: noise-free Newton speeds from the sharp pairs (error below 1 per cent) of the Newton skies without hidden stars, wide and
close apart. For each star: companion by DR4RW1's population; masses solved so that the blended light is the light seen; the
photocentre's path fitted over 5.5 years by position and motion: false motion, and RUWE from the misfit. The pair is drawn again if
a star has RUWE > 1.4, is seen double (0.15 to 1.2 arcsec, less than 4 mag), or its companion is a star of its own (beyond 1.2
arcsec, G below 20.7). Speed times root of true over light mass, plus false motion, plus stated error, plus the finder's cut.
Level = middle speed over that without hidden stars, minus 1. Split: motion only, mass only. Variations: binary fraction 0.7 and
1.3; middle of log P 4.5 and 5.5; width of log P 1.8; RUWE limit 1.2 and 1.1 (real pairs cut the same way).
