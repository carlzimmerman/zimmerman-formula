# HEQ1 review: the reviewer's own numbers, saved before the page was opened

2026-12-22. Read so far: `FROZEN_CRITERIA.md`, `ADDENDUM_A1.md`, the loader lines of DCS1 and NWT28's G10a program. **Not blind to the values quoted in those two pages** (G10a 0.0684 and 0.0589, a_e 8.2e-11 with spread 0.0615, V(20) 190 to 203 and 216). Not opened: `RESULT.md`, `DEPARTURES.md`, any output or program of the lane.

Program: `blind.py`. Own code for halo, tightening, grading and fit; only the SPARC loader and the counted table are shared. Law off. The spread is the weighted rms of log g round the best curve. The Milky Way is a rough model: disc 65, bulge 15, gas 20 per cent. Footings are never pooled.

```
galaxies 175 star scale grid 0.3 1.2 91 0.5 -> 0.5
1. SPARC rms bare: 0.0684 dex (line 0.0660)
1. SPARC rms tight: 0.0589 dex (line 0.0660)
2. bare: points 3389
   all       a_e 8.222e-11 spread 0.0615; lg(a_e/a0) -0.056 / -0.139
   < 9.5     a_e 4.296e-11 spread 0.0737; lg(a_e/a0) -0.338 / -0.420
   9.5-10.5  a_e 6.315e-11 spread 0.0434; lg(a_e/a0) -0.171 / -0.253
   > 10.5    a_e 9.616e-11 spread 0.0485; lg(a_e/a0) +0.012 / -0.071
2. tight: points 3389
   all       a_e 1.343e-10 spread 0.0650; lg(a_e/a0) +0.157 / +0.074
   < 9.5     a_e 5.656e-11 spread 0.0640; lg(a_e/a0) -0.219 / -0.301
   9.5-10.5  a_e 9.043e-11 spread 0.0376; lg(a_e/a0) -0.015 / -0.097
   > 10.5    a_e 1.648e-10 spread 0.0365; lg(a_e/a0) +0.246 / +0.163
2. measured: points 3389
   all       a_e 1.321e-10 spread 0.1002; lg(a_e/a0) +0.149 / +0.067
   < 9.5     a_e 9.872e-11 spread 0.1674; lg(a_e/a0) +0.023 / -0.059
   9.5-10.5  a_e 1.199e-10 spread 0.0891; lg(a_e/a0) +0.108 / +0.025
   > 10.5    a_e 1.402e-10 spread 0.0950; lg(a_e/a0) +0.175 / +0.093
3. Milky Way Mb 6e+10 R 8.2: V bare 202, tight 230 km/s
3. Milky Way Mb 6e+10 R 20.0: V bare 184, tight 201 km/s
3. Milky Way Mb 7e+10 R 8.2: V bare 216, tight 246 km/s
3. Milky Way Mb 7e+10 R 20.0: V bare 196, tight 215 km/s
4. canonical: own pull 2.684e-17 m/s^2, over a0 2.87e-07; m for a0 1.64e-33 eV; G rho_DE 3.899e-37
4. alt: own pull 3.565e-17 m/s^2, over a0 3.15e-07; m for a0 1.99e-33 eV; G rho_DE 5.695e-37
```

Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED.
