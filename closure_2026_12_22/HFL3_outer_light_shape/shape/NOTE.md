# Outer against inner flattening of red galaxies: how F was set
| log M* | F | 68 per cent |
|---|---|---|
| 10.0-10.5 | 0.42 | 0.36-0.50 |
| 10.5-11.0 | 0.48 | 0.40-0.57 |
| 11.0-11.5 | 0.74 | 0.61-0.90 |
F.json was written once by `final.py` and not changed afterwards.
## Values read (D'Souza+14 Fig. 3b, C > 2.6, exact from the vectors; radius kpc : 1-b/a)
- 10.0-10.2: 13:.160 17:.152 21:.157 26:.158
- 10.2-10.4: 13:.154 17:.141 21:.135 26:.128
- 10.4-10.6: 13:.166 17:.157 21:.144 26:.143 30:.144 34:.150
- 10.6-10.8: NOT USABLE. Dashed and solid curves are the same line, point for point; it looks like the C < 2.6 one.
- 10.8-11.0: 17:.185 21:.176 26:.172 30:.163 38:.161 51:.166 68:.147
- 11.0-11.4: 17:.198 21:.200 26:.193 30:.191 38:.184 51:.180 68:.189 85:.193
- Tal & van Dokkum Fig. 7 (by eye): .25-.27 at 20-60 kpc blur removed, .21-.25 before.
- Huang+18 Fig. 7 (by eye), 11.4-11.6: .17 at 10 kpc, .23 at 30-60 kpc, each galaxy along its own axis.
## Steps
1. Outer value S taken by judgement: .147, .158 (interpolated across the unusable curve), .205 (D'Souza .19
   and Tal .26 weighted 3 to 1, since the column's mean mass, 11.11, is D'Souza's).
2. Blur (`stack_sim.py`, with the paper's r-band PSF): rounds the light at 20-30 kpc; S times 1.09, 1.06, 1.04.
3. Turning errors: S times 1.10, 1.10, 1.07, +-8 per cent. A JUDGEMENT. The stacks look too round near 6-10 kpc
   even after the blur is allowed for, so some alignment is lost. The turning angle belongs to about 10 kpc,
   not to the inner body: times 0.97.
4. Outline of a mean image against mean flattening, with 10/90 clipping: simulated, mostly within 5 per cent.
   A constant sky error does not alter the shape of an outline. No correction; 4 per cent doubt.
5. This gives <e_out> along the inner axis = .171, .178, .220.
6. Inner average, same kind of galaxy, from the two-part shape fits to SDSS early types (Holden+12,
   arXiv:1108.6086: disc-like share 70/54/13 per cent; read through a web summary, some widths are my own):

| column | SDSS <e>, <e^2> | with b/a>0.3 <e> | survey <e>, <e^2> (noise off) | with b/a>0.3 |
|---|---|---|---|---|
| 10.0-10.5 | .360 .180 | .324 | .417 .215 | .378 |
| 10.5-11.0 | .323 .148 | .300 | .381 .183 | .355 |
| 11.0-11.5 | .241 .082 | .235 | .303 .118 | .294 |

7. If the outer shape scales with the inner: F = <e_out>/<e_in>, same b/a cut in both: .49 .55 .84.
   If it does not depend on the inner one: F = <e_out><e_in>/<e_in^2>: .34 .38 .60.
   I took 60 +- 25 per cent of the first: no source gives this share.
8. Redshift, isolation and type mix: no shift, 7 per cent doubt. SDSS and survey denominators weighted evenly.
## Which inner average is right
- Same kind of galaxy (SDSS fits): right in principle for the stacks. Gives .53 .60 .94 / .34 .39 .65.
- Survey: right for the wanted sample, but flatter than SDSS (dusty discs among the reds, model, leftover noise).
  Gives .45 .50 .75 / .33 .37 .57.
- The stack's own highest value: about .8, .8, 1.0. Turning errors cancel, but it lies at 3-5 half-light radii,
  not in the body, so it overstates F. Not used for the central value.
## What matters most, and what would move F beyond its range
- Turning loss. If the whole inner deficit of Fig. 3b were lost alignment, F would be near .7 .7 .9.
  The range given may be too narrow on the high side for the two lower columns.
- Whether outer and inner shape go together (step 7).
- SDSS or survey denominator.
- Top column: Tal instead of D'Souza would give about 0.9.
## Faults in the inputs
- Fig. 3b 10.6-10.8 duplicated; its last legend entry reads 11.0-10.4 (should be 11.4).
- Inside 10 kpc Fig. 3a and 3b disagree: at 9 kpc 3a (all galaxies) lies ABOVE both halves in 3b (.229 against
  .189). Outside 13 kpc they roughly agree. Nothing inside 13 kpc was used for S.
- red_galaxies.npy ends at z = 0.596, not 0.8, and at r = 22.5; it has no galaxy with |e| < 0.05 (put back: 3, 4,
  6 per cent). Assumed shape noise .08 per component at r = 22 lowers <e^2> by 6, 6, 3 per cent; this level is
  my assumption, not measured from the list.
Scripts: read_curves.py, pop.py, stack_sim.py, survey.py, final.py.
