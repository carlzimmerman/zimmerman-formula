# HFL2 blind repeat: halo shape under the window law

Information only. Footings never pooled. kappa = 1/2, 5.41 and L* are fitted. I saw none of the main lane's numbers.

## Verdict

With sharp balls (P) the law makes strongly flattened halos: f = 0.240 (canonical) and 0.263 (alt) for all red lenses, against 0.146 +- 0.015 measured.
The baseline is too flat by 6 and 8 measured errors; the gap sits in the two heavier columns, the lightest one agrees.
The answer depends on the window by more than a factor of two: soft Gauss 0.184 / 0.202, soft Poisson 0.108 / 0.118.
These are baselines. The four downward brackets of P computed here (0.89, 0.74, 0.70, 0.86) together give about x 0.6, so the lower edge reaches the data. No word of the frozen list is claimed.

## Test galaxy, A/DeltaSigma (galaxy plus extra)

| window | 3 r_M | 6 | 12 | 25 | uncertainty |
|---|---|---|---|---|---|
| P | 0.180 | 0.143 | 0.0998 | 0.0566 | far below 1 per cent in the grid; l above 4 left out |
| S-gauss | 0.175 | 0.131 | 0.080 | 0.036 | 1 per cent |
| S-poisson | 0.149 | 0.094 | 0.043 | 0.012 | 2 to 3 per cent |

Soft rows are from the finer grid. The l = 4 part of the halo carries 6 to 10 per cent of P's ratio.

## f, baseline inputs

| sample | measured | P can | P alt | gauss can | gauss alt | poisson can | poisson alt |
|---|---|---|---|---|---|---|---|
| red 10.0-10.5 | 0.202 +- 0.039 | 0.181 | 0.198 | 0.120 | 0.132 | 0.055 | 0.060 |
| red 10.5-11.0 | 0.110 +- 0.022 | 0.240 | 0.264 | 0.179 | 0.196 | 0.099 | 0.109 |
| red 11.0-11.5 | 0.163 +- 0.022 | 0.258 | 0.283 | 0.210 | 0.229 | 0.134 | 0.146 |
| all red | 0.146 +- 0.015 | 0.240 | 0.263 | 0.184 | 0.202 | 0.108 | 0.118 |
| all blue | 0.101 +- 0.051 | 0.217 | 0.238 | 0.125 | 0.137 | 0.073 | 0.080 |
| blue z >= 0.4 | 0.020 +- 0.069 | 0.190 | 0.209 | 0.108 | 0.119 | 0.063 | 0.069 |

Single bins (redshift rows z1; z2; z3, mass columns inside), canonical, then alt. All windows: out/pred_*.json.
- P red: 0.184 0.283 0.317; 0.176 0.228 0.247; 0.144 0.185 0.215. Alt: 0.202 0.311 0.347; 0.193 0.250 0.271; 0.159 0.203 0.236.
- P blue: 0.226 0.243 0.323; 0.207 0.224 0.219; 0.153 0.147 0.144. Alt: 0.249 0.267 0.354; 0.227 0.246 0.241; 0.168 0.161 0.158.

## Brackets, all red, canonical (f of the variant over f of the baseline)

| | mass x1.7 | x0.8 | n=6 | n=2.5 | outer x1.5 | x0.7 | size x1.26 | x0.79 |
|---|---|---|---|---|---|---|---|---|
| P | 1.315 | 0.892 | 1.134 | 0.737 | 1.494 | 0.704 | 1.143 | 0.861 |
| gauss | 1.318 | 0.891 | 1.201 | 0.664 | 1.494 | 0.704 | 1.190 | 0.822 |
| poisson | 1.328 | 0.889 | 1.287 | 0.632 | 1.490 | 0.706 | 1.264 | 0.770 |

## Known answers

| check | P | gauss | poisson |
|---|---|---|---|
| H = 1 returns the galaxy's own shape signal, 1 to 30 half-light radii (2 per cent) | PASS (1.0000, also at 60) | PASS (fine grid 1.0002) | PASS on the normal grid (within 0.3 per cent); fine grid stopped before this step |
| compact round galaxy (half-light radius 0.003 r_M) = point-mass law, x > 0.5 r_M (2 per cent) | PASS (worst 0.9 per cent, at 0.6 r_M) | PASS (0.4) | PASS (0.2; fine 0.01) |
| grid steps halved, shape signal | PASS (2e-5 at 3 r and beyond, 1e-4 at 0.5) | PASS at 2 per cent, not at 1 (1.0 to 1.1) | FAIL at 2 per cent (test galaxy extra part up to 3.0) |
| wrong weak constant 1/2 must fail the point-mass test | PASS (off by 33 per cent) | not run | not run |

- For P the halving was done on the linear answer (quadrature at five radii, and separately the radius grid). The halved run of the full test galaxy was stopped unfinished.
- The same averaging code with the old FLAT-Q law returns the earlier blind lane's numbers (0.0699 canonical, 0.0761 alt, all red).
- With the half-light radius at 0.01 r_M the P point-mass test is 5 per cent off at 0.6 r_M and 2 per cent at 1 r_M. That is the finite size (it shrinks with the size), so 0.01 is not compact enough for a 2 per cent test there.
- Full and linear answers meet as the galaxy gets round (gauss, q = 0.99: 1.001).

## Method

Balls: the extra density at x is a sum over the surfaces of all balls round x (divergence theorem), so no table is differentiated; R and z are clustered where a ball's edge crosses the galaxy.
Soft windows: Laplacian of the window, log grids; windows narrower than the grid are added with a local power law. H from a Mellin transform (gauss) or the exact series (poisson); it matches all the values quoted in the task.
Lens averages use the linear l = 2 response, times a "step beyond linear" recomputed for each window from full runs at q = 0.9, 0.68, 0.4 (P: 1.01, 1.02, 0.91; extrapolated for flatter shapes).

## Uncertain, and criticism

1. The physics statement is consistent: H, C and the point-mass law agree for all three windows.
2. The window is an untested free choice and it moves f by a factor 2.2. A verdict on "the window law" from P alone is a verdict on sharp balls.
3. Why P is so flat: a sharp edge cutting the galaxy makes a first-order effect, size/distance, where the older laws have (size/distance)^2. For P the relative flattening of the extra density falls about as x^-1.26 between 40 and 400 half-light radii.
4. Outer light: a factor 1.5 there moves f by 1.49. The prediction is almost entirely a statement about the shape of faint outer starlight, which these lenses do not have measured. The baseline assumes the same flattening at all radii.
5. Blue: the linear recipe treats thin discs as mildly flattened spheres. Full runs of tilted discs (true thickness 0.2, no gas) give 0.83 to 0.96 of the linear answer without the step (P), 0.86 to 1.07 (gauss); poisson not run. The step used is about 0.8 to 1.0, so blue f carries an extra uncertainty I put at 10 per cent.
6. The step beyond linear comes from edge-on oblate shapes only; other tilts and long shapes were not run.
7. Poisson numbers in the lens table use the normal grid and may be 2 to 3 per cent low; gauss about 1 per cent low.
8. The galaxy is alone. The Euclid lenses are not, and the law is non-linear, so neighbours inside the same large balls change both the round and the flattened part. Nothing here covers that.
9. Only four of the seven frozen brackets were asked for, so no [lo, hi] and no frozen word is given.
10. Input remarks of the first blind lane still hold (histograms do not return the printed lens counts; n = 4 is generous for light red galaxies; z3 10.0 cannot be refitted).

Scripts: w_law.py, w_tab.py, w_lin.py, w_predict.py, w_disc.py, w_test.py, w_step.py, w_quad.py; outputs in out/.
