# Brief: repeat SHO41's two sizes with your own code

You are a second pair of hands. SHO41 asks how two laws describe about 600 long-slit rotation curves outside SPARC. The rules are frozen in `../FROZEN_CRITERIA.md` (read it first). Your job: measure the same two numbers with your own code, and look for mistakes.

**Do not open** `../s41_locked.out`, `../parts/run_locked.json`, `../s41_practice.out`, `../RESULT.md`, or git messages after 8784d2619e, until your own numbers for the locked group are written down in `I1_independent/RESULT_FIRST.md`. They hold the first run's answer.

## The two numbers
In ln(pull) at each radius: ln g = ln g_round + size x ln(g_law / g_round). Size 0 = round relation, 1 = the law at full strength.
- A: g_law = the adopted action's own disc field. B: g_law = the settling rule.
- Round relation: g = nu(gN/a0) gN, nu(y) = 1/2 + sqrt(1/4 + 1/y). gN = Newton's pull in the plane of stars and gas.
- Settling rule: g = gN + w (g_action - gN) + (1 - w) c, with c = [nu(s/a0) - 1] s, s = G M(<r)/r^2 (mass inside the sphere), w = 1/(1 + (t H0/0.02)^2), t = 2 pi sqrt(R/g_round), H0 = 67.4 km/s/Mpc.

## What you may use
- `../raw/` : the published files. Curves: `raw/profiles/NAME_rc.prof` (radius in arcsec with sign, speed, error). Light profiles: `NAME_g.prof` and so on. Run any Python that reads them with `python3 -I`. Do not run the two .py files in `raw/`.
- `../SAMPLE.tsv`: names, group (practice / locked), distance, tilt, disc length, light, colour, HI mass.
- The solved pulls in `../cache/fields/NAME.npz` (and `fields_ball`, `fields_sphere`, `fields_flat03`, `fields_thick`, `fields_gaswide`, `fields_gastight`): at R = 0.1 to 6.0 disc lengths (60 radii, `rd` in kpc), in (km/s)^2/kpc: `gs` stars for 1 solar mass per infrared solar light, `gt` its change per unit colour slope, `gg` gas; `ms`, `mt`, `mg` masses inside the spheres; `T[i,j]` = ln(action / round) for star scale (0.32, 0.5, 0.8) and a0 (0.6, 0.9, 1.35, 2.025)e-10 m/s^2.
  You need not solve the fields again. But check `gs` for at least 15 galaxies with a different method from the light profile (for instance thin rings or Bessel functions), and `T` for 3 galaxies with a solver of your own or a finer grid of `../../SHO23_disc_field_kappa/sho23_solver.py`.
- `../cache/sample.pkl` (tilt, distances, colours, light profiles per galaxy) if you want it.

## What must be your own
Reading and folding the curves; correcting for tilt and redshift; bins; seeing and slit; the noise model; the fit and its errors. Do not import or copy `p41_curves.py`, `p41_fit.py`, `p41_run.py`, `p41_power.py`. Choose methods that differ where you can (for instance: no folding but both sides fitted with a free centre and systemic speed; a different noise model; a sampler or a profile scan instead of Newton steps; errors by resampling galaxies).
Keep the frozen choices that define the question: the galaxies and groups, the rule for which radii count (beyond two disc lengths at any tilt; inside only up to 70 degrees; not where seeing changes the predicted speed by more than 4 per cent; not inside 2 arcsec), a0 free, and that the shape of the stars' mass may change within its error: colour slope, gas factor, roundness and extra mass of the central light, a gradient beyond the colours.

## Steps
1. Test your code on simulated speeds with a known size (0 and 1), then on the practice group.
2. Run the locked group once. Write A and B with errors into `I1_independent/RESULT_FIRST.md` at once, with the time.
3. Then vary what you doubt most (your choice, at most eight variants), including a0 held at 0.93603e-10 (canonical) and 1.1312e-10 (alt), each with the star scale free by 0.1 dex. Never average the two.
4. Then, and only then, read `../s41_locked.out` and the p41 scripts. Say whether the two runs agree within the errors expected from different methods on the same galaxies, and list mistakes you find in the scripts: file, line, what is wrong, how much it moves A or B.

## Rules
Write only inside `I1_independent/`. No git commands that change anything. No downloads. At most 6 processes at a time; the Mac is shared. Print progress with flush; anything longer than ten minutes goes in the background. No home paths, names or addresses in files. Plain words, no letters in formulas without saying what they are. a0 = kappa c sqrt(G rho_DE) with kappa = 1/2 is FITTED: do not claim more. Call it "cold dark energy", never dark matter, if you must name the cold share.

## Your last message
At most 350 words: A and B with errors for the locked group (first run), the footings, the two or three variants that matter most, whether you agree with the first run, the mistakes found by weight, and what you could not check.
