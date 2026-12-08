# ARM2 RESULT: do counted spiral arms follow the law's boost?

- Criteria `ARM2_CRITERIA.md`, committed alone first (0aa383653b). Script `arm2.py`, log `run_arm2.txt`, numbers
  `arm2.json`. Data: Savchenko+2020 (VizieR J/MNRAS/493/390, tables 1 and 2, 34 KB, downloaded 2026-12-08 on the
  owner's "Yes, download it"; in `real_research/data/savchenko2020/`). No other download (V from the empirical BTFR).
  kappa = 1/2 FITTED. Footings never pooled. **Adopts nothing.**

## Word: **NOT EVALUABLE** (K2 fails); stage 1 also reads **UNPOWERED** (both footings)

- K2 (synthetic recovery on the real design): arm counts drawn as the law would make them return s = -0.040 (target
  -1); drawn as the halo would, s = +1.456 (target 0). The fitter cannot tell the two cases apart on this design.
- Stage 1 (before Narms was read): forecast sigma_s = 0.856 (canonical) / 0.857 (alt), line 0.35.
- Cause: built from photometry alone, the law's boost b and the halo arm number m_H both follow the disc's surface
  density, correlation +0.96 / +0.97 across the 153 galaxies, so the fit cannot separate them. Counted arms are mostly
  2 or 3, and rounding to whole arms adds a further bias.

**Plainly:** this design cannot test the law. Separating the two predictions needs galaxies whose boost varies
independently of their disc density: real rotation curves, not V and R_d inferred from light.

## Information (Narms read after the words; never a word)
- Primary fit (canonical, radial; 137 galaxies, 17 lower limits dropped, 2 with no R_d solution): beta = -0.154
  [-0.567, +0.329], s = +0.351 [-0.798, +1.410], residual 0.110 dex. Every bracket gives s +0.33 to +0.40 with
  intervals about 2.2 wide. Beta's interval contains 0, so the counted arms do not track the swing prediction m_H at all
  in this reconstruction.
- Median counted arms 2.0, against m_H 6.65 and m_L 5.49 (X dropped, so X = 1). Both predictions overshoot. The law's
  is closer, but X = 2 alone would halve either. G 33 (median N 2), M 92 (3), F 12 (3).
- The one-variable fit (log(N/m_H) on log b) gives slope -2.4, the confound the criteria warned of: N stays at 2-3 while
  m_H varies. It is not evidence for the law.

## Controls
K1 R_d solver 1.3e-14 (line 1e-6) PASS. **K2 FAIL** (above). K3 137 galaxies (line 60) PASS. MUTATE (nu (1 - L)): the
law case misses -1 (s = +0.587), CAUGHT, exit 1. But the halo case also fails in the mutant (+1.906), so the catch
shows the same design failure, not the mutant being singled out. Lean: `ARM2.lean` exit 0, `ARM2_MUTATE.lean`
(canonical claimed powered) exit 1.

## Where the arm question stands (ARM1 + ARM2)
Swing amplification overshoots the observed arms under both theories, as Hart+2018 found. The law's is always nearer
(about 20 % fewer arms), but X sets the overall level. Classes (ARM1) are too coarse. Photometry-only counted arms
(ARM2) cannot separate the boost from density. A decisive test needs counted arms on galaxies with measured rotation
curves and gas: SPARC overlaps Savchenko in only 4. THINGS / PHANGS-type samples with arm counts are the next place to
look. Not run.

## Not covered (as frozen)
Gas; real rotation curves; bulge shapes; dust; inclination; lower-limit galaxies.
