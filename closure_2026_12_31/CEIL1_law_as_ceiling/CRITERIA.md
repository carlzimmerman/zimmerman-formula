# CEIL1: is the law a ceiling? Criteria, frozen before any run

Question. The idea "the extra gravity is a cold field whose core surface density
has a ceiling, a0 = 2 pi G Sigma0" says no galaxy sits above the law beyond its
errors; galaxies below are allowed. In the deep regime the residuals of
whole galaxies about the law should then lean below (negative skew), or at least
show no excess tail above.

Data. SPARC (Lelli et al. 2016) rotmod files and table 1, in the repo.
Cuts: Q < 3, Inc >= 30 deg. M/L 0.5 (disc), 0.7 (bulge), gas 1.0.
Law: g = gN nu(gN/a0), nu(y) = 1/2 + sqrt(1/4 + 1/y).
Two footings, never pooled: a0 = 0.94e-10 and a0 = 1.13e-10 m/s^2.

Deep points: gN < 0.1 a0. A galaxy enters with >= 3 deep points.
Galaxy residual r_i = mean over its deep points of log10(g_obs) - log10(g_law).
Galaxy error s_i, in quadrature:
  velocity:      (2 errV/Vobs / ln10), averaged in quadrature over points, / sqrt(n)
  distance:      e_D/D / ln10           (deep regime: residual shifts by -dlogD)
  inclination:   2 cot(i) e_i[rad] / ln10
  M/L:           0.5 * 0.1 dex * (mean stellar share of Vbar^2)
z_i = (r_i - median(r)) / s_i.

Statistic. gamma = sample skewness of z_i. Tail counts n_up3, n_dn3: galaxies with
z > +3 and z < -3.
Null: 20,000 sets of N standard normals, same N; gamma percentiles from them.
Power check (must bite before the verdict counts): add a one-sided deficit,
half-normal with sigma 0.15 dex, to each galaxy of a normal mock with the real s_i;
the median gamma of 2,000 such mocks must lie below the null's 2.5th percentile.
If it does not, the test has no power and the verdict is NOT DECIDED.

Verdict, per footing:
  REFUTED   if gamma > null 97.5th percentile, or (n_up3 >= 3 and n_up3 > 3 n_dn3).
  SUPPORTED if gamma < null 2.5th percentile and n_dn3 > n_up3.
  NOT DECIDED otherwise; then report the intrinsic scatter left after errors.
Both footings must agree for a word; else NOT DECIDED.

Limits stated now: Gaussian null; galaxy-level errors taken from the catalogue as
given; SPARC holds few galaxies of the ultra-diffuse kind, so a pass here does not
test requirement 2. Information only; adopts nothing.
