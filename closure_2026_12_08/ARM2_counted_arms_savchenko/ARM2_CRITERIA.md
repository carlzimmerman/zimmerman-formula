# ARM2: do counted spiral arms follow the law's boost? (criteria, frozen before any arm count is read)

Owner, 2026-12-08, in chat: "Yes, download it" (Savchenko+2020, VizieR J/MNRAS/493/390, tables 1 and 2, 34 KB, in
`real_research/data/savchenko2020/`), then "Yes, freeze ARM2". ARM1 (778b813fb5) was UNPOWERED on S4G arm classes;
only 4 of Savchenko's 155 galaxies are in SPARC, so ARM2 builds the swing-amplification inputs from Savchenko's own
photometry. **No arm count (Narms, Typearms, pitch, arm widths) has been read**; only table 1's columns and the
galaxy names / positions were opened. Kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.

## The idea: an X-free test
Swing amplification gives m = kappa^2 R / (2 pi G Sigma_d X). X (the preferred-wavelength factor, 1 to 2) and any
overall mass-to-light scale move every galaxy by the same factor, which is what made ARM1's hits depend on X as much
as on the theory. The law changes m galaxy by galaxy: m_L = m_H / b, b = nu (1 + L) (radial waves), and b is larger
in low-acceleration discs. So fit, over galaxies,

    log N_arms = alpha + beta log m_H + s log b

Halo (LCDM): beta = 1, **s = 0**. Law: beta = 1, **s = -1**. Alpha absorbs X and the overall scale. Fitting beta
jointly guards against a confound (low-density discs have both large m_H and large b, so arm counts that grow more
slowly than m_H would fake s < 0 in a one-variable fit).

## Inputs per galaxy (table 1 only; R = 2.2 R_d)
- L_r from rMAG (M_sun,r = 4.65). M_* = Upsilon_r L_r, log Upsilon_r = -0.306 + 1.097 (g - r) (Bell+2003).
  Disc mass M_d = f_d M_*; the rest a central point bulge.
- R_d from the exponential disc through the total magnitude and the 25 mag/arcsec^2 isophote:
  25 = mu_0 + 1.0857 r25 / R_d with rmag = mu_0 - 2.5 log10(2 pi R_d^2) (arcsec; r25 in arcmin x 60; Scale for kpc).
  Galaxies with no solution are dropped (counted).
- V (flat) from the empirical baryonic Tully-Fisher relation M_b = 47 V^4 Msun (km/s)^-4 (McGaugh 2012), M_b =
  M_* (1 + f_g). It is an observed relation, so both theories must reproduce it. kappa^2 = 2 V^2 / R^2.
- Sigma_d(R) = M_d / (2 pi R_d^2) e^-2.2. m_H = kappa^2 R / (2 pi G Sigma_d) (X dropped: it sits in alpha).
- g_N(R) = Freeman exponential disc (M_d, R_d) + G (1 - f_d) M_* / R^2; gas not in g_N (stated). y = g_N / a0,
  a0 = 9.3603e-11 (canonical) and 1.1312e-10 (alt). b = nu (1 + L) primary, nu (across) as a bracket.
- Primary f_d = 0.85, f_g = 0.25, Upsilon as Bell. Brackets: f_d 0.7 / 1.0; f_g 0.1 / 0.5; log Upsilon +-0.15.
- Galaxies whose Narms carries a ">=" flag are dropped from the fit (counted; their flag is read only to drop them,
  in the same pass that reads Narms, after stage 1).

## Stage 1: power, before Narms is read
On the galaxies that pass, the forecast error of s from the design matrix alone, with an assumed residual scatter of
0.20 dex in log N (stated, not fitted): sigma_s = 0.20 sqrt[(X^T X)^-1]_ss. **If sigma_s > 0.35 on either footing
(primary inputs): UNPOWERED**, and Narms is then read and the fit printed as information only. (n counted on all 155,
before the limit flags are known; the post-read fit reports its own n.)

## Stage 2: words (only if powered)
Bootstrap over galaxies (10,000, seed 20261208); s and beta with 2.5 / 97.5 percentiles, every bracket, both footings.
- **LAW PREFERRED**: the interval of s contains -1 and excludes 0, and beta's interval excludes 0, in every bracket and
  both footings.
- **HALO PREFERRED**: the interval of s contains 0 and excludes -1, beta's excludes 0, in every bracket and both footings.
- **NO WORD**: otherwise (including beta's interval reaching 0: arms do not follow swing amplification here).
- Beside: the realised residual scatter and sigma_s; the across-g bracket; the one-variable fit (log(N/m_H) on log b);
  the medians of N, m_H, m_L; the G / M / F classes against m_H and m_L.

## Controls
- K1: the R_d solver returns R_d to 1e-6 for a synthetic exponential disc of known mu_0, R_d.
- K2: synthetic arm counts drawn as N = round(c m_H / b) with 0.2 dex scatter (seed 1): the fit must return s within
  0.3 of -1; drawn as round(c m_H): s within 0.3 of 0 (power and fitter checked on the real design).
- K3: at least 60 galaxies in the fit, else NOT EVALUABLE.
- MUTATE (`arm2.py --mutate`, separate outputs): b = nu (1 - L): K2's law case must miss -1 by more than 0.3 -> exit 1.
  (if it does not, the mutant is reported NOT CAUGHT.)

## By-hand expectation (before any number)
b ranges about 1.1 to 1.6 in spirals of this mass; sd(log b) about 0.04 to 0.06 and log m_H correlates with log b, so
sigma_s may land near 0.3 to 0.5: UNPOWERED is about as likely as a word. If powered, I do not know which way it goes.

## Lean
`decide` on integer instances: sigma_s x 1000 against 350; the bracket ends of s x 1000 against 0 and -1000; a MUTATE
file that must fail.

## Not covered (stated)
Gas in Sigma_d and g_N; real rotation curves (V from the BTFR); bulge shapes; dust; inclination; galaxies with only a
lower limit on their arm count; the screened theory's local terms (inert here).
