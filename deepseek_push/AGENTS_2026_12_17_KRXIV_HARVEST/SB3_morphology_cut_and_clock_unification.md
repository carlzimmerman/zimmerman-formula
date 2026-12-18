# SB3 — the da Silva survivor is partly a morphology effect; a clock unification guess

Information only; no gate word. 2026-12-17, follows SB2 (same per-galaxy a0 values,
correlated-noise MAP+Laplace, 153 galaxies, 106 with finite Laplace curvature).

## Cuts on the surface-brightness slope (beta)

| fit | beta (per dex log Sigma_eff) | other | sigma_int |
|---|---|---|---|
| Sigma only | +0.120 +- 0.035 | | 0.176 |
| Hubble type T only | | -0.087 +- 0.027 per SD of T | 0.177 |
| Sigma + T | +0.080 +- 0.069 | -0.035 +- 0.052 per SD | 0.174 |
| Q=1 only (n 67) | +0.047 +- 0.047 | | 0.163 |
| Q=2 only (n 39) | +0.178 +- 0.043 | | 0.093 |
| Sigma + Q2 dummy | +0.102 +- 0.034 | -0.157 +- 0.056 (Q2 offset) | 0.161 |

- corr(log10 Sigma_eff, Hubble type T) = **-0.863**: the two variables are nearly the same
  variable in SPARC. The paper itself reports Q=1 beta = +0.08 +- 0.04 (their sample cuts), so
  the quality-flag dependence was known to them; our Q=1 gives +0.047 +- 0.047.
- After controlling T the Sigma slope is +0.08 +- 0.07 (not significant); after controlling
  Sigma the type slope is -0.04 +- 0.05. The data cannot say which of the two (or a common
  cause) drives it.

## Out-of-box unification guess

Both anomalies point the same way: **older / more quiescent / earlier-type systems have a
larger a0_eff**.
- GQS1 (groups): a0_eff = a0 exp(z(s_q)/2), exponent 1/2 exactly (4 beta ln10 = 0.4998 +- 0.034).
- da Silva (SPARC): a0_eff rises with Sigma_eff (equivalently with earlier Hubble type).

Guess: a0 is a clock quantity set at formation, a0_eff = kappa c sqrt(G rho_loc), where rho_loc
is larger for earlier-formed systems; the exponent 1/2 is the square root in a0 ~ sqrt(rho).
Testable form: a0_eff/a0 = (H(z_form)/H_Lambda)^p or (1+z_form)^{3p/2}; for z_form ~ 1-3 in a
matter era (1+z)^{3/2} = 2.8-8 -> 0.14-0.29 dex for p = 1/3. Needs galaxy ages/colours in
SPARC and a quiet (non-X-ray-selected) group sample to break the Sigma/type degeneracy.

## G10c check (out-of-box datum hunt)

AGC 114905 distance: still Hubble-flow only (76 +- 5 Mpc Leisman+2017; 78.7 +- 1.5 from the
systemic velocity, Mancera Pina+2024); no TRGB. Kroupa 2024 fits MOND with D = 68 +- 13 Mpc and
i = 15 +- 2 deg (face-on lopsidedness), i.e. still a model-dependent distance, not a datum.
So G10c remains datum-blocked (no 12th strict HUD distance found).
