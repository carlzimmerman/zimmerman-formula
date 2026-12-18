# P1 — the rigidity test: the SBeff slope survives with Υ and distance FIXED

Information only; no gate word; 2026-12-18. This is CL4 §7 P1 (`FULL_CLOSURE/CL4_clock_derivation_swing.md`)
run on data on disk. Script `p1_rigidity.py` (same likelihood, priors and noise models as the SB2
replication `sb_rep.py`; arXiv:2612.25635), data SPARC rotmod + master, 153 baseline galaxies.

## What changed vs SB2

SB2 fitted per galaxy a free a0 plus free Υd, Υb, Υg and a distance scale d (with priors), so the
fitted M/L and SBeff could co-vary. Here **Υd = 0.5, Υb = 0.7, Υg = 1 and the distance are fixed**
at the catalogue values; the only free parameters are log10 a0, the inclination (prior eInc) and
the noise parameters of the model. If the SBeff slope is an artefact of the fitted M/L/distance
freedom, it must now vanish.

## Result (hierarchical fit, same as SB2)

| noise model | SB2 (free Υ, d) | **P1 (fixed Υ, d)** | z |
|---|---|---|---|
| correlated GP | n=106, beta +0.120 ± 0.035, σ_int 0.176 | **n=112, beta +0.114 ± 0.034, σ_int 0.220** | 3.35 |
| independent | n=138, beta +0.138 ± 0.047, σ_int 0.369 | **n=141, beta +0.113 ± 0.040, σ_int 0.336** | 2.83 |
| error floor | n=84, beta +0.072 ± 0.050, σ_int 0.302 | **n=105, beta +0.053 ± 0.041, σ_int 0.276** | 1.29 |

Means log10 a0: −9.985 (corr), −10.016 (indep), −9.955 (floor), i.e. a0 = 9.6e-11 … 1.1e-10 m/s².

## Reading

The slope does not shrink when the M/L and distance freedom is removed: **+0.114 ± 0.034
(correlated, z 3.35)**, above CL4's 0.10-dex falsification line, and identical within errors to
the free-fit value. So the constant-a0 anomaly is **not** an estimator artefact from fitted M/L
or distance: the "estimator" readings are weakened, the anomaly's carrier must be real (a varying
a0 / new sector — CL4's C1/S1). The error-floor model is the weakest (+0.053 ± 0.041), as in SB2.

Caveats: Υ is fixed to the standard SPARC values (not taken from a colour-based external M/L);
the inclination is still free with its catalogue prior; the hierarchical sample differs slightly
per noise model (the s0 cut), as in SB2.

Files: `p1_rigidity.py`, `p1_rigidity_{independent,floor,correlated}.json` (summary + rows).
Reproduce: `python3 p1_rigidity.py correlated` (and `independent`, `floor`).

## Addendum — distance-method split (same P1 fits)

f_D legend (SPARC master, Note 2): 1 = Hubble-Flow, 2 = TRGB, 3 = Cepheids, 4 = Ursa Major
Cluster, 5 = Supernovae light-curve.

| f_D | meaning | correlated: n, beta | independent: n, beta |
|---|---|---|---|
| 1 | Hubble flow | 60, +0.125 +- 0.048 | 76, +0.075 +- 0.054 |
| 2 | TRGB | 27, +0.144 +- 0.068 | 34, +0.308 +- 0.107 |
| 4 | Ursa Major Cluster | 21, -0.040 +- 0.074 | 26, -0.100 +- 0.072 |

The slope is present among the TRGB-distance galaxies (so it is not a flow-distance artefact)
and reverses in Ursa Major (consistent with SB4's record-row UMa slope -0.083 +- 0.059).
Rows before the hierarchical s0 cut: f_D = 1: 83, 2: 39, 4: 26, 3: 3, 5: 2.
