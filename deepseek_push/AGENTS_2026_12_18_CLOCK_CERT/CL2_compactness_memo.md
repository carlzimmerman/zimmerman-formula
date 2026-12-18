# CL2 — what carries the second argument: compactness at fixed mass (record rows)

Information only; no gate word. 2026-12-18. Data: QW11 pinned data_v3.json, SPARC rows (153,
canonical; alt identical to 4 dp), a0_eff/a0 = R^2(1+yN) - yN.

## Numbers

| regression of log10(a0_eff/a0) | slopes | sd resid |
|---|---|---|
| log SBeff + log Mb | **SBeff +0.2181 +- 0.0539 (z 4.0)**; log Mb -0.0965 +- 0.0434 (z -2.2) | 0.300 |
| log yN + log SBeff | log yN -0.0726 +- 0.0737 (n.s.); SBeff +0.1423 +- 0.0386 (z 3.7) | 0.304 |
| log yN alone | +0.0728 +- 0.0649 (n.s.) | 0.318 |
| log Mb alone | +0.0443 +- 0.0272 (z 1.6) | 0.316 |

By stellar-mass quartile (means of log10 a0_eff/a0): -0.041 / -0.047 / -0.012 / +0.023 — flat.
By SBeff quartile (mean a0_eff/a0): 0.665 / 1.031 / 1.053 / 1.190.
corr(log SBeff, log Mb) = 0.802; corr(log yN, log SBeff) = 0.535.

Reading: at fixed stellar mass the compact (high-SBeff) systems carry the larger a0_eff; mass
itself does not, and the acceleration scale yN does not either (its slope changes sign when
SBeff is in). Same family as type T (-0.029 +- 0.009), gas fraction (-0.218 +- 0.095) and
B-V (+0.34 +- 0.17). "Compactness at fixed mass" = the same direction as "older / quiescent".

## Mechanisms screened (wrong sign or already excluded)

- external field effect: lowers the boost in a denser environment; the low-SBeff dwarfs are the
  least clustered, so EFE predicts the opposite sign (and the 2612.25635 mock test excludes a
  per-galaxy EFE as the carrier).
- stellar M/L gradient: gas-dominated subset (fg>0.5) keeps the slope (+0.190 +- 0.075).
- interpolation-function shape: simple / McGaugh / standard give beta 0.15 / 0.15 / 0.17 in
  2612.25635 (no cancellation).
- mass or acceleration scale: n.s. slopes above.

## Still standing

- **nonlocal kernel / finite-source smoothing** (K-AQUAL form B is local; a nonlocal kernel
  responds to source geometry, diffuse -> weaker): would need the record's kernel evaluated on
  finite-thickness disks as a function of Sigma.
- **formation-state ("clock") second argument**: compact/early-type/gas-poor/red = formed
  earlier; GQS1 says the same (quiescent satellites -> a0_eff = a0 exp(z/2)). One hidden
  variable remains the parsimonious reading.

## Numerology recorded, not a derivation

- GQS1 exponent 4 beta ln 10 = 0.49984 +- 0.03417: kappa = 1/2 within 0.01 sigma.
- SPARC slope 0.1220 +- 0.0326 per dex vs 1/8 = 0.125 (0.09 sigma); vs kappa/4. A coincidence
  of two numbers until a mechanism produces it.
