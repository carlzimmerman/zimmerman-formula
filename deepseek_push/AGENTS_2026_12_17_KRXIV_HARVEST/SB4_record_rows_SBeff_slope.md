# SB4 — the record's own SPARC rows carry the same surface-brightness slope (+0.122 +- 0.033)

Information only; no gate word. 2026-12-17.

Data: `data_v3.json` (QW11 pinned), SPARC rows, both footings (153 each, one row per galaxy;
R = M_obs/M_B, yN = g_bar/a0). Implied a0 per row: a0_eff/a0 = R^2(1+yN) - yN (SB1).
The X vector has lSig = log10 Sigma_b (baryonic surface density), not SBeff; SBeff, T,
MHI, L[3.6] come from the SPARC master table (same names).

## Slopes of log10(a0_eff/a0) (canonical; alt identical)

| regressor | slope | z | corr |
|---|---|---|---|
| log10 SBeff | **+0.1220 +- 0.0326** | +3.7 | +0.291 |
| Hubble type T | **-0.0293 +- 0.0088** | -3.4 | -0.263 |
| gas fraction fg | -0.218 +- 0.095 | -2.3 | -0.183 |
| log10 (MHI / L[3.6]) | -0.107 +- 0.040 | -2.7 | -0.212 |
| log10 Sigma_b (lSig) | +0.073 +- 0.065 | +1.1 | +0.091 |
| log10 L[3.6] | +0.041 +- 0.022 | +1.9 | +0.151 |

Alt footing: beta(SBeff) = +0.1215 +- 0.0326; T = -0.0292 +- 0.0087.
Joint SBeff + T: SBeff +0.102 +- 0.063, T -0.006 +- 0.017.
Joint SBeff + T + log fg: SBeff +0.113 +- 0.067, T -0.008 +- 0.017, log fg +0.047 +- 0.111.

## Reading

- The record's own rows give da Silva's number: +0.122 +- 0.033 (SB2 replication: +0.120 +-
  0.035; paper: +0.15 +- 0.03). SB1's weaker +0.073 was the wrong variable (Sigma_b, baryonic
  surface density) — the stellar effective brightness SBeff is the correlated one.
- Direction: a0_eff is larger in gas-poor, early-type, high-SBeff galaxies; smaller in
  gas-rich late types. Same direction as GQS1 (quiescent-rich groups -> a0_eff = a0 exp(z/2),
  exponent 1/2). Both anomalies say "older/quiescent/gas-poor systems have larger a0_eff".
- Constant-a0 is a 3.7-sigma problem in the record's own table, independent of any noise model.
- Gas-rich split (M/L check): fg > 0.5 (gas-dominated, n 70) slope +0.190 +- 0.075 (z +2.5);
  fg < 0.2 (star-rich, n 36) +0.269 +- 0.141 (z +1.9); 0.2-0.5 (n 47) +0.010 +- 0.071. The slope
  is present in the gas-dominated subset too, so an M/L gradient cannot be its whole cause
  (matches the paper's statement).
- No gate row carries this term today. An age/colour proxy is not on disk; fg and T point the
  same way and are collinear with SBeff.

## Controls on the record rows

- + log10 D: SBeff +0.136 +- 0.035, logD -0.073 +- 0.061 (n.s.).
- + Inc: SBeff +0.119 +- 0.033, Inc +0.0011 +- 0.0015 (n.s.).
- + logD + Inc + T: SBeff +0.087 +- 0.064, logD -0.096 +- 0.068, T -0.016 +- 0.019 (all n.s.).
- By distance method: Hubble flow (fD 1, n 83) +0.155 +- 0.041; TRGB (fD 2, n 39) +0.147 +- 0.089;
  Ursa Major cluster (fD 4, n 26) -0.083 +- 0.059 (the one dense-environment subsample, sign
  reversed, not significant).
- By quality: Q=1 (n 93) +0.096 +- 0.038; Q=2 (n 60) +0.129 +- 0.059 (record rows; SB2's
  correlated-noise per-galaxy Q=1 gave +0.047 +- 0.047).
