# CL1 — clock/anomaly evidence, formulas, and Lean certificate (2026-12-18)

Information only; no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## Evidence (all in the record's own rows, QW11 pinned data_v3.json, both footings)

Implied a0 per SPARC row: a0_eff/a0 = R^2(1+yN) - yN (SB1; proved as an identity in CL1.lean).

| observable (slope of log10(a0_eff/a0)) | slope | z |
|---|---|---|
| log10 SBeff (stellar effective SB) | **+0.1220 +- 0.0326** | +3.7 |
| Hubble type T | -0.0293 +- 0.0088 | -3.3 |
| gas fraction fg | -0.218 +- 0.095 | -2.3 |
| log10 (MHI / L[3.6]) | -0.1073 +- 0.0403 | -2.7 |
| log10 Sigma_b (lSig) | +0.0728 +- 0.0649 | +1.1 (n.s.) |
| B-V (RC3, n 87) | +0.340 +- 0.172 | +2.0 |

Quartiles of log10 SBeff (means 1.16 / 1.66 / 2.42 / 3.08): mean a0_eff/a0 = 0.665 / 1.031 /
1.053 / 1.190 — monotone rise. At mean SBeff the zero point is 0.960 a0 (n.s. from 1).
Controls: +logD+Inc+T leaves SBeff +0.087 +- 0.064 (all n.s.); gas-rich (fg>0.5) +0.190 +-
0.075; Q=1 +0.096 +- 0.038; Ursa Major (fD 4) -0.083 +- 0.059 (n.s.); joint SBeff+T: 0.102 +-
0.063, T -0.006 +- 0.017.
Independent re-implementation (SB2, 153 SPARC curves, MAP+Laplace, correlated noise):
sigma_int 0.176 dex (paper 0.19), beta +0.120 +- 0.035 (paper +0.15 +- 0.03); independent-noise
sigma_int 0.369 (paper 0.41). GQS1 Diag 4: exponent 4 beta ln10 = 0.49984 +- 0.03417 = 1/2.

## Formulas (candidates, recorded not adopted)

- **F1 (SPARC rows, empirical second argument):**
  log10(a0_eff/a0) = -0.0175 + 0.1220 * (log10 SBeff - 2.0741),
  i.e. a0_eff = 0.960 a0 * (SBeff / 118.6 L_sun pc^-2)^0.122.
- **F2 (GQS1):** a0_eff = a0 * exp(z(s_q)/2)  (4 beta ln10 = 0.49984 +- 0.03417).
- **F3 (clock reading of the 1/2):** if a0 = kappa c sqrt(G rho) and rho_loc = rho_Lambda *
  exp(z), then a0_eff = a0 * exp(z/2) because sqrt(exp z) = exp(z/2); equivalently
  a0_eff^2 = a0^2 * exp(z). Certified as identities (exp_half_sq, sqrt_local, a0_local_density).
- **F4 (conjecture, not testable yet):** both anomalies say older / quiescent / gas-poor is
  larger a0_eff; a formation-epoch variable could carry both (F1 and F2 are two projections of
  one hidden variable).

## Lean certificate (CL1.lean, 32 theorems; CL1_MUTATE.lean negates every one)

Build: `python3 clock_build.py` (writes CL1.lean + CL1_MUTATE.lean from clock_facts.json,
compiles with `lake env lean` in fable_independent_2026/lean_2026, reads every #print axioms).
Result: CL1.lean exit 0; 32/32 theorem lines depend only on {propext, Classical.choice,
Quot.sound}; 0 sorry; CL1_MUTATE.lean exit 1 with 32 errors (every theorem fails).

Certified: the implied-a0 identity; (exp(z/2))^2 = exp z; log(a0 exp(z/2)) = log a0 + z/2;
sqrt(exp z) = exp(z/2); kappa c sqrt(G rho exp z) = kappa c sqrt(G rho) exp(z/2);
4*(1/(8 ln 10))*ln 10 = 1/2; and the numerical inequalities on the quoted slopes/z-values.
NOT certified: the physics — that the anomaly is real, that a0 is a clock quantity, that the
fits are right. Those are data statements from SB2/SB4/SB5 and GQS1 Diag 4.
