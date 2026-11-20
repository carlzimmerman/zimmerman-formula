# CSA1 amendment A3 (2026-11-19 20:42, before any B5 refit number)

Kappa = 1/2 FITTED; X = 5.41 FITTED; not theory closed.

- The frozen criteria reused F1A's footing-tied form B fits (B5) as is. Those were made with the path-dependent nuisance
  warm start that A2 removed, and stage 1 showed that procedure can sit about 7 chi2 above the optimum. Comparing B5 as
  recorded with L6P would charge form B for an optimiser artefact.
- Change: B5c (canonical) and B5a (alt) are refit with the A2 procedure (deterministic nuisance profile, Nelder-Mead,
  frozen steps, maxfev 350), five free numbers (omega_b, X, lnA, n_s, tau), h = f1a.footing_h(foot, omega_b, omega_c)
  (a0 and kappa = 1/2 fixed), each starting from F1A's best fit of that footing. F1A's recorded B5 chi2 are reported
  alongside. Run after the late-time stage.
