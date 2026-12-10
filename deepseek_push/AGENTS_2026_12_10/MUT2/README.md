# MUT2 — the full symbolic Lagrangian brute force

**Verdict: no PASS (15 / 0 / 2 / 0). The best valid action reads 12 / 3 / 2 / 0 on each footing**
(12 PASSES, 3 FAILS — G0b, G10c, G11a — and 2 NOT DECIDED — G15, G16), **beating form B
(10 / 5 / 2 / 0) by two gates**: G2 (the seven DR4 wide-binary bins) and G13a (the cluster outer
shear). The word is BEATS FORM B (carried): G0a, the body-keyed screen's covariant writing, is
carried from the record.

- Full statement, gate table, binding gates, first kills and the no-go: **`REPORT.md`**.
- Criteria written before any code: `FROZEN_CRITERIA.md`; the three departures (null cap, the
  `env` provisional rule and its fix, the chameleon route): `DEPARTURES.md`.
- The action: khronon-QUMOND carrier + a body-keyed smooth screen S = 1 - exp(-x^2/2),
  x = r / (0.0614 pc) (12.6 kAU) + a chameleon chi with V = mu^2/2 (chi-chi0)^2 + lam/4 chi^4,
  beta = 1.2247, m = 0.4 /Mpc, rho_c = 1e-24 kg/m^3, p_s = 2, and the cluster ESD derived from the
  static Yukawa solution. N_fit 4.

## Re-run

```bash
python3 -u mut2_selftest.py            # controls (form B, MUT1's member, bins/S4/EXT, Solver, tex charge, G10c)
python3 -u mut2_pysr.py                # PySR proposals -> pysr_proposals.json
python3 -u mut2_search.py --workers 10 # the GA; writes mut2_main.json / mut2_main.out
python3 -u mut2_finalize.py            # re-grade the stored candidates under the env rule -> mut2_final.json
python3 -u mut2_charge_ga.py           # the chameleon scan + the full card -> charge_ga.json
python3 -u mut2_final_select.py        # the best valid member -> mut2_final.json
python3 -u mut2_report.py              # REPORT.md
python3 -u mut2_regrade.py member_chameleon_best.json
lean MUT2.lean && ! lean MUT2_MUTATE.lean
```

`mut2_main.json` keeps the raw pool (the run before the D2 env correction); `mut2_final.json`
keeps the corrected best. Footings are never pooled. kappa = 1/2 and 5.41 FITTED. Adopts nothing;
changes no gate word; no network.
