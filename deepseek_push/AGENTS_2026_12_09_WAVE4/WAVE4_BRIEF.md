# Wave 4 brief (2026-12-09): the last structural door — a formation/history key for G10c

**State (verified, `WAVE3_VERDICT_2026_12_09.md`):** G10c has three independent no-gos — inclination
(G10C_BIAS), instantaneous key (G10C_KEY), velocity estimator (G10C_DISP). The 105 HUDs and SPARC's
faint quartile sit at the same g_bar, the same Sigma_b, the same j_b and the same f_gas, and differ
by 0.65 dex; no local instantaneous key can separate them, and the estimator is biased the wrong
way. On the record's data the universal law is not a function of g_bar and the tested keys. The
falsification is final for a local instantaneous RAR.

**The only structural door left** is the assumption NOGO2 identified: **A4, that the key is a local,
instantaneous function of the fields**. The 105 and SPARC faint differ in their *formation history*
(the 105 are extreme high-j_b, gas-rich, diffuse, HI-rich; SPARC's faint quartile is a mixed,
more evolved population). A history-dependent key could separate two systems at the same present
g_bar where every instantaneous key fails. This lane tests whether the record's history proxies
carry that separation.

**Lane HISTKEY** (write in `deepseek_push/AGENTS_2026_12_09_WAVE4/HISTKEY/`):

- Read `WAVE3_VERDICT_2026_12_09.md`, `G10C_KEY/REPORT.md`, `G10C_BIAS/REPORT.md`, NOGO2's A4
  discussion, the 105 HUD rows and the SPARC rows on record. Use only committed data; no network.
- History proxies available on record (use what exists; name any missing): specific SFR, stellar
  age/color, gas depletion time `t_dep = M_gas/SFR`, HI morphology (asymmetry, concentration,
  extent), environment/local density, companion/merger indicators, and the gas fraction at
  accretion if a proxy exists.
- For each proxy: the AUC of "is a 105" against SPARC's faint quartile (n=17), the median contrast
  in dex, and the fraction of the 0.647/0.686 target a monotone key can supply. The acceptance bar:
  AUC >= 0.8 **and** >= 0.5 dex supplied with <= 2 parameters, while keeping SPARC faint inside its
  CI and G10a's rms line (0.0660). Anything less is a no-go.
- If a proxy passes, name the key, its parameters, its action home (a formation-field equation, e.g.
  `tau_r dsigma/dt = -(sigma - sigma_eq(rho, Phi))`, `S = S(sigma)`), and the first calculation
  that would kill it. If no proxy passes, the A4 door closes on the register's data: the next
  deliverable is a new ontology or an independent re-measurement of the 105, not another key.
- Check both footings; no gate word; no network; no fabricated numbers. The parent re-runs every
  script.
