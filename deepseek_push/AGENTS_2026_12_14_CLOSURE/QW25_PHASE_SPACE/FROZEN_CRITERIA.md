# QW25_PHASE_SPACE: does the satellite-quiescence lead (QW24 s_q) survive controlling for time since infall? (frozen before any script or number)

**Sample and pipeline.** QW24's sample and pipeline, unchanged (qw24.py, origin of the result 50f9e3f0bb):
- the qw18 groups via qw19 defs;
- 500 kpc aperture;
- gapper sigma with 3-sigma clipping;
- 50 Gaussian mocks for the N-bias, default_rng(21);
- deep-regime cut;
- residual r = log sigma - log sigma_formB - bias;
- controls log M_ap, (log M_ap)^2, N, log N;
- features standardised over all kept rows;
- pixel-jackknife SE.

**Infall-time proxy (projected phase space).** For each satellite tracer j (IS_SAT) kept in a group:
- Pi_j = (R_j / R_ap) x (|dv_j| / sigma_group), with R_ap = 500 kpc.
- This is the Noble et al. 2013 accretion-time proxy, with R_ap in place of R_200: low Pi means early (ancient) infall, high Pi means recent.
- Ancient zone: Pi_j <= 0.4. Recent zone: Pi_j > 1.0.

**Features.**
- s_q, as QW24 (weighted satellite quiescent fraction).
- Pibar, the WEIGHT-weighted mean Pi over the group's satellites.
- s_q_anc, the weighted quiescent fraction of ancient-zone satellites only (needs at least 1).
- s_q_rec, the same for recent-zone satellites (printed only).

**Tests, per footing.**
- **(a)** Regress r on the controls + z(s_q) + z(Pibar). Report s_q's coefficient, SE and z.
- **(b)** Regress r on the controls + z(s_q_anc), using only groups with at least 1 ancient satellite.
  - If fewer than 2,000 such groups, (b) is NO-DATA (the QW22 threshold).

**Words, per footing.**
- SURVIVES-PHASE-SPACE: (a) s_q z >= 5 and (b) s_q_anc z >= 5, both positive.
- ABSORBED: (a) s_q z < 2 and (b) z < 2 (or (b) NO-DATA).
- MIXED: otherwise.
- If (b) is NO-DATA, the word is graded on (a) alone, with the suffix "(a only)".

**Controls.**
- **K0.** F4 must reproduce QW21 exactly: +0.0655 / 0.0023 / +28.42 / n 9854 (canonical), as in QW24. If K0 fails, the word is VOID.
- **K1.** Permute z(s_q_anc) 200 times with default_rng(25) inside test (b): z >= 5 in 0/200 and z >= 3 in at most 10/200. If K1 fails, the word is VOID.
- **T1 twin (must bite).** Replace r with r - b_sq * z(s_q) + 0.0730 * z(Pibar), where b_sq is s_q's coefficient from the QW24-style fit (controls + z(s_q)). The signal then lives only in phase space. Test (a) on the twin must give |s_q z| < 2 and Pibar z >= 5. If not, the word is VOID: the method cannot tell phase space from quiescence.

**Printed only.**
- Pibar's own coefficient in (a).
- s_q_rec in the recent zone (controls + z(s_q_rec)).
- The Spearman correlation of s_q with Pibar.
- The counts per zone.

**Reading.**
- The two footings differ only by a constant in r, so they may agree to all digits. That is reported as it is, never pooled.
- Information only. Adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
