# MWD1 DEPARTURES (append only)

## Choices made at freezing, chosen without the owner, for his review (2026-12-03)

The draft (PREREG_DRAFT.md design B) left these open. The coordinating session's rule (decision 2026-12-03c) was to
take the more conservative option. Each is written into FROZEN_CRITERIA.md (sha256 44fc61c4...afaf), and each can be
reversed only by the owner, before the data are scored.

- **C1.** Only Zhang+23's parameter files are fetched (14.7 GB), not the covariance files (26 GB): `stellar_params_err`
  gives the parallax error. The draft's 41 GB is the ceiling, not the amount.
- **C2.** The giant colour cut is BP-RP >= 1.0 (the draft said "a colour cut" with no value). It is applied in the
  query and again in the sample.
- **C3.** The query keeps `logg < 3.0 OR logg IS NULL`, so that the Zhang-logg bracket can be built from the same
  rows. The primary cut stays DR4 logg 0-2.2, as the draft says.
- **C4.** The cross-match is positional (DR4 propagated to J2016.0, 0.5 arcsec, nearest unique), not by
  `dr3_neighbourhood`. Two reasons:
  - the draft's GO line says "no other table";
  - Zhang+23 publishes DR3 ra and dec.
- **C5.** Zhang parallax S/N >= 5 (distance errors up to 20 %). The draft set no S/N limit; SB1 had none.
- **C6.** SB1's [alpha/Fe] < 0.12 thin-disc cut is replaced by Zhang [Fe/H] >= -0.6, because DR4 XP has no alpha.
  It admits some thick-disc stars, which have larger dispersions, so the asymmetric-drift correction is larger.
- **C7.** No astrometric quality cut (no RUWE limit), as SB1 Amendment A2.4.
- **C8.** G2 is the weaker mock (a Gaussian velocity ellipsoid with a Jeans-consistent mean), because agama is not
  installed and nothing is installed tonight. Its fixed parameters: sigma_R 35 km/s at R0 with a 20 kpc scale;
  sigma_phi^2 / sigma_R^2 0.5; sigma_z / sigma_R 0.6.
- **C9.** No DR3 data are fetched. The rehearsal is R1, a code-path rehearsal reproducing SB1's DR4 curve from SB1's
  own input.
