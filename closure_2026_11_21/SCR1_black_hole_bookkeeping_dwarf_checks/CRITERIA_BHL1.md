# BHL1 (scratch, not a record lane): does the a0 law's fit depend on central black-hole mass?

Written 2026-11-21 before any residual or correlation is computed. Only the catalogue columns and the
match count may be looked at before this file is hashed.

Question (owner, 2026-11-21): is gap 3 (building the standing halo) powered by the central black hole?

Data
- SPARC (Lelli+2016): real_research/data/SPARC_Lelli2016c.mrt + rotmod files (175 galaxies).
- Black holes: van den Bosch 2016 compilation, BHcompilation.fits (sha256 119d720c...), MBH = log10 Msun,
  UPPERLIMIT flag. Distances rescaled to SPARC's distance: MBH scales as D.
- Match: by position within 60 arcsec (SPARC positions table), name check printed.

Law and footings
- g = [gN + sqrt(gN^2 + 4 gN a0)] / 2, a0 = 9.3603e-11 (canonical) and 1.1312e-10 (alt), never pooled.
- Fixed Upsilon_disk = 0.5, Upsilon_bulge = 0.7, gas 1.0 (Vgas already includes helium in SPARC).
- Points: all rotmod points of galaxies with Q <= 2 and Inc >= 30 deg; matched galaxies failing the cuts are
  reported but not used in the statistic.

Per-galaxy statistics
- R_law = median over points of log10(g_obs) - log10(g_law).
- E ratio = 0.1 MBH c^2 / (27.27 Mb Vflat^2) (PAY1's same-profile cost) and with 10.04 (PAY1 history lower bound).
  Mb = 0.5 L[3.6] + 1.33 MHI (a bulge-blind baryon mass; stated as such).

Test (measured masses only; upper limits listed separately)
- T1: Spearman rho between R_law and log10(MBH / Mb), each footing.
- T2: the same against log10 MBH.
- Black holes power the halo predicts rho > 0: more black hole per baryon, more extra gravity than the law.
- Words: "BLACK HOLES SHOW" if rho > 0 with p < 0.05 on both footings for T1;
  "NO BLACK-HOLE SIGNAL" if |rho| small and p >= 0.05 on both;
  "OPPOSITE SIGN" if rho < 0 with p < 0.05 on both; otherwise "MIXED".
  With fewer than 8 matched galaxies passing cuts: "NO POWER", whatever rho says.
- Energy: fraction of matched galaxies (measured and upper limits) whose E ratio >= 1 at the 27.27 cost.
  "BLACK HOLES CANNOT PAY" if any galaxy that follows the law (|R_law| < 0.1 dex) has an upper limit with
  E ratio < 0.1.

Known answers (method checks, before the statistic)
- K1: the law on the whole SPARC cut sample gives median R_law within 0.1 dex of 0 on both footings.
- K2: the Milky Way is not in SPARC; it must not match.
- K3: a shuffled-MBH control gives |rho| that is not systematically large (report the mean |rho| over 1000 shuffles).
