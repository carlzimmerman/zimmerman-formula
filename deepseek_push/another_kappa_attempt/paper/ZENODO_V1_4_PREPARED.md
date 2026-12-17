# Flagship v1.4 — DEPOSITED 2026-12-17: DOI 10.5281/zenodo.25335910 (receipt FLAGSHIP_record_v1_4.json)

Status: **prepared only.** Nothing has been sent to Zenodo. Depositing needs Carl's go-ahead, recorded
in a committed decision file that names the flagship, 1.4 and Zenodo (the v1.2 decision file does not
pass the gate).

- Record to update: kappa-half flagship, deposition 25331606 (DOI 10.5281/zenodo.25331606),
  concept 10.5281/zenodo.25331605. Published as a **new version**; v1.2 stays as published.
- Files: `kappa_half_flagship_2026.pdf` (21 pages) and `kappa_half_flagship_archive_2026.zip`
  (rebuilt by the script from committed files: paper source, figure script, README, this kit's
  script and metadata, figures, and every top-level lane file incl. K9-K11 and the eight Lean files).
- Metadata: `FLAGSHIP_v1_4.zenodo.json` (v1.2's metadata, version 1.4, version note added,
  37 Lean theorems / nine scripts, K9 result in the summary). Publication date set at deposit.
- Script: `FLAGSHIP_publish_v1_4.py --decision <file> --check | --publish`. Gates: decision committed
  and names flagship/1.4/Zenodo; every deposit file committed at HEAD as on disk; tex says version
  1.4; v1.2 receipt present and v1.4 receipt absent; no home path or repository URL in any archived
  file. On publish: newversion of 25331606, delete the carried v1.2 files, upload, read back md5s,
  then publish; receipt `FLAGSHIP_record_v1_4.json`.

## Why a new version

The published v1.2 PDF gives the public repository URL in Section 1 (definition of "the record").
v1.4 removes it, and adds K9 (exact nonlinear J_x law: kappa_Jx = 8 sqrt(2461)/(435 sqrt(pi)) =
0.5147325, not 1/2), K10 (tail dominance) and K11 (corrected falsifier ladder, a0 precision forecast).
Checked independently before preparing: kappa_Jx = 0.5147325 (+29,465 ppm; Z = 184/243,
<y> = 145/92, <y^2> = 214/69), and 37 Lean theorems across the eight libraries.

The derivation's inputs (TVP-1, TVP-T, TVP-3), the gate card (11 PASS / 4 FAILS / 2 NOT DECIDED)
and the frozen v3s status (kappa = 1/2 FITTED) are unchanged; footings never pooled.
