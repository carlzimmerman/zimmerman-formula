# QW10_HI_ARCHIVE — DEPARTURES

D1-D14. Each departure is stated with what it changes and what it does not. Nothing here adopts anything or
moves a gate word.

**D1 — WAVE5.md is not in the 2026-12-11 wave folder.** The task named
`qwen_4_push/AGENTS_2026_12_11/WAVE5.md`; that path does not exist. The wave-5 brief lives at
`qwen_4_push/AGENTS_2026_12_12/WAVE5.md` (commit 6dfecff195). Its rules are identical to BRIEF.md's and its
termination line is the 2026-12-12 one used on every deliverable here. No rule was invented.

**D2 — Gault+2021 is an eleven-cube paper, not twelve, and the twelfth target is named.** UDL1's census row
says "12 HUDs"; the paper source on disk prints 12 rows in its observation table and then states: "We note that
we were unable to recover an image of AGC 198596, and thus exclude it from our analysis. One of the three C
configuration observations of this source was corrupted and unusable, and the other two observations had
extreme RFI, such that over 60 % of the data had to be flagged in both observations." The paper's own text
says "our 11 sources"; its inclination and HI-properties tables hold 11 rows; the public archive holds 11
cubes. **AGC 198596 is Gault+2021's twelfth target, and it has no reduced product anywhere in the archive.**
This closes QW9's open step O2 and does not change any count.

**D3 — the Gault+2021 paper source and figure set are on disk but untracked.** `raw/2101.01753/VLAHUDs.tex`
and its figures sit under a gitignored `raw/` directory (sha256 b62246ed…). They are treated as **provenance
only**: no paper number enters a graded value (criteria section 4). The paper does not tabulate circular
speeds at measured radii, so it cannot satisfy A4 on its own.

**D4 — the three LITTLE THINGS cubes are SPARC controls, not HUDs.** DDO 154, DDO 168 and DDO 87
(`raw/lt/*_NA_ICL001.FITS`, 434-456 MB each, NAXIS 4) sit inside RHC1's raw directory. Positions are 2.4-38
degrees from the nearest HUD of the 105 (minimum separation 8,537 arcsec); RHC1's own AVAILABILITY table lists
them as SPARC K2 controls. They fail A1 and add nothing.

**D5 — the lane's cube extraction is cruder than the record's 3-D forward model, and is informational.** The
frozen method (criteria section 6) is a first-moment ring fit, not FMX1/RHC1's 3-D tilted-ring forward model.
Its outputs show the expected biases and are reported as they are, not tuned: i_morph runs high (36-90 deg where
the kinematic i is 19-66 deg; AGC 238764's moment-0 q = 0.03 gives i_morph = 90 deg), several curves contain a
sign/mid-curve flip (AGC 749251, 749290), and the Gault AGC 114905 cube gives 1-9 km/s (the record's C+D cubes
0-4, the line-subtracted cube 6-29) where the record's 3-D fit gives ~23 km/s. The primary reading therefore
keeps the record's committed kinematic fits (FMX1 v5b) as D10c's measured i, and the extraction-based variants
(R1-cube, R1-morph) are printed as information only. This is a limit of the extractor, not a finding against
the record.

**D6 — AGC 114905 has six cube files on disk, not one.** `A114905.cube.fits` (Gault), `agc114905_CD.cube.fits`
and `agc114905_CD12.cube.fits` (CUBE_CD), `agc114905_C2.cube.fits` and `agc114905_CD.cube.fits` (RAW_CUBE), and
`agc114905_CD_linesubtracted.cube.fits` (void run). All are the same object and its reductions; each is printed
in the extraction table, and the object is counted once as the D10c companion row.

**D7 — 34 spectral FITS cubes were classified; most are not HI and none is a hidden HUD.** The non-HUD
spectral cubes are: NGC 5557's tidal-dwarf cube and moment maps (3 files), the two HALOGAS/WHISP NGC 5023/UGC
8286 cubes (3 files), seven ALMA high-redshift cubes (VUDS COSMOS), the six AGC 114905 reductions, and one
CASA test cube. Each fails A1 and is listed with its OBJECT. The 152 three-axis products without a spectral
axis (143 Legacy DR10 optical cut-outs, STOKES planes, astropy test data) are inert by construction.

**D8 — `astra_goal_2026_11_05/` is 3.7 GB and only its text was read.** 3,359 files: 2,437 text files read
(86 + 230 + 2,437 + 6,675 = 9,428 text files across the four corpora); 922 binary/checkpoint/sqlite/pyc files
were classified and skipped. This is a stated search limit: a binary checkpoint cannot carry a tabulated HI
rotation curve, but the skip is printed rather than hidden.

**D9 — the astra-spawn measurement corpus is work orders, not results.** 6,722 files; AGC 114905 appears in 330
of them (all 2021 work cards around arXiv:2112.00017), TRGB in 33, "rotation curve" in 87; none is an executed
measurement and none carries a number that is not already on the record. No astra corpus holds a resolved HI
product for a HUD of the 105.

**D10 — K4's 5e-2 tolerance is the CSV's one-decimal rounding.** The FMX1 table prints i and V to 1 dp while
the JSONL keeps full precision; the measured max difference is 4.8e-2. QW9 used the same line. No number is
affected at the precision the reading uses.

**D11 — R2 substitutes only the extra permissive row.** The permissive variant adds AGC 748816 alone (HRC1's
published i, R_t held at J), exactly QW9's R2 semantics; substituting measured values for the ten as well
would be a different statistic and is not reported as R2.

**D12 — the extraction-based variants do not replace the primary reading.** R1-cube (FMX1 i + the lane's cube
R_t) and R1-morph (the lane's i_morph + cube R_t) are information. R1-cube leaves the 105-row median
unchanged at -0.3472 / -0.3861 (four of the ten rows hold R_t at J where the cube fit is not identifiable) with
a tighter interval [-0.4512, -0.2279] / [-0.4897, -0.2664]; R1-morph reads -0.3771 / -0.4150 with upper ends
-0.2679 / -0.3057. Neither reaches -0.10.

**D13 — the vendored CASA/astropy trees are excluded as tool data.** `deepseek_push/AGENTS_2026_12_10/*/casa*/`
(including its `share/casa/data/demo` products) is a software distribution, not archive data; criteria section 2
excludes it. The exclusion is printed in the scan scope line.

**D14 — nothing is adopted and no gate word moves.** The lane's word is NO-DATA. G10c's gate word (FXG10's
NO ROUTE / FAILS), the tally, kappa, 5.41, L*, the footings, rule 6 and P9 are untouched. No record file and
no sibling lane was edited; no file was deleted.

**D15 — a sibling sweep committed the lane's mid-run scan files; the result commit updates them.** Sibling
commit `5c980f4410` ("commit the outstanding Qwen 4 folder work") swept `scripts/qw10_scan.py`,
`qw10_scan.out` and `qw10_scan.json` into HEAD while this lane was still running. Those are this lane's own
files; no other lane edited their content and nothing was overwritten. The result commit carries their final
versions (with the independent FITS recount) plus every other deliverable. The shared git index is stale
repo-wide (628 staged deletions that are not this lane's); this lane therefore commits through a private
`GIT_INDEX_FILE` built from HEAD, pathspec-only, with `write-tree` / `commit-tree` / `update-ref` CAS, and
does not touch the shared index.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
