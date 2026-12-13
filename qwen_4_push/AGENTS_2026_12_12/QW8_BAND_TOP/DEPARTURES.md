# QW8_BAND_TOP — DEPARTURES

Lane `QW8_BAND_TOP`, qwen_4_push wave 2026-12-12. `FROZEN_CRITERIA.md` was committed alone as
`8bd95e50bd` before any script or number existed in this folder. The departures below are the
places where this lane's frozen text or its instrument differs from the record, plus the
procedural declarations. No frozen bar was moved after a number was seen; a bar found to be
contradicted by the record's own construction is declared here, never silently re-barred.
`kappa = 1/2`, the share `5.41` and `L*` are FITTED; footings never pooled; adopts nothing;
changes no gate word.

---

## D1 · The inner cut is `1e-5 r0`, not the record's `1e-3 r0`

**What changed.** The production benchmark uses `inner = 1e-5 r0` on the star-centred grid; the
record's PART C2 uses `1e-3 r0` on the centre-of-mass-symmetric grid.

**Why it is not a re-bar.** The `q -> 0` control is at `q = 1e-6`, where the small star's MOND
transition scale is `sqrt(q) r0 = 1e-3 r0` — exactly the record's inner cut. The record's cut sits
on the transition; it cannot resolve it. With the derived subtraction in place but the record's
`1e-3` cut, the `q -> 0` errors are `1.70 %` K-AQUAL and `1.79 %` Route A at `y = 1` (both outside
the record's `1 %` bar) — an unresolved-near-zone error, not a physics result. At `1e-5` the same
code gives `0.059 % / 0.012 %` K-AQUAL and `0.050 % / 0.007 %` Route A. The cut is chosen from the
scale `sqrt(q) r0`, before any K-AQUAL band number exists; it is frozen in the criteria §4.
The record's own `1e-3` cut passes Route A's `q -> 0` control only because its spurious
self-quadrature (`+6.6e-7`, §2.3 of the report) is small and cancels numerically; in K-AQUAL the
same term is `+1.136666`, which is the failure `QW8_BAND_KAQUAL` found.

## D2 · The harness is imported from the sibling lane, pinned by sha256

**What changed.** This lane does not fork or edit `qw8bk_band.py`. It imports
`qwen_4_push/AGENTS_2026_12_12/QW8_BAND_KAQUAL/qw8bk_band.py` (HEAD `d9328aa353`, working-tree
sha256 `a5d182ebe0ff9663dda2def682aee549ed804d3cc1612067f51cc50aa072f978`, checked at run start)
and replaces only `part_c2`.

**Workspace fact, declared.** At dispatch and during this run the **shared** git index staged
deletions of the whole `QW8_BAND_KAQUAL/` folder (`git status` showed `D` entries plus an
untracked directory), a concurrent-index artifact of another session. `HEAD` contains the file
(`git cat-file -e` passed) and the working-tree sha256 matches `HEAD`'s blob; the import is
reading, never writing. The same stale-shared-index artifact appeared for **this** lane folder
after its result commit `d3ba3481ed`: `git status` shows the committed files as staged deletions
plus an untracked directory, while `HEAD` contains all of them (`git cat-file -e` and blob-hash
checks pass for every deliverable). This is a display/index artifact of the shared index, not a
commit failure; this lane's commits use a **private `GIT_INDEX_FILE`** (`git read-tree HEAD`,
explicit pathspecs, `git write-tree` / `git commit-tree` / `git update-ref`), and the shared index
and `index.lock` were never touched and no lock was deleted. Sibling lanes must reconcile the
staged deletions themselves; this lane did not "repair" them.

## D3 · C6 and C10 are not gating (following QW8_BAND_KAQUAL D2/D3)

`C6` (estimator null, bar `0.02`) and `C10` (measured-pairs reproduction, bar `0.010`) are
contradicted by the record's own accepted construction: the C5 control reproduces the four
registered anchors **with** the recorded bias (`−0.006400` canonical / `+0.035800` alt) subtracted,
and the measured-pairs alt residual is `0.0125 = 0.26` σ_fit with exact bin counts. They are
information only here; the gating estimator control is C5. C10 was not re-run in this lane (the
band does not consume the measured pairs); QW8_BAND_KAQUAL's C10 remains the record of that check.

## D4 · The band endpoints are grid-quantised; the canonical top coincidence is quantisation

The estimator returns `gamma_hat` on the record's grid (`0.0025` quantum). The K-AQUAL canonical
floor and top coincide with the registered K-ROUTEA `1.161400 / 1.181400`, and the alt floor/top
sit one quantum below `1.191700 / 1.226700`. These are endpoint-convention numbers, not claims of
exact kernel equality. The parabolic continuous vertices of the corrected-grade `chi2` are
`1.182142` canonical and `1.224609` alt (diagnostics only, never endpoints); the grid quantisation
accounts for `−0.000742 / −0.000409` of the difference. The canonical top coincidence is therefore
a grid coincidence; the alt shift is one grid quantum, not a physical kernel-difference claim.

## D5 · The deep-MOND control leaves a `+0.44-0.46 %` residual

At `y = 1e-3`, `f_tm` sits `0.44 %` (q=0.3) and `0.46 %` (q=1.0) above the analytic total-mass
factor `1/a_ex(q)`, in **both** kernels, within the frozen 2 % bar. This is interpreted as the
finite-`y` correction (the point is not asymptotically deep), not as an instrument defect; the two
kernels agree on the residual to `2e-5`. No number depends on the 2 % bar being tight.

## D6 · The benchmark is monopole-subtracted QUMOND, not AQUAL-primary

The task allowed either route. This lane used the second (QUMOND with the monopole self-term
removed analytically at each star). The AQUAL-primary solve is named as open step 1 in the report.
The benchmark is nonetheless validated independently of the subtraction's bookkeeping by three
controls: `q -> 0` in both kernels, the record's printed Route A `f_tm` rows, and the analytic
deep-MOND limit.

## D7 · `f_tm` is defined only on `Y_BENCH`

The harness applies the correction for `y_tot >= 3.162`, interpolating `f_tm` in `log10 y` over
`[3.162, 31.6]` and setting `fcorr = 1` below; the benchmark rows exist only on `Y_BENCH`. No
extrapolation is made outside that interval. This is the record's own construction (Amendment-10
`gamma_full_solve`), not a lane choice.

## D8 · Production/convergence labels are reversed relative to the record's C2

The frozen instrument calls `F_HI` the production `480 × 960` and `F_LO` the resolution-doubling
partner `960 × 1920` (finer). The record's own C2 calls `480 × 960` its high resolution and
`240 × 480` its low one. The comparison is unchanged in meaning (production vs refined), but the
labels are this lane's; the convergence bar `5 %` is a lane-chosen benchmark-quality bar, stricter
than the record's `20 %` C2 convergence bar. The measured value is `0.17 %`, far inside both.

## D9 · Code repairs before the result commit (no number changed)

Three repairs were made during development, all before the committed derive:

1. a variable-name mismatch (`RECORD_ROUTEA_MEDIANS` vs `RECORD_ROUTE_A_MEDIANS`) that aborted the
   first run after the benchmark section — no number was quoted from that run;
2. the `control` mode compared a single-`q` `f_tm` against the `q`-median; fixed to compare the
   stored `q = 1.0` row. `derive` never used that code path; the final `control` exits 0 with
   `|d| = 0`;
3. the continuous-vertex diagnostic initially ran `one_seed` with a shorter RNG sequence, so its
   vertex did not correspond to the base run's corrected `chi2`; it now runs the full base
   sequence (`perstar, totalmass, corrected`) and reads the corrected fit (`[-2]`; the QUMOND fork
   is last). The final vertices `1.182142 / 1.224609` are the base runs' own profiles.

The committed `qw8bt_bench.py` is the script that produced the committed `qw8bt.out` and
`QW8_BAND_TOP_results.json`; the run command and wall time are in the report.

## D10 · The canonical membership is marginal and one seed out of six excludes it

The base-seed canonical top margin is `0.004023` = `0.25` σ_top; one of the six battery seeds
(`5555`) gives a top `1.166400` below the asymptote `1.177377`, i.e. would put the asymptote
outside on that seed's band. Five of six canonical tops and all six alt tops keep it inside, and
the battery centres are above the asymptote, so the base-seed `BAND-IN` is the majority reading,
not a razor-edge artifact. It is nevertheless a **fragility of the canonical grade**, stated in
report §6 and not hidden by the word. The alt grade is stable (all six seeds inside, `0.57` σ_top).

## D11 · `yE` is held at the pipeline's a0-line inversion

The harness's EFE-shape scale is the record's `yE = 1.464688270` canonical / `1.151321638` alt,
not K-AQUAL's own closure inversion (`1.244828 / 0.962335`). This is the record's band definition
(QW8_BAND_KAQUAL held it for the same reason) and is not a lane choice; a kernel-consistent `yE`
would shift both endpoints and is named as open step 3. No K-AQUAL own-`yE` variant is quoted as a
band here.

## D12 · Bars drawn from the record vs bars chosen by this lane

- The `q -> 0` bars (`1 %` at `y=1`, `5 %` at `y=10`) are the record's PART C2b bars, unchanged.
- The C5 anchor bar `1e-4` is the record's.
- The C-B2 `5 %` resolution bar and C-B3 `0.03` Route-A-fidelity bar are **this lane's**
  benchmark-quality bars, frozen before the run; the record's C2 convergence bar is `20 %`, and
  the record's own printed `f_tm` values carry three decimals. The measured values (`0.17 %`,
  `0.0131`) are far inside both.
- The C-B4 `2 %` deep-MOND bar, C-B8 `5 %` box/inner bar and C-B5 `1e-12` self-force bar are this
  lane's; each is a control of the instrument, not a record bar.

---

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
