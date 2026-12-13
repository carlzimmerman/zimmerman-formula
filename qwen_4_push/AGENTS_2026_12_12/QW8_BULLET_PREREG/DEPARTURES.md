# QW8_BULLET_PREREG · DEPARTURES

Numbered, dated, each one a place where this lane deviates from the frozen file, from a
carrier, or from a clean reading of the record. The frozen lines themselves are unchanged
(`FROZEN_CRITERIA.md`, commit e78040fdf9). Nothing here moves a threshold; where a
threshold's provenance is weaker than the others it is said so.

## D1 · The lane is NOT BLIND

The observed offsets (T1–T8) are transcribed in the record and were read to design the
criteria. The pre-registration's content is therefore narrower than a blind forecast: the
estimator, the three-clause pass rule, the charitable-end convention and the closed-form
predictions were fixed before any of this lane's code existed, but the author knew that
pure Form B sits on the gas. This is stated in `FROZEN_CRITERIA.md` §6 and in the report.
No threshold was chosen after seeing a computed number of this lane.

## D2 · The "14–22 kpc" clause comes from a lane's transcription, not from the record file directly

`FROZEN_CRITERIA.md` §5 clause 1b uses the upper end (22 kpc) of `G13c`'s frozen rule as
transcribed by `QW5_GATE_PATHS/gate_paths.json` (row G13c, commit 9364cf72fe), whose
`record_file` is `closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md`. This lane's
own grep of `SCORECARD.md` did **not** find the string "14-22 kpc" verbatim; the row says
"Passes only if the subcluster's stripped gas is counted; nothing measures it." The 1σ
clause beside it is independent and comes straight from the observed σ in T1–T5. **No
verdict changes under either threshold** (the smallest Form B offset is 127.8 kpc, above
41 and above 22). The clause is kept because it was frozen; its provenance is this note.

## D3 · C6 FAILS: the kappa-map argmax is degenerate between the two gas clumps

The frozen C6 wanted the K1 peak to be resolution-stable within one 25 kpc cell. At
12.5 kpc it moves 404.9 kpc, from (225, 100) to (625, 162). Cause, measured and printed
in `bullet_prereg.out` section C: the map has **two maxima**, on the two gas clumps,
0.12% apart for K1 canonical (0.3359 vs 0.3355), 0.40% for K3 canonical, 0.58% and 0.83%
on alt. Which one wins is a coin flip in the line-of-sight quadrature. **C6 aborts the
peak-location claim only.** Clause 1 is graded on the frozen two-point centroid model
(`FROZEN_CRITERIA` §3.4), which uses only the transcribed separations and mass splits.
The map's robust content — the peak is on a gas clump and 246 kpc from the nearest
galaxy concentration, in every kernel and both footings — is reported as corroboration.
This is a change in which frozen statistic is decisive, not a change to any threshold,
and it is why `bullet_prereg.py` exits 1.

## D4 · The pillar's "150–200 kpc" is not the record's number

`12_MISSING_SIX_PILLARS.md` L8 quotes the offset as ~150–200 kpc. The record's own
transcribed per-system values are **194 ± 38 kpc** (Bullet sub) and **209 ± 41 kpc**
(Bullet main), 371 and 170 kpc for MACS J0025 (T1–T5). This lane uses the record's numbers
and reports the pillar's round number as a literature summary. The two are consistent at
the 1σ level for the sub and 1.2σ for the main; no conclusion depends on which is quoted.

## D5 · The carrier's kernel is Route A, not Form B

`hunt_2026/h57_bullet_peaks.py` computes with Route A's `nu − 1 = 1/(e^{sqrt y} − 1)`,
not with Form B's rule 4. This lane re-implements Form B (K1) as the primary, prints Route
A (K3) and the quadratic law (K2) beside it, and uses the carrier's own outputs as
controls (C3, C5). In the cluster's acceleration range the three kernels give nearly the
same map (peak position identical, kappa within 0.003) but amplitudes 8–12% apart
(K1 boost 2.65 / 3.11 vs K3 2.62 / 3.09 vs K2 2.33 / 2.77, canonical). **All three fail
the amplitude clause**; no conclusion depends on the kernel choice.

## D6 · The carrier used rounded footings; this lane uses the house ones

`hunt_lib.py` has `A0 = {canonical: 9.36e-11, alt: 1.13e-10}`; the house footings are
9.3603e-11 and 1.1312e-10 (a 0.003% and 0.11% difference). C3's 2% tolerance absorbs it;
the measured reproduction is −0.00% on both Bullet peaks, because at these accelerations
a 0.1% change in a0 moves the boost by less than 0.05%.

## D7 · W2 is transcribed for the cluster, not per subcluster

The QUMOND phantom split (gas share 0.52 of the phantom, T16) is published for the Bullet
cluster as a whole. The subcluster row applies the same weights; that is an assumption,
flagged in the inputs JSON (`split_note`). Since W2 is the charitable end and the
subcluster fails clause 1 even at W2 (118.7 kpc vs 38 kpc σ), a different per-subcluster
split would not change the verdict unless it drove `x_c` below 0.196 — far outside any
published split.

## D8 · L85's own table is internally inconsistent, and this lane does not use the inconsistent pair

`fable_independent_2026/L85_BULLET_CLUSTER_LENSING.md` lists "total Newtonian dark /
baryon (core) 6.8 (band [5.7, 9.0])" in one row and, in the adjacent row, a QUMOND total
of 85.7e13 Msun of phantom against 24e13 Msun of baryons — i.e. 3.57 dark per baryon,
4.57 total. Both cannot describe the same aperture. This lane uses the 6.8 row only for
the concentration diagnostic (which divides two transcribed numbers, so the factor
cancels) and the QUMOND split only through its **gas share** (0.52), which is a ratio
inside the phantom and is insensitive to the total. The discrepancy is named here so that
no reader takes 6.8 and 85.7e13 as one model.

## D9 · The condensate reading is the record's cold branch, not a reinstatement of the retired sector

Route E's cold sector is retired as a *candidate*: "A result can't reinstate the cold
sector; only the owner can" (`OWNER_DECISION_2026-11-01_RETIRE_COLD_SECTOR.md`, commit
1996555bf2). The object this lane computes is the record's **own** c_s = 0 cold branch
(rule 3; the field's own Noether charge, not a particle — `FRONTIER_BRIEF.md` L14;
`R541B` RESULT.md: "(A) has c_s = 0 at Q = 1"). It is therefore not a new sector and G7 is
intact. But this lane does **not** claim the record hosts it in clusters, and §6 of the
report shows a 2–3× profile/share tension in the Bullet that makes the hosting question
harder. The retirement decision is respected: nothing here reinstates anything, and the
word is NO-PREDICTION on the amplitude, not "supported".

## D10 · MACS J0025 has no W2 and El Gordo has no masses

* MACS J0025: no QUMOND phantom split is transcribed for it, so its Form B band is W1 only
  and the charitable end of the band is unavailable. Its verdicts rest on W1 (2.61σ and
  1.38σ), which is the *un*charitable end. A W2-style split would lower `x_c` toward the
  galaxies; whether it would drop below the 1σ line is not computable from the record.
* El Gordo: no kpc-level offset row and no component masses. Clause 1 is graded on the
  transcribed statement, clause 2 on the 97 kpc / ~2σ row with `sigma_gas = 97/2 = 48.5`
  kpc (arithmetic from the statement, not a transcribed error), and clause 3 is
  NOT EVALUATED. A "PASS" on El Gordo's centroid clause is therefore a statement-level
  pass, weaker than the Bullet's numeric one.

## D11 · The 0.15 amplitude tolerance is a lensing-map reproduction tolerance

`FROZEN_CRITERIA.md` §5 clause 3 uses 0.15 from arXiv:2604.10811's "residuals below 0.15"
(T19), which is a whole-map agreement figure, not a projected-mass error bar. The
transcribed data carry no error on the 3.5e14 / 2.3e14 aperture masses. Using 0.15 is
conservative in one direction only: the observed errors are certainly larger than 0.15 of
the mass, so a real pass could be easier than this clause, and a real fail by 23–34%
(Form B) is far outside any published error on a 300 kpc aperture mass.

## D12 · `a_c,max = 240 kpc` is a ladder value, not a continuous bound

The scan is the five-point ladder {30, 60, 120, 240, 480} kpc frozen in §3.3. The largest
passing value is 240; the true threshold lies in (240, 480). The report quotes it as
"a_c <= 240 kpc (largest scanned passing width)". A finer ladder would bracket the
threshold; nothing in the verdicts depends on where inside (240, 480) it falls, because
the amplitude clause is NO-PREDICTION either way.

## D13 · The required condensate amount exceeds the aperture's share of the cluster's baryons

At BCG1 the required condensate mass (2.388e14 canonical) is 1.00× the **whole cluster's**
baryonic mass (2.392e14) inside a single 300 kpc aperture. That is demanding but not
contradictory: the record's own 5.41 share supplies 1.294e15 in total, and the aperture is
one of two. It is flagged because a reader could mistake "1.00× the cluster's baryons" for
an impossibility; it is a statement about concentration, and it is exactly the
concentration the condensate reading is built to supply.

## D14 · The 1.1e15 whole-cluster lensing mass is a different aperture from the 300 kpc ones

T20 ("Total inferred mass ~1.1e15 Msun", arXiv:2604.10811 via ROUTE3) is the cluster's
total, not the two 300 kpc apertures' sum (3.97e14 of residual in R3, against 5.8e14
observed in the apertures). The concentration diagnostic (§3.3) divides aperture shares
by this total; if the true total is smaller the ratios rise, if larger they fall, and the
qualitative statement (the lensing mass is more concentrated on the galaxies than the
baryons) holds for any total in [9.0e14, 1.5e15] — i.e. across the transcribed dark/baryon
band [5.7, 9.0]. Stated so the reader can re-scale.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
