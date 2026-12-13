# QW8_BULLET_PREREG · REPORT — the dissociative-merger test, pre-registered, and what the two readings predict

Lane `qwen_4_push/AGENTS_2026_12_12/QW8_BULLET_PREREG`, pillar 26. Criteria committed
ALONE first (`FROZEN_CRITERIA.md`, commit **e78040fdf9**), before any script, number,
result JSON or output existed in this folder. This report is downstream of that commit;
no threshold, input or pass rule moved.

**WORD: PRE-REGISTERED / NO-PREDICTION.**

- **PRE-REGISTERED** — the test (1E 0657-56, El Gordo, MACS J0025), its transcribed
  inputs, its estimator, its three-clause pass rule and its predictions are frozen in
  the criteria file before the estimator runs.
- **NO-PREDICTION** — the convergence **amplitude** of the collisionless-condensate
  reading. The record's formation-set normalisation is TRANSPORT and "selects no
  amount" (`QW5_FORMATION_NORM`, commit 2bda0187b7, §2.2 item 1: the total charge is an
  integration constant no equation of the action varies). Only a **required** amount can
  be named, and §6 names it.

This lane adopts nothing, grades no gate and changes no gate word. `G13c` stays NOT
DECIDED on both footings (`closure_2026_12_08/FRZ1_record_freeze/FRZ1.lean` L28;
`QW5_GATE_PATHS/gate_paths.json` row G13c).

## 1 · The answer in one paragraph

Pure Form B — the adopted form's rule 4 plus the hot-system share, the dark mass laid out
**with the baryons that sourced it** — puts the lensing centroid **128–194 kpc toward the
shocked gas** in the Bullet (W2/W1 band, 3.1σ–4.7σ from the transcribed 0 ± 41 kpc), and
**338 / 159 kpc** toward the gas in MACS J0025 SE / NW (2.6σ / 1.4σ). Its convergence map
peaks **on a gas clump**, 246 kpc from the nearest galaxy concentration (the record's
galaxy–gas separations are 194–210 kpc), in every
kernel and footing. Its amplitude is **−23.0% / −34.3%** short at the two Bullet peaks on
the charitable share reading and **3.15× short** on the kernel reading, while its
whole-cluster total is **1.39× over** — the failure is the *shape*, not the budget. The
collisionless (c_s = 0) condensate places the lensing **on the galaxies** (offset 0,
conditional on a condensate scale `a_c <= 240 kpc`), so it passes the centroid and
gas-exclusion clauses; its amplitude has **no record prediction**, and the amount the
observation *requires* is 2.388e14 Msun (canonical) inside the BCG1 aperture alone —
1.00× the whole cluster's baryonic mass. So the pillar's discriminator is real and it
fires: the offset clause selects the condensate reading and kills pure Form B; the
amplitude clause cannot be pre-answered for the condensate, and that is the lane's word.

## 2 · The estimator, and its controls

`bullet_prereg.py` re-implements the carrier's estimator (`hunt_2026/h57_bullet_peaks.py`:
the divergence-theorem phantom mass over a cylinder, the central-difference phantom
density, the same z-grid) standalone in numpy, with four kernels:

| id | kernel | X(x) = g/gbar − 1, x = gbar/a0 | why it is here |
|---|---|---|---|
| K1 | **Form B, rule 4** `gbar = g^2/(g+a0)` | `(sqrt(1+4/x) − 1)/2` | the primary pure-Form-B reading |
| K2 | the quadratic a0-law `g^2 − gbar^2 = a0 gbar` | `sqrt(1+1/x) − 1` | the record's other law, sensitivity |
| K3 | Route A `nu = 1/(1−e^{−sqrt y})` | `1/(e^{sqrt x} − 1)` | the carrier's kernel, the cross-check |
| K4 | deep-MOND limit | `x^{−1/2}` | analytic control only |

Controls (§4 of the criteria), all in `bullet_prereg.out` section A:

- **C0** aperture baryons: 4.2032e13 vs 4.203e13 (T12, +0.01%) and 2.3590e13 vs
  2.359e13 (+0.00%).
- **C1** sphere identity `M_ph = X(y) M` for every kernel at y = 0.5 and 2, all 8 within
  1e-9 relative (worst 1.01e-9).
- **C2** deep-MOND cylinder against the closed form: −0.572% at R = 300 kpc, −0.285% at
  R = 150 kpc.
- **C3** the carrier's Route A answer reproduced: 1.1030e14 vs 1.103e14 (T-R1) and
  7.2932e13 vs 7.293e13, both −0.00%.
- **C4** the record's own two centroid readings reproduced: W1 = 0.9292 (record 0.929),
  W2 = 0.6117 (record 0.612).
- **C5** the carrier's convergence peak reproduced with K3: (225, 100) kpc, kappa 0.333,
  36 kpc from the nearest gas centre, 246 kpc from the nearest galaxy concentration —
  identical to `h57_bullet_peaks.out` line 39-41.
- **C6 — FAILED, and it is a finding.** The K1 argmax at 25 kpc is (225, 100); at
  12.5 kpc it is (625, 162), 404.9 kpc away. The reason is in section C of the output:
  the map has **two maxima, on the two gas clumps, 0.12% apart** (K1 canonical: 0.3359 at
  (225,100) vs 0.3355 at (625,175); K3: 0.3334 vs 0.3321; alt: 0.58% and 0.83%). Which
  one is the argmax is a coin flip in the line-of-sight quadrature. **C6 aborts the
  peak-location claim only.** Clause 1 is therefore graded on the frozen two-point
  centroid model (`FROZEN_CRITERIA` §3.4), which uses only the transcribed separations
  and mass splits; the map's robust content is that the peak is on a gas clump,
  246 kpc from the nearest galaxy concentration, in every kernel and footing. See
  `DEPARTURES.md` D3.

**16 checks, 15 PASS, 1 FAIL (C6). The script exits 1 because C6 fires; the failing
check is substantive, not a code error.**

## 3 · Pure Form B: the offset

### 3.1 The two-point centroid model (the graded statistic)

Galaxy peak at 0, gas peak at `s = d(gal,gas)`; the model's lensing centroid sits at
`x_c s`. W1 = baryon-weighted (`M_gas/(M_gas+M_stars)`, the textbook reading); W2 = the
QUMOND phantom-concentration split transcribed from `L85` (gas share 0.52 of the
phantom). Both are "pure Form B": no decoupled collisionless mode.

| system | s [kpc] | W1 offset [kpc] (σ) | W2 offset [kpc] (σ) | observed [kpc] |
|---|---|---|---|---|
| Bullet main | 209 | 194.2 (4.74σ) | 127.8 (3.12σ) | 0 ± 41 |
| Bullet sub | 194 | 180.3 (4.74σ) | 118.7 (3.12σ) | 0 ± 38 |
| MACS J0025 SE | 371 | 337.8 (2.61σ) | not transcribed | 45 ± 112 |
| MACS J0025 NW | 170 | 159.0 (1.38σ) | not transcribed | 29 ± 94 |

Sources: s and the observed offsets are T1–T5 (`MG1_merger_sample/README.md`, Clowe 2006
/ Bradač 2008); `M_gas`, `M_stars` are T15/T6/T7; W2's split is T16 (arXiv:2604.10811).
**Clause 1 fails on all four subclusters at the charitable end of the band (3.1σ–4.7σ on
the Bullet), and clause 2 fails at the W1 end everywhere (the centroid is 15 kpc from the
gas peak, 0.4σ).**

### 3.2 The convergence map (corroboration)

K1 (Form B) and K3 (Route A) give the same map to 1%: kappa at BCG1 = 0.238 (baryons
alone 0.096), BCG3 = 0.151 (0.049), main gas = 0.326 (0.121), bullet gas = 0.295 (0.132),
midpoint = 0.256 (0.099) — against the carrier's Route A values 0.236 / 0.150 / 0.323 /
0.292 / 0.254. The peak is at (225, 100), **36 kpc from the nearest gas centre and
246 kpc from the nearest galaxy concentration**. Both footings identical in position. The
observed map has kappa ≥ 1 over the region between the galaxy concentrations
(`h57_bullet_peaks.out` line 47) — the model's maximum is 0.336, so the amplitude failure
of §4 shows up here too.

### 3.3 The concentration diagnostic (why the shape fails)

The lensing mass's share of the cluster total inside 300 kpc of BCG1 is 0.318
(3.5e14 / 1.1e15) while the baryons' share is 0.176 (4.203e13 / 2.392e14): the lensing
mass is **1.81× more concentrated on the galaxies than the baryons are**. At BCG3 the
ratio is **2.12×** (0.209 vs 0.099). A dark mass laid out with the baryons cannot produce
that ratio; a galaxy-centred one can. (The 1.1e15 total is T20, transcribed from
arXiv:2604.10811 via `ROUTE3_BULLET_OFFSET_LENSING_2026-06-15.md`.)

## 4 · Pure Form B: the amplitude

| reading | BCG1 [Msun] | ratio to 3.5e14 | BCG3 [Msun] | ratio to 2.3e14 |
|---|---|---|---|---|
| **A1** reference layout, share 5.41 (footing-independent): 6.41 × M_bar | 2.694e14 | **0.770 (−23.0%, 1.30× short)** | 1.512e14 | **0.657 (−34.3%, 1.52× short)** |
| **A2** the law's own halo, K1, canonical | 1.112e14 | 0.318 (3.15× short) | 7.337e13 | 0.319 (3.14× short) |
| **A2** K1, alt | 1.195e14 | 0.341 (2.93× short) | 7.911e13 | 0.344 (2.91× short) |

Clause 3's tolerance is 0.15 (T19). **Both readings fail on both peaks and both
footings**; the charitable one (A1) still misses by 23–34%. The A2 kernel boosts are
2.65 / 3.11 (canonical) and 2.84 / 3.35 (alt) — the record's FITTED share (5.41) is
*larger* than the law's own halo at these accelerations, which is why A1 is the charitable
reading. K2 gives 2.33 / 2.77 (canonical) and 2.52 / 3.00 (alt): 3.57× / 3.52× short — the
kernel choice moves the amplitude by 8–12% and no kernel closes it.

**The total is not the problem.** A1's whole-cluster total is 6.41 × 2.392e14 = 1.533e15
Msun against the transcribed ~1.1e15 — **1.39× over** — while the same reading is 1.30×
and 1.52× **under** at the two peaks. Re-expressed as a share, the Bullet's own numbers
imply a cold share of **3.60**, below the record's FITTED 5.41. Pure Form B's failure in
this system is the layout, and secondarily a 1.5× share mismatch; neither is repairable
without moving the mass off the gas, which is what the condensate does.

The subcluster's 1.52× is the record's own `G13c` "subcluster mass inside 300 kpc
2.6 sigma low" (`gate_paths.json` row G13c, record file
`closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md` row 19): the frozen rule and
the share agree.

## 5 · The collisionless condensate: what it predicts

### 5.1 The offset — 0, and why that is nearly by construction

c_s = 0 ⇒ zero ram-pressure force; matter couples to the metric only (rule 1); the
condensate's centre follows the same gravitational trajectory as the galaxies, both being
collisionless media in the same field (minimal coupling / equivalence principle). The
condensate therefore coincides with the galaxy peak:

- **predicted offset from the galaxy peak: 0**, with the only displacement term being the
  overlap of the two condensate concentrations. The scan (§6) finds the kappa peak exactly
  at (0, 0) kpc for a_c = 30, 60, 120, 240 kpc, and at (50, 25), 55.9 kpc off, for
  a_c = 480 kpc. **a_c,max = 240 kpc** — the largest *scanned* width that passes.
- **predicted offset from the gas = d(gal,gas)**: 209 / 194 kpc (Bullet), 371 / 170 kpc
  (MACS), i.e. 5.1, 5.1, 3.6, 3.5σ — clause 2 passes. **The magnitude is a retrodiction**:
  the model is told where the galaxies are; it predicts that lensing and galaxies coincide,
  and the observed galaxy–gas separation supplies the number. This lane does not claim a
  first-principles derivation of 150–200 kpc.

Honest statement of the logic: the condensate's clause-1 pass follows from F5, which *is*
the model's defining assumption. It is not independent evidence for the condensate; it is
the statement that the model is not self-contradictory in this system. What has content is
that pure Form B, which shares every other input, fails clause 1 by 3.1σ–4.7σ — so the
observation discriminates the two readings, and it selects the condensate's geometry.

### 5.2 The amplitude — NO-PREDICTION

The record does not predict the condensate's amount (F7). What it *requires*, per footing,
after the Form B kernel is subtracted:

| footing | peak | required M_cond [Msun] | × aperture baryons | × the cluster's whole baryonic mass |
|---|---|---|---|---|
| canonical | BCG1 | **2.388e14** | 5.7 | **1.00** |
| canonical | BCG3 | 1.566e14 | 6.6 | 0.65 |
| alt | BCG1 | 2.305e14 | 5.5 | 0.96 |
| alt | BCG3 | 1.509e14 | 6.4 | 0.63 |

These are requirements, not predictions, and they are demanding: the BCG1 aperture alone
needs more mass than the entire cluster's baryonic mass. The record's 5.41 share supplies
1.294e15 cold mass in total — enough — but where it sits is exactly the open question.

## 6 · The condensate's internal tension (reported, not graded)

The scan holds the BCG1 aperture amplitude fixed at 3.5e14 and varies the condensate's
Plummer width. Two columns matter: the implied share (the condensate mass the amplitude
requires, in units of the cluster's baryons) and what the **FITTED 5.41 share** would put
in the same aperture at the same width.

| a_c [kpc] | M_cond,tot [Msun] | implied share | peak | d(BCG1) | M_ap at share 5.41 [Msun] | ratio to 3.5e14 |
|---|---|---|---|---|---|---|
| 30 | 3.218e14 | 1.35 | (0, 0) | 0.0 | 9.602e14 | **2.74** |
| 60 | 3.313e14 | 1.39 | (0, 0) | 0.0 | 9.327e14 | 2.66 |
| 120 | 3.692e14 | 1.54 | (0, 0) | 0.0 | 8.370e14 | 2.39 |
| 240 | 5.196e14 | 2.17 | (0, 0) | 0.0 | 5.947e14 | 1.70 |
| 480 | 1.101e15 | 4.60 | (50, 25) | 55.9 | 2.808e14 | 0.80 |

Read: a **compact** condensate (a_c ≲ 240 kpc) matches the centroid but would need a share
of 1.35–2.17, well below the FITTED 5.41; the **fitted share** at that width over-produces
the aperture mass by 1.7–2.7×. Only a wide condensate (a_c ≈ 400–480 kpc) makes the 5.41
share compatible with the aperture amplitude (0.80×), and at 480 kpc the peak sits 55.9 kpc
off the galaxy. So the condensate reading, taken with the record's own share and profile
family, has a **profile/share tension of about 2–3×**: it cannot simultaneously be compact
enough to keep the peak on the galaxy and wide enough to keep the 5.41 share from
over-filling the aperture. This is reported as a tension inside the reading; it is not a
gate word, and it does not touch the offset verdict, which is the pillar's discriminator.
The resolution — a measured cluster condensate profile, or a derivation of the amount —
is OPEN.

## 7 · The pass-rule table (20 rows, per system, per model, per footing)

| system | model | footing | c1 CENTROID | c2 GAS | c3 AMPLITUDE |
|---|---|---|---|---|---|
| Bullet main | FORM_B | canonical / alt | **FAIL** | PASS (charitable end) | **FAIL** |
| Bullet main | CONDENSATE | canonical / alt | PASS | PASS | **NO-PREDICTION** |
| Bullet sub | FORM_B | canonical / alt | **FAIL** | PASS (charitable end) | **FAIL** |
| Bullet sub | CONDENSATE | canonical / alt | PASS | PASS | **NO-PREDICTION** |
| MACS J0025 SE | FORM_B | canonical / alt | **FAIL** | **FAIL** | **FAIL** |
| MACS J0025 SE | CONDENSATE | canonical / alt | PASS | PASS | **NO-PREDICTION** |
| MACS J0025 NW | FORM_B | canonical / alt | **FAIL** | **FAIL** | **FAIL** |
| MACS J0025 NW | CONDENSATE | canonical / alt | PASS | PASS | **NO-PREDICTION** |
| El Gordo SE | FORM_B | canonical / alt | **FAIL** | **FAIL** | NOT EVALUATED |
| El Gordo SE | CONDENSATE | canonical / alt | PASS | PASS | NOT EVALUATED |

El Gordo carries no kpc-level offset row under the record's own frozen rule (`MG1`:
"NO NUMBERS") and no component masses: clause 1 is graded on the transcribed statement
("the mass coincides within 1 sigma with the luminosity peaks"), clause 2 on the
transcribed 97 kpc / ~2σ (σ_gas = 97/2 = 48.5 kpc, arithmetic from the statement), clause 3
is NOT EVALUATED. Form B puts its centroid on the gas, i.e. 97 kpc from the light peaks at
2σ; the condensate puts it on the light peaks.

MACS J0025 has no transcribed W2 (the QUMOND phantom split is transcribed only for the
Bullet), so its Form B band is W1 only — the charitable end is unavailable there, and the
verdict rests on W1 (2.6σ and 1.4σ).

## 8 · Hypotheses each number depends on

H1 the Plummer baryon model is Famaey 2026's Table 1 (T10), with the carrier's own check
that it reproduces the published projected masses (−8.6% / −3.7%, `h57.out` line 16).
H2 Σ_crit = 1.827e9 Msun/kpc² with all sources at infinity (T14) — no source-redshift
distribution. H3 the dark mass is the field's own charge, not a particle (F5/F8; G7
intact). H4 c_s = 0 ⇒ no ram pressure (F5/F6). H5 minimal coupling/equivalence principle
for the condensate's trajectory. H6 the 5.41 share is the hot-system amount and is FITTED
(F2). H7 the formation-set normalisation selects no amount (F7). H8 spherical Plummer
geometry, no projection or peculiar-velocity corrections, all sources at infinity. H9 the
MG1 offsets are peak offsets measured as the record states (T1–T5). H10 the two-point
model assumes the lens, galaxy and gas peaks are roughly collinear — the record's own
`Z` columns are consistent with that (s = |lens−gal| + |lens−gas| for the Bullet rows), and
the transcription supports it within the stated σ.

## 9 · What this lane does not do, and what is open

- It issues no gate word. `G13c` stays NOT DECIDED on both footings. Nothing here says the
  data favour the framework; the amplitude clause of the condensate reading has no
  prediction at all.
- It does not download, refit or re-derive any literature number; every input is
  transcribed with its carrier.
- It does not claim the record *hosts* a cluster condensate. Whether the field's cold
  branch is the dark mass in clusters is the OPEN mechanism question the pillar names
  (`QW8_COLLISIONLESS_SCALAR_NFW`), and this lane's §6 tension makes it harder, not
  easier.
- The pillar's "~150–200 kpc" is a literature round number; the record's own transcribed
  offsets are 194 ± 38 and 209 ± 41 kpc (T2/T3). This lane uses the record's numbers and
  records the discrepancy (D4).
- The `G13c` frozen rule's "14–22 kpc" appears in the record lane `QW5_GATE_PATHS`'s
  transcription of the row, not verbatim in `SCORECARD.md` under this lane's own grep; the
  1σ clause is independent of it and no verdict changes under either threshold (127.8 >
  41 > 22). Disclosed as D2.
- Open steps, named: (1) a measured κ map for the Bullet (the Clowe+2006 maps are offline,
  `h57`'s docstring records four dead URLs) to replace the published peak offsets with an
  actual map-level centroid; (2) a condensate profile from the record's own
  Schrödinger–Poisson/Vlasov relaxation rather than a Plummer family — that is what would
  close or open §6; (3) an equation fixing the conserved charge's amount (the same open
  step `QW5_FORMATION_NORM` names); (4) El Gordo component masses and a kpc-level row, so
  clause 3 can be evaluated there; (5) the subcluster's stripped-gas mass, which `G13c`'s
  own requirement names.

## 10 · Rerun

```
cd qwen_4_push/AGENTS_2026_12_12/QW8_BULLET_PREREG
python3 bullet_prereg.py                      # 27 s, numpy only; writes the .out and the results JSON
python3 bullet_prereg_check.py QW8_BULLET_PREREG_results.json          # exit 0
python3 twins/make_twins.py                   # regenerates twins/ and twins/controls/
python3 bullet_prereg_check.py twins/T*.json                          # exit 1 on each
python3 bullet_prereg_check.py twins/controls/*.json                  # exit 0 on each
```

`bullet_prereg.out` and `bullet_prereg_check.out` are the captured runs. The deliverable
JSON passes the checker; the seven twins each fail on exactly one frozen rule; the five
controls pass. The one failing check in the main run is C6 (see §2).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
