# OCR1 RESULT (DR4, run before the BHB cross-match landed; DEPARTURES D6)

2026-12-02, about 22:00 EST. Status: INFORMATION; fills no registered row. kappa = 1/2 and 5.41 FITTED. Footings never
pooled. Rule 6 stays ADOPTED. Adopts nothing. Output: `ocr1_dr4_prexm.out`, `ocr1_dr4_prexm_results.json`, files
`ocr1_{dc,hb,hr}_dr4_prexm.json`. Inputs (owner's logged-in queue, D5): `ocr1_cep_dr4.csv` 14,822 DCEP, `ocr1_rrl_dr4.csv`
63,666 RRab (sha256 in the .out).

## Headline H1 (A1 + A2): LEVEL (FRAGILE), both footings

RR Lyrae halo slope over 20-80 kpc, A2 bias-corrected: **s = +0.090 +- 0.063** (raw +0.101). 7,579 RRab.

| footing | form B band | LCDM predicted band | d_B | d_L | word |
|---|---|---|---|---|---|
| canonical | -0.0904 .. -0.0866 | -0.1865 .. -0.1151 | 2.82 | 3.27 | **LEVEL (FRAGILE)** |
| alt | -0.0840 .. -0.0806 | -0.1865 .. -0.1151 | 2.72 | 3.27 | **LEVEL (FRAGILE)** |

Plainly: the RR Lyrae curve **rises** (V30 / V40 / V50 / V60 = 165.7 / 170.6 / 174.5 / 177.7 km/s). Both predictions
fall. It sits nearer form B's band than LCDM's, but by A1's rule (needs d_B <= 2 and d_L >= 3) that is LEVEL, and four
of six section-7 brackets change the word (density-profile brackets give s from -0.004 to +0.239). Gate D1 for RR
Lyrae is NOT EVALUABLE (2 stars with parallax/error > 10), which the rule does not count as a fail. Not a win.

**The two halo tracers disagree.** BHB (line of sight, beta and stars from DESI; PENDING, see below) gives s = -0.157
+- 0.053 (A2-corrected), inside LCDM's predicted band and 1.3 sigma below form B's. HR minus HB = 0.25, **3.0 sigma**.
The halo slope is route-dependent at this precision; neither route's word should be read alone.

## Cepheid disc curve: NO VERDICT (DISTANCE SCALE), as frozen

Gate D1 FAILS on DR4: median parallax x d = 0.785 (0.870 with +0.02 mas), 991 stars. It passed on DR3 (0.989).
Checked (`ocr1_d1_diag.py` / `.out`, 12,088 Cepheids matched DR3 to DR4): G, BP, RP, periods and the Wesenheit agree
to 0.006 mag, so the photometric distances are the DR3 ones; **the DR4 parallaxes sit 0.044 mas below DR3's**
(fit p_DR4 = 0.991 p_DR3 - 0.044). So the fail is a DR4 parallax zero-point, not our distances. The frozen word stays
NO VERDICT; as computed:
- curve with A3 (near side only): 215 (5.7 kpc), 233 / 230 (6.6 / 7.5), 240 (8.1), 220-230 from 9.5 to 18.5 kpc;
  the 19.5-35 kpc bin hit the dispersion bound and is NOT MEASURED. No DR4 point at 20 kpc.
- Vc(R0) 240.2 +- 7.2: LFL1 LEVEL, MWB1 NOT DIAGNOSTIC (both footings).
- slopes 15-22 / 15-27.5: -0.016 +- 0.102 (from 15.6 to 18.5 kpc only): MWB1 NOT DIAGNOSTIC.

## BHB (HB): PENDING

This run used the BHB file's own DR3 proper motions for beta (D6); its numbers equal the DR3 rehearsal (V30-60
198.4 / 188.7 / 181.5 / 175.8). P5 labels: LFL1 LEVEL on every row, MWB1 NOT DIAGNOSTIC. The frozen run with DR4 proper
motions was NOT RUN: the owner's queue gave up on the cross-match at 02:15 EST (D7). BHB stays PENDING.

## Other rows (HR file, information)

HR P5_V30 165.7 +- 5.5 reads BOTH EXCLUDED (MWB1 and LFL1, both footings); alt P5_V40 and the alt LFL1 vector read
PREDICTED HALO PREFERRED; alt P5_mean_30_60 reads FRAMEWORK-EXCLUDED under MWB1. All FRAGILE. These sit on the same
rising RR Lyrae curve that disagrees with BHB at 3.0 sigma; the twins showed HR V30 reading about 1.5 % low.
MW24 escape speed: not measured (information only).

## Departures and what is not done

A3 (near-side Cepheids; bound bins dropped) was set after the DR3 rehearsal, before any DR4 number. D1-D6 in
DEPARTURES.md. The RR Lyrae DR3 rehearsal never ran (the queue gave up on that file; HR stands on the twins).
Not checked: why HR rises (the beta it borrows from BHB, the density profile, RR Lyrae distances); the frozen BHB run.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
