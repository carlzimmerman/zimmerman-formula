# BHZ1 result: blind harnesses for G11a (cell D11a-S), G12 and G13a, built and tested on mocks only; lead 5.1 NOT EVALUABLE; audit 5.4

Criteria `FROZEN_CRITERIA.md` committed alone first (12723b80b2, sha256 a67760161a77d1b4db27ea7a968397e4335671c022c0a29d1a1f383dfccb318b).
Programs 2cdfc30aa3 (committed before H13's mocks were read). Departures D1-D3 in `DEPARTURES.md`.

**No gate word moves.** The card stays 9 PASS / 5 FAILS (G0b, G2, G10c, G11a, G12) / 3 NOT DECIDED (G13a, G15, G16) on
each footing (STANDING item 21). No real deciding data were read. Each harness waits for its data, then prints a word on
each footing; a word moves only by Carl's dated decision. kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Cold
dark energy, never a particle.

## Frozen scripts (COMPUTED)

| harness | script | sha256 | README |
|---|---|---|---|
| H11, G11a cell D11a-S | `bhz1_g11a_s.py` | a580380e6b05d69841c279e08b338754e7ac818f6244ad0456f87337766be9ff | `README_G11A_S.md` |
| H12, G12 | `bhz1_g12.py` | 869716ae14fa9bbbcbc9b7d10e3acbf94d1c9ac182c5098e4a3c5d4bf8a7fc57 | `README_G12.md` |
| H13, G13a | `bhz1_g13a.py` | 35b30fc9543efc3def431016d080f457123ae322eef954745d6c7383cd2425d3 | `README_G13A.md` |
| word maps (PROVED) | `BHZ1.lean` | 0bc85ecb7266ee179651b6805dd1c90a7aa476f50b6d79acad5e8b21cf041914 | 24 theorems, exit 0, no sorry, axioms propext and Quot.sound only; `BHZ1_MUTATE.lean` (NOT FALSIFIED mapped to FAILS) exits 1 |

The Lean file proves the word maps as tables, among them: one SPLIT variant can never give PASSES or FAILS for G11a;
a density alone can never make G12 pass; G13a's one-sided reading can only give FAILS or NOT DECIDED. It proves nothing
about the data or the models.

## H11: G11a, cell D11a-S (PRX1 A3). Harness works; all 10 frozen checks pass

- **K3 model reproduction.** The form B stack over LIP1's rebuilt population (265,669 lenses) gives `lip1.json`'s model
  exactly (max rel 0.0, both footings). The LCDM lens term gives KRR1's `components("L")` base to 1.1e-15.
- **Mocks** (20,000 synthetic lenses, N_real 100, 8 % + 0.15 Msun/pc^2 errors). Form B truth: form B PASSES in all
  three variants, both footings; LCDM FAILS; like for like LCDM ONLY. LCDM truth: LCDM PASSES, form B FAILS, FORM B ONLY.
  Null: both FAIL, SHARED FAIL. **Sabotage S1** (G1M times 10^0.185) turns form B from PASSES to FAILS; S2 (covariance not
  positive definite), S3 (cross shear 0.3 of the signal), S4 (40 realisations), S5 (Li et al. named) each give NOT
  EVALUABLE.
- **Seed sensitivity (information), 20 noisy draws each.** With form B exactly true, form B reads PASSES in 10 of 20
  (canonical) and 7 of 20 (alt), CANNOT BE DECIDED in 7 / 9, FAILS in 1 / 2, NOT EVALUABLE (cross-shear control) in 2 / 2.
  With LCDM true, LCDM PASSES in 10 of 20. The rule (every one of five groups within 2 sigma on two data forms, in three
  variants, plus two chi^2 lines) is strict: **at these errors a true model passes only about half the time**. A FAILS
  from this harness is strong; a CANNOT BE DECIDED is expected even when the model is right. A pure-noise profile reads
  FAILS 7-8 times and NOT EVALUABLE 12-13 times in 20 (MUTATE cannot bite on a profile without signal).
- **D2 (post hoc):** the frozen LCDM term (Moster 2013 + Duffy 2008, with A3's CENTRAL shifts) is 8 times form B at
  0.5-1.1 Mpc on this population; half of it comes from the 8 % of lenses above shifted log Mgal 11.5. On real data the
  LCDM word will hang on the top of the mass range.

## H12: G12. Harness works on canonical; two alt known answers were wrong (the rule was right)

- **K0:** today's published list reads **FAILS on each footing**: the density near the Sun on canonical (3.61 sigma),
  the mass inside 50 kpc on alt (Brooks et al.); density 2.34 sigma on alt. Pins of `g12_rule.py`, `mgr1_core.py`,
  `g12_density.py` match.
- **Mocks, canonical:** all known answers come out. A form B curve alone PASSES; with today's list FAILS (the single
  papers stand); a halo curve FAILS with the whole curve against; a curve with a 3 % common error has no whole-curve vote;
  a new density that form B meets turns canonical to NOT DECIDED (never PASSES); alone it is NOT DECIDED. Sabotages: the
  halo curve marked ours, or without correlations, turns FAILS into NOT DECIDED; a non-positive-definite covariance and a
  DR3 file are refused at arrival.
- **Mocks, alt: 2 of the 24 frozen checks FAIL, both on alt.** The form B curve alone and the halo curve alone both read NOT DECIDED,
  because with 2 % per point correlated over 3 kpc the lowest gap a halo could give on alt is -5.9 against the line -9:
  by rule 2 of decision (b) such a curve has no whole-curve vote on alt. The known answers were wrong, not the harness
  (D1). With 2 % independent bins (post hoc, information) alt behaves as expected (form B PASSES, halo FAILS, lowest gap
  -12.5) and both sabotages turn the word. On alt the frozen S1 and S2 could not turn a word.
- **Seed sensitivity (information), 20 draws:** canonical, form B truth PASSES 20 of 20, halo truth FAILS 14 and PASSES
  6 of 20; alt NOT DECIDED 20 of 20 (form B truth) and 15 of 20 (halo truth).
- **For the real data:** while Khoperskov's density (canonical) and Brooks's 50 kpc mass (alt) stand, no new curve can
  make G12 pass; the best a new measurement can do is NOT DECIDED. A curve with points correlated over a few kpc needs
  better than 2 % per point to vote on alt at all.

## H13: G13a under rule 5 as written (one-sided). Harness works; all 9 frozen checks pass

- **Controls.** K0: KiDS-Legacy set with A4's gas reproduces G13A_LEGACY_RAWGAS (canonical Z +1.2562 / +1.5456, line
  +1.256 / +1.546). K0L: LCDM at (1 - b) 0.925 reproduces KLC1 (-2.8089 / -1.6784). K-lin: halving the shear halves the
  measured amplitude exactly (max rel 0). LFX1's lane folder was left clean; no other lane's file was written.
- **Mocks** (the Legacy set with leakage off and its shear scaled per h cell; f* 0.034). FLOOR (data on form B's
  held-baryon floor): Z 0.000 / 0.000 on each footing, **NOT FALSIFIED (ONE-SIDED)**, G13a NOT DECIDED. LTRUE (data on
  LCDM at (1 - b) 0.925): LCDM Z 0 at the central value, -0.80 / +0.24 at 0.85 / 0.95 (canonical h 0.672), so LCDM would
  PASS; form B Z +3.33 / +2.77, still NOT FALSIFIED. **Sabotage BELOW** (data 25 % under the floor): Z -4.24 / -3.43 on
  each footing, the word turns to **FAILS**. NULL (no shear): NOT EVALUABLE (the frozen grader's worker stops; its error
  scales with the measured amplitude). A set naming KiDS-1000 is refused at arrival. GAS-REC (record gas on the FLOOR set):
  Z +2.67 / +2.16, still NOT FALSIFIED.
- **What this shows about the gate (COMPUTED on mocks).** Under rule 5 as written the harness cannot tell LCDM truth from
  form B truth: both read NOT FALSIFIED. The only word G13a can still earn from shear is FAILS, and only if the data fall
  more than 2 sigma below the held-baryon floor. This is the decision of 21 December at work, not a new finding; a
  two-sided G13a needs the baryons out to turnaround and a new registered reading.
- **Grader property, stated.** ZN4's sigma is proportional to the measured amplitude (halving the shear halves sigma), so
  a low measurement carries a small error and falls below the floor sooner than a symmetric error would allow. Inherited,
  unchanged.
- Today's like-for-like word stays CANNOT BE DECIDED (no D13-L1 or D13-L2); the LCDM words above are information at the
  record-only (1 - b) values 0.925 / 0.85 / 0.95.

## 5.1: the DESI DR1 groups lead (DGA1). NOT EVALUABLE

Information only: DGA1's audited slope (+0.025 to +0.058 dex per standard deviation of the quiescent satellite fraction,
13,226 groups; REPORT.md) was already seen. The trapping condition was checked against FROZEN_CRITERIA section 4 before
any mock, and it cannot be stated for DESI groups without free choices:

1. **What it labels.** |v - u_k|^2/2 + s H_k < P_k (LBL1's frozen page, rule 1) says which halo holds a *bit of cold
   charge*. It says nothing about a galaxy. Which bits of a satellite must be held by the group for the satellite to
   count as trapped is a choice.
2. **Trapped to quiescent.** No rule on the record ties the label to star formation. Whether a trapped satellite
   quenches, and after what delay, would be set by hand (and a delay would be fitted to DGA1's slope, which is seen).
3. **P_k of a group.** Under rule 5 as written a group holds 5.41 times the baryons that *fell in*, which is not
   measured (STANDING item 14). P_k lies anywhere between the floor (held baryons) and an unknown total: a free number
   per group.
4. **u_k.** The frame the push carries is fixed for a halo that moves as one body (its velocity), but for an infalling,
   unrelaxed group it needs the velocity field of the group's cold charge, which no catalogue gives.
5. **The rule has no word.** LBL1's page is not committed as a result (its control K2 missed, 4.2 % against 3 %); LBL2
   (0d13718cec) is still running.

**What would make it evaluable:** a committed halo rule with a word (LBL2 or a successor); a rule, derived and
registered before use, that maps the held or let-go state of a satellite's cold charge to its star formation with no
fitted delay; a measured or derived amount of fallen-in baryons per group (e.g. kinetic SZ out to turnaround). With those,
a forward mock on an infall model and an LCDM infall-time / assembly-bias control could be frozen and run. No mock and no
LCDM control was run here; a head-to-head needs both sides.

## 5.4: audit of sealed prediction tables for Euclid calibrated shear and Gaia DR5 (read-only; nothing edited)

| table (commit) | predicts | zero tunable parameters? | both footings, full precision? | seed sensitivity | hash seal |
|---|---|---|---|---|---|
| SP1 `rebuild_2026_10_22/SP1_sealed_lensing_step/` (1048b648fa, seal 405bedd901) | lensing step at 0.5 Mpc, 0.471 / 0.429 | **no**: switch 10^12.3, refit M200 relation, hot gas 0.5 M* from earlier fits; names kappa FITTED, not 5.41 or L* | yes | deterministic, n/a | yes, matches; route retired 11-01 |
| SP2 `rebuild_2026_10_22/SP2_sealed_basin_lensing/` (bfd2b9ac3a, seal 568aa930c6) | environment step at 0.3 Mpc, 0.484 / 0.442 | **no** (SP1's machinery); kappa only | yes | deterministic | yes, matches |
| LTP1 `closure_2026_11_19/LTP1_late_type_lensing_prediction/PREDICTION.md` (6557697bdc; zenodo.24378652) | stacked amplitude A = 1.00, window [0.891, 1.122], Euclid DR1 eligible | says "no free constant" but carries +0.15 dex mass offset and a fitted gas relation; kappa only | yes | deterministic (jackknife errors) | no hash on the file; deposit manifest has file hashes |
| Euclid null `prep_2026/cluster_kink_spec/PREREGISTRATION_EUCLID_NULL.md` (f617640aeb) | no cluster kink (kink below Euclid's 0.4 Mpc floor; 0 sigma power) | claims footing-free; **names none of kappa, 5.41, L*** | **rounded only** (9.36e-11 / 1.13e-10) | deterministic | script hashes, not the file |
| DR5PRE1 `prep_2026/gaia_dr5_prep/PREREGISTRATION_DR5_CLEAN_SUBSET.md` (6a5ce50b62; zenodo.24764094) | gamma 1.0725 / 1.0900, low-RUWE third | **no**, and says so (subset chosen after DR4 was seen); kappa only | **rounded only** (9.36e-11 / 1.13e-10) | **partial**: K = 50 seed mean for one systematic; the fit's last cut hangs on one seed, not reported (flagged later by the WCN1 draft) | facts json sha256; no hash on the file |
| QW13 `qwen_4_push/AGENTS_2026_12_12/QW13_DR5_PREREG/` (47d6f89882, table add6c00460) | decision table for G2 / G15 on DR5 | a rule, not a number; names kappa, 5.41 and L* FITTED | yes, exact | partial: sigma_fit = max(profile, realisation rms), 20-seed fractions as information | cites pipeline and scorer sha256; table unhashed |
| PRX1 sections 1-3, 6 (fb44915e6e) | outcome-to-word rules for D11a, D13-B, D15 | a rule; kappa and 5.41 FITTED, L* under "does not change" | yes, exact | not addressed | Lean certificate; file unhashed |

Not sealed, for the same data: `real_research/DATA_GATE_PREREGISTRATION_2026.md` (Euclid lensing RAR gate; one footing,
admits a free O(1) and a set M/L); `campaign_fresh_gravity/CFG491_differentiators/README.md` (one footing);
`closure_2026_11_12/DPR1_distinctive_predictions/` (dates only); WB1 (restates QW13); DR5F1 and WCN1 drafts ("not in force").

**Gaps.** (1) No Euclid or DR5 table has zero tunable parameters. (2) Only QW13, WB1 and PRX1 name all three fitted
values; SP1, SP2, LTP1 and DR5PRE1 name kappa only; the Euclid null names none. (3) The Euclid null and DR5PRE1 print the
footings rounded (9.36e-11 / 1.13e-10). (4) DR5PRE1 does not report its single-seed dependence. (5) Only SP1 and SP2 put a
hash on the prediction file itself. (6) None of them has a harness of the BHZ1 kind (declared input, arrival check,
mocks, sabotage); this lane builds none for Euclid or DR5. Found by a read-only search agent and checked here on the
footing lines of DR5PRE1, LTP1 and the Euclid null; the SP1 / SP2 hashes were recomputed by the agent.

## Tags

PROVED: the word maps (`BHZ1.lean`). COMPUTED: every mock word, control and seed count above (scripts and sha256 above;
outputs `bhz1_g11a_s.out`, `bhz1_g12.out`, `bhz1_g13a.out`, `diag_lcdm_top.out`; H13's run took 69 minutes on a shared machine, 19 grader jobs). POSTULATED: nothing new. FITTED: kappa =
1/2, 5.41, L* (inherited). The harness reading of rule 5 for G13a's like-for-like words, and the LCDM CANNOT BE DECIDED
row of H11, are this lane's readings where PRX1 is silent (flagged in the criteria).

## Open

- Real data for every harness. H11: a D11a-S dataset (none on record). H12: a published DR4 curve with covariance, or a
  second density. H13: survey-team per-cluster shear on the eRASS1 clusters from DES, HSC, UNIONS or Euclid, an outer gas
  profile reduced to (F, s), and D13-L1 or D13-L2 for the LCDM side.
- H13 has no noisy realisations (cost); H12's alt mocks need a better curve than frozen to test the sabotages (D1).
- 5.1 stays NOT EVALUABLE until the halo rule has a word and a registered quench rule exists.

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
