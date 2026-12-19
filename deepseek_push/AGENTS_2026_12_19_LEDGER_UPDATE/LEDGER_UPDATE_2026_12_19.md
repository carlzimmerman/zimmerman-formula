# DOOR LEDGER — update 2026-12-19

Revised closing table and door-by-door status after the 2026-12-18/19 lanes (P1B, P1C, P1D, P3,
CL5, R1–R4 and R1's gas-M/L review), against `AGENTS_2026_12_18_DOOR_LEDGER/DOOR_LEDGER_2026_12_18.md`
(**DL**) and its `LEDGER_UPDATE_2026_12_18b.md` (**U18b**).

**Information only; adopts nothing; moves no gate word; footings are never pooled** (canonical
`a0 = 9.360324825027975e-11`, alt `a0 = 1.1312035414413022e-10` m s^-2). kappa = 1/2, the share
`5.41` and `L*` stay **FITTED**. Every number below is quoted from a lane file and tagged; nothing
is added to the record.

## Source key (new since DL)

| tag | file |
|---|---|
| **P1B** | `deepseek_push/AGENTS_2026_12_18_P1B_COLOUR_ML/P1B_memo.md` |
| **P1C** | `deepseek_push/AGENTS_2026_12_18_P1C_ML_CALIBRATION/P1C_memo.md` |
| **P1D** | `deepseek_push/AGENTS_2026_12_18_P1D_WISE_ML/P1D_memo.md` |
| **P3** | `deepseek_push/AGENTS_2026_12_18_P3_AGEPROXY/P3_memo.md` |
| **CL5** | `deepseek_push/AGENTS_2026_12_18_CL5_WINDOW_LEAN/CL5_memo.md`, `compile.txt` |
| **R1** | `deepseek_push/AGENTS_2026_12_18_R1_ROBUSTNESS/R1_robustness.md` |
| **R1g** | `deepseek_push/AGENTS_2026_12_18_R1_ROBUSTNESS/R1_REVIEW_GAS_ML.md` (2026-12-19) |
| **R2** | `deepseek_push/AGENTS_2026_12_18_R2_PROXIES/R2_robustness.md` |
| **R3** | `deepseek_push/AGENTS_2026_12_18_R3_POINTWISE/R3_pointwise.md` |
| **R4** | `deepseek_push/AGENTS_2026_12_18_R4_RADIAL/R4_radial.md` (**PROVISIONAL**) |
| **R5a** | `deepseek_push/AGENTS_2026_12_19_R5_RADIAL_CONFOUND/r5a_anchor.json` (no memo; unadjudicated) |
| **HTEA1** | `closure_2026_12_18/HTEA1_horizon_trace_action/HTEA1_ACTION.md` |
| **ASYMP1** | `closure_2026_12_19/ASYMP1_asymptotic_safety/FROZEN_CRITERIA.md` (charter only, no result) |
| **V24L** | `qwen_4_push/QW_MONKEY_LAB/click_runs_v4/v24/progress.jsonl` (live run) |

DL's tags (FC, CA6, AUD, CL4, CL4R, DWS, CL1R, CL2, CL3, CL3A, P1, P1R, MI, AK, AFA1, NRM1, HOL1,
SK, V24) keep their DL meanings.

---

## 0 · Board, and what this file does and does not do

**Board unchanged: 11 PASS / 4 FAILS / 2 NOT DECIDED = 17.** FAILS: **G0b** (FAILS — POSTULATED),
**G2**, **G10c**, **G11a**; NOT DECIDED: **G15**, **G16**. **Reachable maximum 14/17 = 17 − 3**
[FC §50–§52; CA6 §0]. §42's printed 10/5/2 table is still stale and still superseded [CA6 I1].

**No gate word moves in this update, and none is proposed.** Of the 21 rows of DL §4, six are gate
rows (rows 1–6) and they are row-for-row unchanged. Rows 7–8 are the kappa chapter, 9–19 the
constant-a0 and GQS1 chapters, 20–21 the click searches. What the 2026-12-18/19 lanes moved is
**rows 9–14** (one of them downward), the *content* of rows 15–18, and the evidence line of rows
7 and 21. One **new** door is admitted (row 22, D12), and one DL "CLOSED" is downgraded to
"closed on one statistic, reopened in-repo" (row 9, D1b).

Traceability note: FC §52 already carries P1B, P1C, P3, P1D and R1–R4 as information-only bullets
(same numbers); this file is a **door-level reading** of those same files plus R1g, not a second set
of results. Where DL and U18b disagree, DL's numbers are kept and the conflict is logged in §5.

Status vocabulary is DL's, unchanged: **CLOSED** = no route left inside the record;
**OPEN-WITH-NAMED-DATUM** = a specific external datum (or a dated criterion change) is named and
absent; **POSTULATE** = only a declared axiom or owner move can carry it; **OPEN — NO NAMED
DATUM**. Two qualifiers are added (labels, not new statuses, and not board words):
**DATUM-ARRIVED-NOT-DECIDING** (the named datum has landed and does not settle the door) and
**PROVISIONAL** (lane's own word; adjudication in flight).

---

## 1 · The 21 rows, revised

| # | door | status 2026-12-18 | status 2026-12-19 | what changed, and why |
|---|---|---|---|---|
| 1 | **G0b** | POSTULATE (word stays `FAILS — POSTULATED`) | **unchanged** | Nothing in the 12-18/19 lanes touches the flux clause or `D_3 >= 1`. HTEA1 (`PROBE-EQUILIBRIUM-ACTION-EXISTS`, 18 Lean theorems) fixes a *variance* with a new Horizon Trace Charge, whose own text says it "is a new principle, not a theorem of GR/QFT" and verdict `KAPPA-FITTED-UNCHANGED` — a fourth declared-principle route, not "the action's own data" that G0b's DERIVED branch needs [HTEA1]. |
| 2 | **G2** | OPEN-WITH-NAMED-DATUM | **unchanged** | No new `gamma_hat`; the filed ladder still gives `z_N = +2.185622 / +2.753560`, never 3, and the adopted table still has no PASS cell [CA6 §2]. v24 has not reached key `G2\|*` (only `ALL\|alt` started) [V24L]. |
| 3 | **G10c** | CLOSED under the strict count; OPEN-WITH-NAMED-DATUM under the permissive reading | **unchanged** | No new HUD, no measured AGC 114905 distance. The 2026-12-19 wait sweep is in flight with `_raw/` only and no memo, so the four waits stand as DL §1 "NOT ARRIVED". Reading still 0.145/0.184 dex short [CA6 §3; DL I5]. |
| 4 | **G11a** | CLOSED | **unchanged** | Frozen universal clause, `0.90 F = 0.505602 > A = 0.438216`; V2 failed 3 of 4 conjuncts [CA6 §4]. D14 alt search closed with no pass (100k soft kill honoured) [SK]. |
| 5 | **G15** | OPEN-WITH-NAMED-DATUM | **unchanged** | DR5 not before end-2030; unreachable at the filed value for any `sigma_b`; the 12-18-19 lanes add no wide-binary datum [CA6 §5; DWS §4]. |
| 6 | **G16** | OPEN-WITH-NAMED-DATUM + derivation | **unchanged** | `B1 blind = NO`, `B2 independent = NO`, no record-anchored shape equation, no dated adoption of G16-P [CA6 §6; DL I11]. |
| 7 | **kappa = 1/2** | POSTULATE (TVP-T) | **unchanged** | Two new kappa lanes and neither moves the word: HTEA1 obtains `sigma^2 = G rho c^2/12` from a declared HTC and states "does **not** derive kappa from first principles … kappa = 1/2 remains FITTED" [HTEA1]; ASYMP1 (Reuter fixed point, `kappa = sqrt(lambda*)`, and the `kappa = d_s/4` bridge) has frozen criteria and a script but **no result file** [ASYMP1]. |
| 8 | **kappa rival separation** | OPEN-WITH-NAMED-DATUM | **unchanged** | Still needs a ~1 % `a0` measurement separating 1/2 from 0.5106 / 0.4901 [AK]. No new `a0` measurement. |
| 9 | **D1** local density response | CLOSED | **DOWNGRADED: CLOSED ON THE POOLED STATISTIC ONLY; reopened in-repo as D1b** | The between-galaxy slope is robust (R1/R2/R3, below), but R4's per-galaxy within-galaxy slope of `log10 a0_eff` on `log10(SBdisk+SBbul)` is **-0.101 ± 0.030** on the same points and the same form-B inversion, **3.0σ** from CL3's pooled fixed-effect **-0.0070 ± 0.0062** [R4; CL3; CL3A §1]. DL's "no route left inside the record" is no longer true: the reconciliation is an in-repo computation. |
| 10 | **D2** Gibbs-state channels W1–W11 | CLOSED | **CLOSED, now Lean-certified in part** | CL5 certifies the window lemma: 13 theorems, exit 0, axioms `{propext, Classical.choice, Quot.sound}`, 0 sorry, `CL5_MUTATE` 13 errors, `BUILD: READY`; floor from Hölder p=q=2, ceiling `+0.06247`, `0.271 > 2.7 x 0.0981` [CL5; compile.txt]. Not certified: the Gaussian one-point law (TVP-2), the `d = 1` ceiling over anisotropic covariance (a 54-point grid), the noncentral-chi moments (Python), the data [CL5]. |
| 11 | **D3** latent clock `a0 e^{kappa theta}` | POSTULATE | **POSTULATE, weaker** | P3 removes the postulate's only lever: no age proxy tested reaches even SBeff's 0.100 dex/SD, against the 0.217 the single clock needs (best D4000_n `+0.044 ± 0.044`) [P3]. R4 offers a non-clock carrier (radius) on a provisional basis [R4]. |
| 12 | **D4** fitted-M/L-distance freedom | CLOSED | **CLOSED (scope unchanged), with a scope warning** | P1's fixed-`Upsilon`, fixed-distance fits stand and were reproduced byte-identically [P1R]. But D4 only excludes the *freedom*: the same 153 rows now carry a measured M/L–SBeff response (D5) and a provisional radius confound (D12), so D4 must not be quoted as evidence that the anomaly is real. |
| 13 | **D5** true M/L–SBeff trend | OPEN-WITH-NAMED-DATUM | **OPEN — DATUM ARRIVED, NOT DECIDING** | The named datum landed three times: published SPS relations (P1B), the empirical calibration band (P1C), and WISE II per-galaxy colour masses, 101/153 (P1D); plus a full-sample M/L-trend test with a gas split (R1g). Correlated slope: `+0.094 ± 0.052` control -> `+0.081 ± 0.053` (empirical, β 0.23) -> `+0.053/+0.016/-0.000` (SPS β 0.467/0.849/1.289); WISE subset `+0.0565 ± 0.0453` -> `+0.0255 ± 0.0539`; full sample `+0.131 -> +0.035 ± 0.035` at γ 0.10. It does not close: the calibrations disagree by a factor 2–8 in β, every dataset samples the bright half where the slope is smallest, and no measured `dlog Upsilon/d(B-V)` at the required ~0.05 dex exists. Residual datum narrowed, not removed. |
| 14 | **D6** clean age proxy (P3) | OPEN-WITH-NAMED-DATUM | **OPEN-WITH-NAMED-DATUM, NARROWED; measured null on the tested samples** | P3 ran. No proxy gives 0.217 dex/SD: D4000_n `+0.044 ± 0.044` (4.0σ short), Hα `-0.049`, sSFR `-0.059`, `[3.6]-[4.5]` `+0.007 ± 0.033`; on the 95 galaxies where SBeff is at full strength (`+0.148 ± 0.043`) the age colour is orthogonal (r -0.03) and SBeff keeps its whole slope [P3]. Not CLOSED: the decisive form (global/integrated, on the low-SB tail) is absent — the strongest proxy is a 3"-fibre nuclear D4000 (3.4 % of R_eff) on the half where SBeff is weakest (0.075 vs 0.150 in the complement) [P3 §2, §7]. |
| 15 | **D7** cluster sign reversal (P4) | OPEN-WITH-NAMED-DATUM | **unchanged, better specified** | Not runnable on disk: SPARC holds UMa (fD = 4) and no other cluster; a Virgo/Fornax/A1367 sample is a new catalogue, not a SPARC cut [U18b §D7]. UMa is not the anomaly's carrier: excluding it *raises* the slope to `+0.1622 ± 0.0389` (n 127) [R1]. |
| 16 | **D8** nonlocal kernel | OPEN — NO NAMED DATUM | **unchanged, narrowed to one regime** | The single-square-root kernel table leaves one live regime: a potential-level kernel (`a0 ∝ sqrt(Phi)`) gives 0.25, 3.4σ from the raw `0.1312 ± 0.0345` but 0.35σ from the fixed-mass `+0.2302 ± 0.0571` [U18b §D8]. The local (`l << galaxy`) regime is now killed by **sign**, not just size: a0_eff rises outward (`+0.233 ± 0.058` per dex R) while SB falls (`-2.40 ± 0.09` per dex), so a local `Sigma`-coupling would need the opposite slope [R3; R4]. |
| 17 | **D9** GQS1 formation clock | POSTULATE (standing) | **unchanged** | The named route to a law ("direct age/formation-time measurement", MI) is still absent and its coverage is now measured: CALIFA eDR3 gives global ages for **7 of 153**; no SPARC age catalogue exists [P3 §1, §6]. |
| 18 | **D10** GQS1 unmodelled baryons | OPEN — NO NAMED DATUM | **unchanged** | QW20 excluded only modelled hot gas and the old-population M/L; a cold/intragroup component at the required level is still not excluded and no catalogue is named [MI]. |
| 19 | **D11** GQS1 colour-mix estimator | OPEN — NO NAMED DATUM (least likely) | **unchanged** | Survives the aperture/phase-space/structure/velocity-bias screens; no test named [MI]. |
| 20 | **D14** alt own-footing click (G11a, alt) | CLOSED (soft kill) | **unchanged** | No corrected own-footing pass in 100k gens on `G11a\|alt`; v22/v23 stopped at gen 1,144,968 / 1,151,563 with the alt best 0.6646796 vs null 0.8282766 [SK]. |
| 21 | **v24** click (ALL, G13a, CENTRES, G10c, G2) | OPEN (running) | **OPEN (running; frontier reported, no pass)** | Live: last progress line `gen 1841400, key "ALL\|alt", best 0.8874083986608565, null_best 0.9539258742747426, evals 736560400, t 07:59:01` (2026-12-19) [V24L]. Against the frozen rule (`sealed < 0.8 x null`), the frontier is **0.930 x null**: 0.88741 > 0.76314, short by 0.124 in the search statistic (16 %) — farther from a click than v22/v23's alt best (0.66468/0.82828 = 0.802 x null, 0.3 % short) [SK; V24]. 9 of the 10 keys have not been started, and the frozen per-key soft kill (100,000 gens) is exceeded 18.4x on `ALL\|alt` with no stop (appendix I13). |

### 1a · New row admitted by these lanes

| # | door | status | why it is a door |
|---|---|---|---|
| 22 | **D12** radial/aperture confound | **PROVISIONAL — OPEN** (R4 flagged; R5 running) | R4: `rmed` correlates with `log SBeff` at **r = +0.566** (slope 0.288 dex/dex; mean rmed 0.99 vs 0.56 kpc in the high/low halves); correcting every galaxy's median `log10 a0_eff` to a common radius with its own `sR` gives a SBeff slope of **+0.0042 ± 0.0475** — the whole slope [R4]. If it survives R5, the carrier is "a0_eff evaluated at different physical radii", not a surface-brightness response, and rows 9, 11, 13, 14 and 16 all change meaning at once. R5 has scripts and an unadjudicated anchor JSON, no memo [R5a]. **Neither D1's pooled null nor D4's fit-freedom closure is withdrawn; what changes, if D12 survives, is what they mean.** |

---

## 2 · Door by door

### 2.1 D5 — the datum arrived three times and did not decide

**What was named on 2026-12-18:** "a deciding test needs an external per-galaxy M/L (e.g.
colour-based) rather than a fixed value or an assumed power law" [P1R]. **What landed:**

1. **P1B** — the four McGaugh & Schombert 2014 Table 7 NIR relations applied per galaxy on the
   87/153 with RC3 `(B-V)_T`: `f_i = 10^{beta_ML [(B-V)_i - mean]}`, `Ud = 0.5 f`, `Ub = 0.7 f`,
   distance fixed. Control exact (`max |d log10 a0| = 0.00e+00` on all 87, all three noise models).
   Correlated, all 87: `+0.0946 ± 0.0515` -> `+0.0525 ± 0.0557` (Portinari 0.467) /
   `+0.0156 ± 0.0589` (Into & Portinari 0.849) / `-0.0003 ± 0.0653` (Zibetti 1.289). Colour-shuffle
   control: `0.137 ± 0.025` / `0.161 ± 0.050`, so the real B−V–SBeff pairing is required.
   `d(B-V)/dlog10 SBeff = 0.1929 ± 0.0182` (r 0.75) [P1B §3c, §5e].
2. **P1C** — the empirical literature has **no measured** `dlog Upsilon_3.6/d(B-V)`: only nulls with
   quoted scatter (M&S14 0.47, "all galaxies within 0.1 dex"; M&S15 BTFR 0.45, 0.12 dex; Meidt
   et al. no B−V term at all) and one semi-empirical trend (S+19, 0.45 -> 0.60). Converted with the
   observed colour span: `beta_ML = 0.13–0.27`, `gamma = 0.025–0.053`, i.e. **2–8x shallower** than
   Table 7. Re-run at β 0.23: correlated `+0.0944 ± 0.0518 -> +0.0811 ± 0.0524` (all 87),
   `+0.1101 ± 0.0540 -> +0.0850 ± 0.0545` (intersection n 62), paired `-0.0250 ± 0.0068` (z -3.7);
   with `(B-V)_oT` the reduction is 0.004–0.008 dex [P1C §3a, §3d].
3. **P1D** — WISE II (Duey et al.) per-galaxy colour-based M/L (g−W1) for **101/153**, median
   M/L(W1) 0.600 (0.51–1.11), applied as a fixed per-galaxy factor. Correlated control on the same
   subset `+0.0565 ± 0.0453` (n 79) -> `+0.0255 ± 0.0539` (n 75), paired `-0.0417 ± 0.0194`
   (2.1σ); `dlog10(ML)/dlog10(SBeff) = +0.0843` [P1D].
4. **R1g** (2026-12-19, the only test on the full 153) — a plausible true-M/L trend
   `M/L x (SBeff/median)^g` applied to the stellar part only, with the gas fraction per row:
   `+0.131 -> +0.085` (g 0.05) -> `+0.035 ± 0.035` (g 0.10); gas-poor `+0.095 -> -0.033`;
   gas-rich (fg > 0.5) `+0.204 -> +0.167 ± 0.079`, fg > 0.7 `+0.292 -> +0.270 ± 0.128`, where "an
   M/L trend can fake only +0.02 to +0.03" [R1g].

**Can the door close on this? No — three independent reasons.**

- **The three calibrations straddle the line, they do not agree.** P1B's β 0.467–1.289 drives the
  correlated slope to 0.016–0.053; P1C's empirical β 0.13–0.27 gives 0.081; P1D's measured γ 0.084
  implies ~0.08. The kill band (β 0.15–0.22) corresponds to 0.076–0.112 dex of M/L variation — the
  same size as the scatter the null calibrations themselves quote (0.10–0.12 dex) [P1C §2]. A null
  with 0.12 dex scatter cannot exclude an 0.08–0.11 dex trend: the literature, as printed, cannot
  decide at the required precision.
- **Every delivered dataset covers the half where the anomaly is smallest.** P1B's 87 colour
  galaxies: `+0.0944 ± 0.0518`, while the 66 *without* colour give `+0.1464 ± 0.0556` [P1B §1,
  p1b_analysis.out]. P1D's WISE subset control is `+0.0565 ± 0.0453` against `+0.1143 ± 0.034` on
  the 153 — 1.25σ on its own, so the WISE test is under-powered before any M/L is applied [P1D].
  P3's SDSS-spectrum sample is the same: `+0.0749 ± 0.0673` vs `+0.1495 ± 0.0408` in the complement
  [P3 §2] (table in §3 below). The 52 galaxies WISE does not cover are the low-SB tail where the
  slope lives.
- **No measured slope exists at the precision that matters.** P1C's own conclusion: "the literature
  cannot decide the question at the required precision"; what is needed is a measured (non-SPS)
  3.6 μm M/L–colour slope at ≲0.05 dex [P1C §5].

**Status: OPEN — DATUM ARRIVED, NOT DECIDING.** Residual datum (narrowed): a measured
`dlog Upsilon_[3.6]/d(B-V)` at ≲0.05 dex, or WISE II (or equivalent) coverage of the missing 52
low-SB galaxies. Owner decision also required: which NIR calibration is canonical — flat (M&S14
revised Bell / Meidt), shallow empirical (S+19), or SPS Table 7. Note the point estimate moves
**below** CL4's 0.10 line under the empirical calibration (`+0.081 ± 0.053`, 0.36σ below), so the
fair statement is "the anomaly is moved onto the line, not shown to survive above it" — see
appendix I21.

### 2.2 D6 — P3 ran, and the proxies are weaker, not stronger

P3's own numbers, all reproduced from `p3_ageproxy.py`: D4000_n `+0.1807 ± 0.1812` per unit
= `+0.044 ± 0.044` dex/SD (n 46) against CL4's `+0.900` per unit (4.0σ); Hα `-0.0806 ± 0.0716`
per dex = `-0.049` dex/SD (right sign, 3.9σ short); spec-sSFR `-0.0591 ± 0.0517` per dex =
`-0.059` dex/SD; `[3.6]-[4.5]` `+0.0580 ± 0.2743` per mag = `+0.007 ± 0.033` dex/SD (n 95);
2σ caps `D4000_n <= 0.13` and colour `<= 0.072` dex/SD. On the 95 galaxies where SBeff is at full
strength (`+0.1479 ± 0.0428`, z 3.46), the joint fit leaves SBeff at `+0.148 ± 0.043` and the colour
at `+0.082 ± 0.260`; the two proxies are orthogonal (r -0.03) [P3 §3, §4].

**Status: OPEN-WITH-NAMED-DATUM, NARROWED; the null on the tested samples is recorded.** It is not
CLOSED for the reason the ledger's own vocabulary requires: the deciding form of the datum has not
arrived. Sample D is a **3"-fibre nuclear** D4000 (3.4 % of R_eff, max 8.4 %) and is the half where
the SBeff slope is weakest (`+0.0749 ± 0.0673` vs `+0.1495 ± 0.0408`), and sample C's colour is a
crude proxy that reverses sign inside early types (`T <= 6`: `-1.656 ± 0.615`, -2.7σ) [P3 §5].
P3 names what would close it exactly: a **global (integrated) D4000_n or full-spectral-fit SSFR for
the ~107 galaxies without a usable nuclear value** (82 have no SDSS spectrum; CALIFA eDR3 7/153;
GSWLC-2-type catalogues cut at z > 0.01) [P3 §7].

**Consequence for D3, stated plainly.** CL4's clock reading needed SBeff to be a 46 %-efficient
projection of `s_q`. P3 measures the efficiency ladder and it is inverted: no age proxy is as
efficient as SBeff, and all are ~a fifth of the prediction. So the single-clock unification does
not get its missing factor; the gap widens 2.2x -> ~5x [P3 §7]. D3 stays a POSTULATE and is now a
postulate *with no observational lever*. It is not thereby refuted — a postulate needs no lever —
but nothing in the record can now calibrate `theta`.

### 2.3 D4 — unchanged, but it is not evidence that the anomaly is real

P1's three fits stand: correlated `+0.1143 ± 0.034` (n 112, `sigma_int 0.220`), independent
`+0.1131 ± 0.040` (n 141), floor `+0.0526 ± 0.041` (n 105), with `Upsilon_d = 0.5`, `Upsilon_b = 0.7`,
`Upsilon_g = 1` and the distance fixed; all three JSONs reproduced byte-identically by the review
[P1; P1R]. The distance split is unchanged (TRGB `+0.144 ± 0.068`, Hubble flow `+0.125 ± 0.048`,
UMa `-0.040 ± 0.074`) [P1 Addendum].

What changed is the **inference drawn from it**:

- The door excluded the *freedom*, not a *trend* — P1R said so on 2026-12-18 and P1B/P1C/P1D have now
  measured the trend. P1's headline "the anomaly's carrier must be real" is "stronger than the data
  allow" [P1R].
- R4 (PROVISIONAL) proposes a carrier that is neither M/L, distance, nor surface brightness: the
  radius at which a0_eff is evaluated [R4]. If R5 sustains it, D4's closure remains true and becomes
  irrelevant to the anomaly's interpretation.

**Status: CLOSED (unchanged), scope warning attached.** Cite it for "not fitted-M/L/distance
freedom", never for "the anomaly is physical".

### 2.4 D1 — the pooled null does not reproduce per galaxy (D1b, in-repo)

The between-galaxy side is as robust as DL says, and more so:

- `+0.1312 ± 0.0345` (n 153), bootstrap `[0.0598, 0.1961]`, Spearman `+0.294` (p 2.2e-4), Kendall
  `+0.203` (p 2.0e-4), Theil–Sen `+0.1277 [0.0606, 0.1947]`, permutation p < 2.5e-4, 5 % winsorized
  `+0.1069 ± 0.0283`, leave-one-out `[0.1197, 0.1398]` [R1].
- Proxy-consistent: SBdisk `+0.1349 ± 0.0385`, `Mb/(2 pi R_eff^2)` `+0.1741 ± 0.0455`, lab `Sigma_b`
  `+0.0813 ± 0.0687`; gas surface density null `-0.0973 ± 0.1982` (r -0.04) [R2].
- Not a tail artefact: dropping the 5 % lowest/highest SBeff gives `+0.1186 / +0.1255` [R1].
- Attenuation negligible: reliability 0.99954, corrected `0.13131 ± 0.03454` [R2].
- Shape unresolved: quadratic `-0.090 ± 0.054` (1.7σ), tertiles `+0.193 / -0.084 / +0.221`
  (non-monotone), **but** the half-split is steep: low-SBeff `+0.4530 ± 0.1307` vs high
  `+0.0617 ± 0.0834`, a 2.5σ step [R1; R2].

The within-galaxy side is where DL's CLOSED breaks. CL3's figure is a **pooled fixed-effect** slope,
`-0.0065 ± 0.0061` in the memo (`-0.0070 ± 0.0062`, 2700 pts/151 gal, in the audit recompute), and
it is **not reproducible as a per-galaxy mean**: R4 computes, per galaxy, the OLS slope of
`log10 a0_eff` on `log10(SBdisk+SBbul)` for `SB > 0` points — the same inversion (form-B), the same
points family — and the unweighted mean over 151 galaxies is **`-0.1011 ± 0.0299`**, **3.0σ** from
`-0.0070 ± 0.0062` [R4; CL3; CL3A §1]. The two differ only in weighting (pooled variance-weighted vs
equal-per-galaxy), and a 14x gap between weightings means the galaxies with the widest SB lever arm
have near-zero slopes while the typical galaxy does not.

**Status: D1 CLOSED only for the pooled statistic; D1b reopened.** The reconciliation is an in-repo
computation, not a datum: re-run the CL3 fixed-effect regression and the per-galaxy mean on the same
mask, report the per-galaxy weight distribution, and state which one answers D1's question ("does
the local density set a0_eff?"). R4's own reading is right that this is "not the CL3 local-SB
result", but "different statistic" is a label, not a reconciliation. (Note R4's radial *correction*
— the part that matters for D12 — is the provisional piece; the per-galaxy sSB mean is a plain
statistic and is the piece that creates the D1 tension.)

### 2.5 D2 — Lean-certified window

CL5 certifies what DL §3.2 asserted. Theorem list: `cs_integral`, `cs_discrete`,
`iso3_kappa_half`, `d1_kappa_sq`, `ceil_ratio_sq`, `floor_ratio_sq`, `floor_bounds`, `ceil_bounds`,
`kappa_pt_lt_half`, `half_lt_d1_kappa`, `moment_floor`, `span_over_window`, `observed_span_gt` —
13 theorems, exit 0, axioms `{propext, Classical.choice, Quot.sound}`, 0 sorry; `CL5_MUTATE.lean`
errors on all 13; `BUILD: READY` [CL5; compile.txt]. The certified content: the Hölder p=q=2 floor
`E|A| <= sqrt(E A^2)` (probability-measure and finite-sample forms), `kappa_PT sqrt(3 pi/8) = 1/2`
and `kappa_PT sqrt(pi/2) = 1/sqrt 3` with `kappa_PT = sqrt(8 pi/3)/(2 pi) = 0.460659`, the endpoint
brackets `0.9213 < kappa_PT/(1/2) < 0.9214` and `1.154 < 2/sqrt 3 < 1.156`, the bracketing
`kappa_PT < 1/2 < 1/sqrt 3`, and `0.271 > 2.7 x 0.0981`.

What is **not** certified, and therefore what D2's CLOSED still rests on as assumption: that the
field's one-point law is Gaussian with these moments (TVP-2); that `d = 1` is the ceiling over the
whole Gaussian family including anisotropic covariance and coherent mean (a 54-point grid, not
Lean); the noncentral-chi moments (Python quadrature); and the measured 0.271 dex span [CL5].
**Status: CLOSED, now with a proof of the algebra and a named list of the assumptions.**

### 2.6 D3, D7, D8, D9–D11

- **D3** (POSTULATE): the cost is unchanged in form and worse in fact. It still needs
  `theta = (1/4) ln(SBeff/S_0) = z(s_q)`, i.e. one SD of `s_q` equivalent to 1.74 dex of SBeff
  (factor 55), measured nowhere [CL4 §4.4]. P3 adds that no proxy in hand is more efficient than
  SBeff, so the 46 %-efficiency calibration has no measured anchor [P3]. R4 adds a competitor
  (radius) that needs no new sector [R4]. Still a POSTULATE; now one with no lever and a rival.
- **D7**: unchanged and un-runnable on disk [U18b §D7]; UMa's own slope is `-0.040 ± 0.074` (n 21
  correlated) and removing UMa *increases* the full-sample slope to `+0.1622 ± 0.0389` [P1; R1].
  What would settle it is a cluster sample with resolved rotation curves, not a SPARC cut.
- **D8**: unchanged in status; the regime table in U18b §D8 leaves only the potential-level kernel
  (`a0 ∝ sqrt(Phi)`, slope 0.25) alive, and it requires the raw slope 0.1312 to be wrong by 3.4σ.
  The local regime now fails on **sign**: within a galaxy a0_eff rises with R while SB falls, which
  is the opposite of a local `Sigma`-coupling [R3; R4]. D8 still has no named datum.
- **D9**: POSTULATE, unchanged. Its named route (direct stellar-population ages) now has a measured
  coverage: 7/153 from CALIFA eDR3, with `r(log a0_eff, Age_MW) = 0.16` over those 7 — "no
  information either way" [P3 §6].
- **D10 / D11**: unchanged. R1g's gas result is adjacent but does not touch them: it is a SPARC
  stellar-M/L systematic, not an intragroup-baryon census.

### 2.7 kappa rows (7, 8) — unchanged, two lanes added

- **HTEA1** (`closure_2026_12_18/HTEA1_horizon_trace_action/`, committed 2026-12-19 07:55): an
  equilibrium action for the horizon acceleration field, `Q/V = G rho c^2/(2D)`, whose saddle gives
  `sigma^2 = G rho c^2/[D(D-1)] = G rho c^2/12`, hence `a0^2 = G rho c^2/4` and `kappa = 1/2`. Its
  verdict line is `KAPPA-FITTED-UNCHANGED`, and its text: "The HTC normalization is a new principle,
  not a theorem of GR/QFT; therefore this lane gives HTE a variational/equilibrium representation but
  does **not** derive kappa from first principles. kappa = 1/2 remains FITTED in the record"
  [HTEA1]. It also records that the curvature-normalised local variant
  (`S_cov ∝ int A^2/(xi R)`) is phantom — a no-go, not the primary action.
- **ASYMP1** (`closure_2026_12_19/ASYMP1_asymptotic_safety/`): frozen criteria + script, **no
  result file**. Registers `kappa = sqrt(lambda*)` at the Reuter fixed point and the spectral bridge
  `kappa = d_s/4 = d/(2(2 - eta_N))` [ASYMP1]. Nothing to adjudicate yet.

**Rows 7 and 8 unchanged: POSTULATE (TVP-T) and OPEN-WITH-NAMED-DATUM (~1 % `a0`).** The record now
holds AFA1's 13 pre-registered routes, NRM1's 9 and HOL1's 7, plus HTEA1's declared HTC — and still
no derivation of `alpha = 1`.

### 2.8 Click rows (20, 21)

- **D14** (row 20): closed on its own frozen term. No corrected own-footing pass in 100k gens; alt
  best `0.664679600202982` vs `null_search 0.8282766433223974`, canonical hall of fame
  `0.6420715576171321` (gen 1,023,631) [SK]. States saved; resumable only on a new registered
  criterion.
- **v24** (row 21): live. 30,694 progress records, **one key only** (`ALL|alt`), last line
  `gen 1841400 … best 0.8874083986608565 … null_best 0.9539258742747426 … t 07:59:01` [V24L].
  The frozen click rule requires `sealed < 0.8 x null` on both footings: `0.8 x 0.9539258742747426
  = 0.7631406994197941`, and the frontier is `0.8874` — **0.930 x null**, 16 % short. (For scale:
  v22/v23's alt frontier was 0.802 x null, 0.3 % short, and still no click [SK].) Key `ALL|canonical`
  and the nine G13a/CENTRES/G10c/G2 keys have not been run. **Status: OPEN (running), no pass, no
  candidate.** A click would be a candidate for a frozen lane, never a result [V24].

### 2.9 D12 — the radial/aperture confound (new, PROVISIONAL)

State it exactly as R4 does, and no stronger. (i) Within a galaxy, a0_eff rises outward:
`mean sR = +0.2328 ± 0.0581` per dex (SD 0.716, median 0.242, 59.2 % positive, sign-test p 0.028)
[R4; R3 `+0.234 ± 0.059`]. (ii) The SB profile falls at `sSBR = -2.398 ± 0.092` per dex. (iii)
`rmed` correlates with `log SBeff` at `r = +0.566` (slope 0.288 dex/dex; high-SBeff galaxies are
bigger: mean rmed 0.99 vs 0.56 kpc). (iv) Moving each galaxy's median `log10 a0_eff` to a common
radius with its own `sR` gives a SBeff slope of `+0.0042 ± 0.0475` (n 152; R5a's anchor file also
gives `-0.0291 ± 0.0517` on the 153-galaxy cut, unadjudicated) [R4; R5a].

R4's own caveats, which the ledger must carry: sR is noisy per galaxy (4–70 points); the correction
is a regression-calibration step with a noisy regressor; the gradient may itself be an
estimator/mass-model artefact; the "common radius" is a common **kpc** (mean 0.774, sd 0.387), not a
common `r/R_e` [R4; appendix I25]. R5 (scripts `r5lib.py`, `r5a_anchor.py`, `r5b_null.py`;
`r5a_anchor.json` written 2026-12-19 07:59) has produced **no memo and no review**. **Status:
PROVISIONAL — OPEN. No CLOSED verdict in this file depends on it, but D1, D3, D5, D6 and D8 would
all be reinterpreted if it survives.**

---

## 3 · Where the anomaly now lives (the one substantive result of the new lanes)

Every external dataset in the record covers the bright half of SPARC, and the slope falls every time
the faint half is removed:

| cut | correlated slope | n | source |
|---|---|---|---|
| full baseline | `+0.1312 ± 0.0345` | 153 | R1 (reproduces SB4) |
| Q == 1 (high quality) | `+0.1022 ± 0.0397` | 93 | R1 |
| galaxies **with** RC3 colour | `+0.0944 ± 0.0518` | 66 fitted / 87 | P1B |
| galaxies **without** RC3 colour | `+0.1464 ± 0.0556` | 46 fitted / 66 | P1B |
| WISE II–matched (101) | `+0.0565 ± 0.0453` | 79 | P1D |
| SDSS-spectrum sample | `+0.0749 ± 0.0673` | 46 | P3 |
| S4G-colour sample | `+0.1479 ± 0.0428` | 95 | P3 |
| low-SBeff half | `+0.4530 ± 0.1307` | 75 | R1 |
| high-SBeff half | `+0.0617 ± 0.0834` | 78 | R1 |
| gas-rich (fg > 0.5) | `+0.2036 ± 0.0800` | 70 | R1 |
| gas-poor (fg <= 0.5) | `+0.0946 ± 0.0560` | 83 | R1 |
| T >= 7 (Sd–Im) | `+0.3642 ± 0.1008` | 79 | R1 |
| T <= 3 (S0–Sb) | `+0.1372 ± 0.2278` | 27 | R1 |

Read together: the anomaly is carried by the **faint, low-surface-brightness, gas-rich, late-type
tail** (low half `0.453`, high half `0.062`; 2.5σ step), and the three M/L datasets that could test
it (RC3 colour, WISE II, SDSS spectra) all sample the high-SB half, where the control slope is
already only 0.05–0.09 (1.1–1.8σ). This is why D5 and D6 cannot be decided
with the data in hand, and it is the strongest argument for D12: those same faint galaxies are the
smallest (`rmed` 0.56 kpc vs 0.99) and have the largest radial slopes (`sR` 0.305 vs 0.160) [R4].

Note also that after R1g's γ = 0.10 correction the *gas-poor* slope is `-0.033 ± 0.058` while the
gas-rich keeps `+0.167 ± 0.079` — so an ordinary M/L trend can remove the effect everywhere except
the gas-dominated dwarfs, which is a narrower claim than "the slope is robust".

---

## 4 · What would close the remaining doors

**Gate rows (no movement possible in-repo; listed for completeness).**

| door | exact requirement |
|---|---|
| **G2** | D15/DR5 `gamma_hat` inside `[1.1614, 1.1814]` / `[1.1917, 1.2267]` **and** `z_N > 3`, **plus** a dated registration adding the PASS cell the adopted table lacks (owner decision; the cell exists only in `QW13_DR5_PREREG`) |
| **G10c** | measured non-flow distance for AGC 114905 (TRGB/HST/JWST) **and** a 12th strict resolved HUD **and** the HUD's R1/R4 upper ends `>= -0.10` (CA6's R1/R4 statistics — **not** the 2026-12-18 R1/R4 lanes) — or a dated re-registration of the count reading, the distance rule, or the -0.10 line (owner) |
| **G15** | a new independent `gamma_hat` (DR5, not before end-2030), **or** a dated new PASS line (owner) |
| **G16** | a blind (B1 = YES) **and** independent (B2 = YES) pulsar-acceleration sample, **plus** an equation of the record fixing the round shape, **plus** a dated adoption of G16-P (owner) |

**POSTULATE rows (an axiom or an owner move, not a datum):** G0b (`P_EX` + `P_DON` + target
re-read); kappa = 1/2 (a derivation of `alpha = 1`, or an owner re-registration that names TVP-T as
the axiom); D3 (an equation for `theta` or `eps`); D9 (a dated adoption of the formation-clock
reading as the second argument).

**OPEN rows — the exact datum / derivation / owner decision.**

| door | what would close it |
|---|---|
| **D1b** (new, in-repo) | **no external datum needed**: re-run CL3's pooled fixed-effect regression and R4's per-galaxy mean on the same mask with the same form-B inversion, report the weight distribution, and state which statistic answers D1. A short in-repo computation, not a fetch. |
| **D5** | a **measured** `dlog Upsilon_[3.6]/d(B-V)` at ≲0.05 dex (not a scatter converted into a slope), **or** WISE II-type per-galaxy masses for the 52 low-SB galaxies missing from the 101; **and** an owner decision naming the canonical NIR calibration (flat / S+19 shallow / SPS Table 7) |
| **D6** | **global (integrated, not 3"-fibre) D4000_n or full-spectral-fit SSFR for the ~107 galaxies without one** — pre-eminently the low-SB dwarfs; needs a dedicated long-slit/IFU campaign or a 4MOST/WEAVE supplement; no public catalogue supplies it (CALIFA 7/153; GSWLC-2 cut at z > 0.01) |
| **D7** | a cluster sample with resolved rotation curves (A1367 / Virgo / Fornax or equivalent) reaching `>= 3 sigma` on the UMa-like reversal — a new catalogue, not a SPARC cut |
| **D8** | the record's kernel evaluated on **finite-thickness disks as a function of Sigma** (an in-repo derivation), and an adjudication of the one live regime (potential-level 0.25 vs the raw 0.1312); no datum named |
| **D10** | a cold/intragroup gas + ICL + dwarf census for the old groups at the level QW20 did not model, correlated with satellite redness; no catalogue named |
| **D11** | an estimator-level test tied to the satellite colour mix after the aperture/phase-space/structure/velocity-bias screens; no test named |
| **D12** | **R5's adjudication** (no new datum): a mass-model-matched null for the radial gradient, a common-`r/R_e` rather than common-kpc correction, and a statement of whether the gradient is an estimator artefact. Until then R4 stays provisional. |
| **v24** | run the frozen kill to completion — all 10 keys, 100k gens each (currently 1 of 10, and the per-key budget is already exceeded 18.4x on `ALL\|alt`); report the corrected frontier. A click is a candidate, never a result. |
| **kappa rivals** | a ~1 % `a0` measurement separating 1/2 from 0.5106 / 0.4901 |

---

## 5 · Appendix — inconsistencies in the new memos (continuing DL's I1–I12)

| id | inconsistency | bearing |
|---|---|---|
| **I13** | v24's frozen soft kill is "1,000,000 generations total (100,000 per key)" [V24 §Kill], but `progress.jsonl` shows a single key (`ALL\|alt`) at **gen 1,841,400** — 18.4x the per-key budget — with no stop and no result file; 9 of 10 keys unstarted | either the kill was re-registered (no file says so) or the counter semantics differ; row 21's "OPEN (running)" cannot be read as "within its frozen run budget" |
| **I14** | U18b marks **D6 "CLOSED AS NULL"**, but DL's CLOSED means "no route left inside the record" and P3 itself names the residual datum (global D4000/SSFR for ~107) [U18b; P3 §0.5, §7] | D6 is narrowed, not closed; the null is a result about the *tested* samples |
| **I15** | P1B §6 quotes three **paired reductions** on the fixed 55-galaxy sample (`-0.056 ± 0.032`, `-0.081 ± 0.034`, `-0.087 ± 0.035`), but `p1b_analysis.py` computes no paired statistic and `p1b_common_sample.json` has no paired key; the fitted-slope differences in the same memo's §3b are `-0.043`, `-0.065`, `-0.085` | the "2.4σ / 2.5σ paired" claims are not traceable in the lane; the slope-difference claims stand (P1C's paired code is present and does reproduce `-0.0250 ± 0.0068`) |
| **I16** | P1C's paired table omits its own β = **0.220** row ("kill-line high"), whose z (`-3.96`) is the largest in the grid; the table's printed range (-3.9 to -3.6) is unaffected | presentation only |
| **I17** | the "crossing beta" is sample-specific and is quoted in the record without its sample: **0.149** (P1B, intersection n 55), **0.115** (P1C, intersection n 62), **0.04** (P1B full-sample γ-scan); U18b prints 0.15–0.22 and 0.115 in one paragraph | a single kill-band number must carry its sample; the point estimates (+0.081, +0.053, +0.026) are the comparable quantities |
| **I18** | P3 says CL4's kill trigger is "a clean age proxy still gives 0.10 dex/SD" and then measures **0.044**, i.e. *below* the trigger, while declaring the unification dead | defensible (a weaker proxy is worse news than the trigger case) but it is not CL4's literal clause; the ledger must not report "CL4's kill condition is met" |
| **I19** | P3 §8 lists `fetch_sdss.py → 94 spectra near the 153 positions`, while §2 reports `71 have a spectrum within 90"` and `48 at the right redshift within 30"` (46 retained) | three unexplained counts of the same fetch |
| **I20** | P3's sample D SBeff slope is `+0.0749 ± 0.0673` (1.1σ from zero); P3 calls it "the half where the SBeff slope is weakest" and uses it to bound the age slope | correct as a bound, but sample D cannot establish that the anomaly is even present in that half |
| **I21** | P1C's verdict word is "**survives**", but its point estimate `+0.081 ± 0.053` is **0.36σ below** CL4's 0.10 line; FC §52 repeats "the slope SURVIVES the empirical calibration" | "survives" here means "not significantly below the line", not "above it"; the strict phrasing is "the calibration moves the anomaly onto the line" |
| **I22** | CL3 counts `2976` points with `a0_eff > 0` of 3168; R3 counts `2974` of 3168 | 2-point mask difference (R3 requires `R > 0`, `gbar > 0`, `n >= 4` per galaxy); harmless but unexplained |
| **I23** | R4's per-galaxy `sSB = -0.1011 ± 0.0299` and CL3's pooled fixed-effect `-0.0065 ± 0.0061` / audit `-0.0070 ± 0.0062` are the same quantity (form-B, `SB > 0` points) and sit **3.0σ** apart; R4 calls it "a different statistic" | this is the D1b tension; weighting is the only structural difference and is not reconciled anywhere |
| **I24** | R4's sign split (`sR < 0` → `+0.056 ± 0.049`; `sR >= 0` → `+0.096 ± 0.056`) is computed on the **uncorrected** median slope (`sbeff_by_sign_*` uses `la_med`), but the memo prints it in the section about the corrected slope | a reader will take it as a post-correction split; it is not |
| **I25** | R4's common-radius correction uses `rmed` in **kpc** (mean 0.774, sd 0.387), not `r/R_e` | "common radius" across galaxies of very different size is itself a choice, and it is the choice on which the 0.0042 result depends |
| **I26** | P1D's "control" is `+0.0565 ± 0.0453` on the WISE-matched 101, not the full-sample `+0.1143 ± 0.034` | the WISE leg has 1.25σ power on its own subset; its "no kill" verdict is a statement about the bright half (the memo says so, the summary line does not) |
| **I27** | the same nominal γ = 0.10 on the full 153 correlated gives `+0.069 ± 0.034` (P1R's power-law scan) and `+0.035 ± 0.035` (R1g's null-and-correct) | consistent within 0.7σ but a factor 2 in the residual; the two implementations differ in whether the factor is applied inside the fit or as a correction with the gas fraction separated |
| **I28** | U18b's D7 row says "`n = 26` in P1; slope `-0.040 ± 0.074` correlated" | the correlated UMa fit is n 21; 26 is the independent count. DL row 15 has it right |
| **I29** | U18b labels the four Table 7 rows "SPS relations" without P1C's caveat that Table 7's [3.6] rows are **two-colour** fits (corrected for V−I), so β_ML is not a pure B−V slope [P1C §1a] | P1B's β is approximate as a B−V coefficient; P1C's conclusion does not use Table 7, but the ledger's citation does |
| **I30** | record hygiene, not physics: `git status` currently reports **134 staged deletions** of lane files that are present on disk (e.g. `AGENTS_2026_12_18_DOOR_LEDGER/DOOR_LEDGER_2026_12_18.md`, `AGENTS_2026_12_18_P1D_WISE_ML/*`, `AGENTS_2026_12_18_R4_RADIAL/*` each show both `D ` and `??`) | a commit from this index would remove those lanes from the tree; check before any commit |

No number in P1B, P1C, P1D, P3, CL5, R1, R1g, R2, R3 or R4 was found to contradict DL where DL
quotes the same quantity (baseline `+0.1312 ± 0.0345`; P1 `+0.1143 ± 0.034`; `d(B-V)/dlog SBeff`
0.1929 ± 0.0182; the four Table 7 betas; `kappa = 1/2` fit). The conflicts above are of labelling,
traceability and weighting, and none of them moves a gate word.

---

**One-line closing.** The board does not move: **11 PASS / 4 FAILS (G0b POSTULATED, G2, G10c, G11a)
/ 2 NOT DECIDED (G15, G16), reachable maximum 14/17.** The 2026-12-18/19 lanes move nothing from OPEN
to CLOSED, and one DL closure (D1) narrows to a single statistic: **D2 is now Lean-certified**,
**D4 stands but explains less than it seemed to**, **D5's named datum arrived three times and does not decide** (empirical calibration
`+0.081 ± 0.053`, SPS relations `+0.016…+0.053`, WISE subset `+0.026 ± 0.054`), **D6 narrows to the
global age proxy on the ~107 galaxies without spectra** (no proxy reaches even SBeff's 0.100 dex/SD,
let alone 0.217), **D1's pooled null does not reproduce per galaxy** (`-0.101 ± 0.030` vs
`-0.0070 ± 0.0062`, 3.0σ — D1b reopened as an in-repo computation), and **D12 (the radial/aperture
confound) is admitted PROVISIONAL** with R5 in flight: `rmed`–SBeff `r +0.566`, radial-corrected
slope `+0.0042 ± 0.0475`. kappa = 1/2 stays a POSTULATE (HTEA1's own word: `KAPPA-FITTED-UNCHANGED`);
v24 runs on with no click (`0.8874` vs null `0.9539`, 0.930 x null). Every one of these is
information only.
