# OORT1 Amendment A2 (IN FORCE, 2026-12-04 02:32 UTC): the CODE catalogue of cometary orbits

> **IN FORCE.** Adopted by the coordinating session and committed alone, before any download and before any row of the
> CODE catalogue has been seen, under the owner decision
> `closure_2026_12_03/OWNER_DECISION_2026-12-03_OORT1_THIRD_FETCH_CODE_CATALOGUE.md` (origin f7fbded973; the owner's
> words: "Yes, fetch it"). The text below this box is the draft `AMENDMENT_A2_CODE_CATALOGUE_DRAFT.md` (commit c00299859b)
> word for word; only this heading and this box differ. Where the text says "this draft", read "this amendment". The
> draft file is kept beside this one, unchanged.
> What the owner should know before the result: A2 adds a control for a Galactic-plane discovery deficit (section 3) and
> therefore makes the Newtonian word harder to reach. If the truth is Newtonian, the forecast gives that word in about
> a third of mock catalogues and UNDECIDED otherwise (section 5). The side that detects the erased pattern is unchanged.

Information only. Adopts nothing; changes no registered label. The frozen statistic V, its ecliptic-latitude
conditioning, the templates (`runs/tpl_*.npz`, MANIFEST unchanged), the words, the thresholds (C_MAX = 0.40; power gate
0.5 at 3 sigma; seed 20261204) and twins T1-T4 do not change. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6
and P9 stay ADOPTED; form B stays the adopted form. No registered Gaia DR4 word changes.

Inputs read for this draft (no data row of CODE seen; nothing fetched): `FROZEN_CRITERIA.md`, `AMENDMENT_A1_ORIGINAL_ORBITS.md`,
`RESULT.md`, `DEPARTURES.md`, `FETCH_LOG.md`, the lane code, and `../OORT2S_comet_catalogue_scout/SCOUT.md` (PROVISIONAL).
Forecast numbers: `oort1_a2_forecast.py` / `oort1_a2_forecast.out` (mocks from the committed templates only).

## 0. Disclosure (not blind)

Two looks at this question have been seen, and CODE almost certainly contains every comet of the second.

| look | catalogue | N | V | sigma | d from Newton = form B | d from Newton floor (0.6 V_N) | d from unscreened (can / alt) | word |
|---|---|---|---|---|---|---|---|---|
| first (e666a41279) | JPL SBDB, barycentric-proxy sample | 81 | +0.0096 | 0.0334 | -2.71 | -1.51 | +0.16 / +0.17 | NO POWER (power 0.091 / 0.102) |
| second, A1 (5e01df2654) | J/MNRAS/472/4634, original orbits, classes 1a+ to 2a | 87 | +0.0784 | 0.0277 | -1.02 | +0.52 | +2.66 / +2.69 | NO POWER (power 0.121 / 0.120) |

Also seen in the A1 look: eta = 0.96 +- 0.25; V nearly unchanged across quality classes (+0.067 to +0.088 over the
sensitivity cuts); the unused centre-axis index G = +0.121 +- 0.020, high against every template. The author of this
draft knows all of this. The quality rule below was written knowing that the A1 look did not depend on the class cut.

**New, found while writing this draft (information only, no earlier label changes; both earlier looks were NO POWER).**
The frozen criteria (section 6) checked a Galactic-plane discovery deficit in one direction only: it cannot fake the
erased pattern (AP rate 0.000). The reverse was not checked. Twin T5b below shows it can make an erased-pattern
truth read as Newtonian: with 30 % of comets lost where the perihelion direction lies at |b| < 15 deg, the frozen V of an
unscreened mock rises from about +0.006 to about +0.04, and the frozen words read NO ANISOTROPY BEYOND THE NEWTONIAN
TIDE in 0.08-0.17 of mocks (0.76-0.94 at 60 %). V conditions on ecliptic latitude, so declination, hemisphere and
ecliptic-latitude selection drop out (twin T5a passes); selection in Galactic latitude acts on the statistic itself and
does not. The A1 look's V may carry such a bias; its size is not measured.

## 1. The rows kept (fixed before any row is seen)

Applied in this order to the export(s) described in section 7.

1. **Stage and solution.** The ORIGINAL stage (barycentric, at 250 au, as CODE defines it). One solution per comet: the
   catalogue's preferred solution (its preferred-orbit flag). If the export carries several solutions per comet and no
   flag, the solution listed first for that comet (as A1).
2. **Fragments.** Components of one split comet count once: the un-suffixed designation if present, otherwise the
   alphabetically first suffix (-A before -B).
3. **Dynamically new.** Original 1/a in **[-200, +100) x 1e-6 au^-1**, the window of the frozen proxy and of A1. Unit
   read from the export header; if absent, decided on opening by the range (values of order 1e-5 mean au^-1, of order
   10-100 mean 1e-6 au^-1), as A1 did; recorded in `FETCH_LOG.md` before the test runs.
4. **Perihelion distance, primary: no q cut (all q).** Why:
   - the scout's split is 138 spike comets at q < 3.35 au and 139 at q >= 3.35 au; at q >= 3.35 au alone the expected
     N is about 139-160, where the frozen gate's power is 0.26-0.32 (`oort1_a2_forecast.out`, section A). A q cut would
     fix NO POWER before the data;
   - the non-gravitational model moves original 1/a by about 1e-5 au^-1 (scout, from the J/A+A/633/A80 record), a
     thirtieth of the window's width; it moves only comets near the window's edges in or out;
   - V uses only the orbit's orientation, which non-gravitational forces change little; a misclassified old comet acts
     as isotropic contamination, which the frozen Newton band already carries (C_MAX = 0.40).
   **Sensitivity row (no word): q >= 3.35 au** (CODE's own split). q is taken as the export gives it (osculating if that is
   the only q; the column used is recorded).
5. **Quality, a decision tree fixed now** (the scout found no legend for the "class" codes such as 11a+, 21a, 42a, 63a):
   - **Q-A.** If the catalogue's own documentation on the approved host (column description, legend, help page, export
     header) maps the class codes to the Krolikowska-Dybczynski 2013 scale (1a+, 1a, 1b, 2a, 2b, ...): keep **1a+, 1a, 1b,
     2a**, as A1.
   - **Q-B.** If the documentation defines the classes on another scale: keep the classes whose stated criterion admits
     only original-1/a uncertainties of at most 20 x 1e-6 au^-1; if the legend states no such criterion, go to Q-D.
   - **Q-C.** If there is no legend: cross-check against J/MNRAS/472/4634 (already held, sha256 in `FETCH_LOG.md`; no new
     fetch). For comets in both, compare the code's tail after the leading digits (e.g. "1a+" in "11a+") with Qlnew.
     If at least 30 comets are shared and the tail equals Qlnew for at least 90 % of them, read the tail as the
     KD 2013 class and keep tails 1a+, 1a, 1b, 2a.
   - **Q-D.** Otherwise: keep comets whose original-1/a uncertainty in the export is at most **20 x 1e-6 au^-1** (a fifth
     of the distance from 0 to the window's +100 edge). If the export gives no uncertainty: no quality cut (all
     comets), stated as such.
   The branch taken is recorded in `FETCH_LOG.md` before the test runs. Sensitivity row (no word): all classes.
6. **Aphelion direction**: minus the perihelion direction from the original-stage (i, Omega, omega), J2000 ecliptic, by
   the two independent paths of `oort1_common.py` (must agree to 1e-12). If the export's frame is not J2000 ecliptic as
   stated on the site, the lane stops.

Other sensitivity rows (no word): strict spike 1/a in [0, +50) x 1e-6; comets in neither earlier look (section 4).

## 2. Fallbacks for what the scout could not determine (fixed now)

- **The export lacks the original-stage angular elements.** (a) A second export of the original stage from the same
  search form, if the site offers it; the owner decision counts several exports of the one catalogue as one fetch,
  inside the caps of section 7. (b) If the site offers no original-stage angles, the osculating-stage (i, Omega, omega)
  of the same export, with the 1/a cut still on the original 1/a; reported beside it, for comets shared with
  J/MNRAS/472/4634: the angle between CODE's osculating and KD 2017's original perihelion directions (median, maximum)
  and V on the shared set both ways. (c) If the export has no angles at all, the lane stops with no word; no angles are
  joined from any other table without a new amendment.
- **The anonymous subset is smaller than expected.** The anonymous export is run as it is; the frozen power gate at the
  kept N decides (NO POWER below 0.5). Its row count is logged against the scout's 369 comets / 983 solutions. No
  account, log-in or request to the authors is made by the lane; getting the full catalogue that way is a question for
  the owner (as the owner decision says).
- **The export needs an account, a log-in, accepting terms, or a challenge page.** The fetch stops; back to the owner.
- **The host does not answer.** At most three attempts, at least 10 minutes apart, within 24 hours. Then the fetch
  stops. **No other host is tried without a new approval** (the mirror `code.cbk.waw.pl`, CDS/VizieR copies and any
  other source included), and no other catalogue is substituted.
- **No preferred-solution flag; no unit in the header; designation formats differ**: as stated in section 1 and
  section 4.
- **The export filters out non-spike comets** (no row with original 1/a >= +100 x 1e-6): the selection control of
  section 3 is missing, so the words NN and SD are not available (section 5).

## 3. Selection model

CODE is close to complete by discovery for a_ori above 10,000 au, discovered 1900-2021 (scout, from the site's about
page). Its aphelion directions therefore carry the sky coverage of a century of discovery: northern observatories
before the large surveys, both hemispheres since, low ecliptic latitude, and (assumed, not measured) fewer discoveries
in crowded Galactic-plane fields.

**Correction that applies: the frozen one, unchanged.** V's conditioning on the aphelion's ecliptic latitude removes, for
an isotropic population, any selection that depends on ecliptic latitude or on hemisphere. A check run for this draft
(`oort1_a2_forecast.out` section D: template draws through each selection alone, 400,000 draws) agrees: declination
selection (amplitude 0.6 and 0.95), a 90 % deficit south of dec -40 deg and an ecliptic-latitude selection (amplitude
1.2) shift V by at most +0.004; a Galactic-plane deficit at |b| < 15 deg shifts it by +0.018 / +0.033 (Newton /
unscreened, 30 % loss) and +0.039 / +0.072 (60 % loss). **No correction of V for selection in Galactic latitude is possible from the comet sample alone**, because that
selection acts on the statistic itself. A Galactic-latitude mask (dropping |b| < 15 or 20 deg) removes the bias but
also most of the Newtonian signal (Newton +0.034 / +0.030 against unscreened +0.005 / +0.006 with the 15 / 20 deg mask,
against +0.104 / +0.006 without): no power at any N CODE can give. Not used.

**A2 addition: an in-catalogue control and a one-sided bound.** Control = comets of the same export, same rules 1, 2,
5 and 6, with original 1/a >= +100 x 1e-6 au^-1 (dynamically old by the catalogue's own value; expected about 74 =
369 - 295, anonymous subset UNKNOWN). Old comets carry little Galactic-tide signature, so their V measures the
discovery selection's bias of V. B = max(0, V_ctrl + 2 sigma_ctrl), with V_ctrl the frozen statistic on the control. If
old comets kept some tidal signature, B is too large, which only makes the words NN and SD harder to reach. A
Galactic-plane deficit can only raise V, so the selection-free value lies in [V - B, V]. Section 5 uses that interval.
N_ctrl below 30: B is not computed.

**Twin T5 (must bite; pass rules fixed now; re-run on the data day at the kept N and the actual N_ctrl, 500 mocks per
cell).** Discovery-sky selection model (PROVISIONAL shape, `oort1_a2_forecast.py`, `select_ds`) on the perihelion
direction, two equal eras: era 1 north-weighted (1 + 0.6 sin dec), ecliptic (1 + 0.6 cos^2 beta), south of dec -40 deg
suppressed by 45 %; era 2 (1 + 0.25 sin dec)(1 + 0.3 cos^2 beta). Amplitudes x1 (nominal) and x2 (strong).
- **T5a** (no Galactic-latitude dependence), frozen words: Newtonian truth AP rate <= 0.05 and |V - V_N| <= 2 sigma in
  >= 0.90 (c = 0; with c = 0.2 the AP rate only); unscreened truth (each footing) NN rate <= 0.05 and |V - V_U| <= 2
  sigma in >= 0.90. Forecast: **PASS in all 16 cells** (N = 250 and 163; e.g. N = 250, x1: Newton AP 0.000, within 2
  sigma of V_N 0.948; unscreened NN 0.004 / 0.002, within 2 sigma of V_U 0.948 / 0.942).
- **T5b** (T5a nominal plus a Galactic-plane deficit of 30 % or 60 % at perihelion |b| < 15 deg, applied to the
  perihelion direction itself, the worst case), read with the A2 rule of section 5 and a control of 74: Newtonian truth
  AP <= 0.05; unscreened truth NN + SD <= 0.05. Forecast: **PASS in all 16 cells** (unscreened truth NN + SD 0.000 in
  every cell). The frozen words alone FAIL this twin (unscreened truth reads NN in 0.08-0.17 at 30 %, 0.76-0.94 at
  60 %), which is why section 5 adds the interval.
If any T5 cell fails on the data day, the word is printed with "not in force (T5 failed)" and the run is information only.

## 4. Overlap with the earlier looks

- **Primary reading:** every kept comet.
- **Second reading, fixed now:** the kept comets NOT among the 87 of the A1 look, so that one number exists that the A1
  look could not have influenced. It gets its own frozen power gate at its own N and the same words.
- **Identification by designation.** The 87 are regenerated by running `oort1_data_orig.py`'s `sample()` unchanged on the
  held J/MNRAS/472/4634 tables (sha256-checked against `FETCH_LOG.md`). Designations on both sides are normalised:
  upper case; whitespace removed; any name or text from the first "(" on removed; leading "C/" or "A/" kept; fragment
  suffix kept (e.g. "C/2002 J4" -> "C/2002J4", "C/1999 S4-A (LINEAR)" -> "C/1999S4-A"). A comet of the 87 matches a CODE row
  if the normalised designations are equal, or if they differ only by a fragment suffix on one side. Comets of the 87
  not found in CODE are listed and counted; nothing else is matched by hand.
- **Sensitivity row (no word):** kept comets in neither earlier look (also excluding the 81 comets of the first look,
  regenerated by `oort1_data.py`'s cuts on the held JPL table; designation field `pdes`, same normalisation).
- Expected second-reading size N - 87 (if all 87 are in CODE and kept): 53-203 over the range below; **forecast power
  0.05-0.47 at every such size, so its word is expected to be NO POWER** (section 6).

## 5. Words and gate

Frozen words, frozen thresholds, in the frozen order, per footing, never pooled:
1. **NO POWER** if the frozen power gate at the kept N (1,000 unscreened mocks per footing, frozen mock selection, seed
   20261204, seen = V at least 3 sigma below 0.6 V_N) is below **0.5**.
2. **ANISOTROPY AS PREDICTED BY THE UNSCREENED LAW** from V as measured, frozen rule (|dU| <= 2 and dNlo <= -3). A
   Galactic-plane deficit only raises V, so this side needs no bound.
3. **NO ANISOTROPY BEYOND THE NEWTONIAN TIDE** only if the frozen condition holds over the whole interval [V - B, V]:
   dU(V - B) >= 3, dNlo(V - B) >= -2 and dNhi(V) <= 2.
4. **UNSCREENED-LAW SIZE DISFAVOURED** if dU(V - B) >= 3 (and not word 3), or dU(V) <= -3.
5. **UNDECIDED** otherwise, and in place of words 3-4 when B is not available (N_ctrl < 30 or no control rows).
Distances to Newton = form B, the floor, the unscreened law and the slight boost are printed for V and for V - B. The
second path (eta) is reported beside V as frozen. The cost of word 3's interval is stated in advance: with a control of
74 and no plane deficit in truth, a Newtonian truth reads NN in about 0.32-0.36 of mocks at N = 250-290 (0.24 at N = 163),
UNDECIDED otherwise (`oort1_a2_forecast.out`, end of section C). The power gate is the AP side and is unaffected.

## 6. Forecast power (frozen gate, `oort1_a2_forecast.out`, 1,000 mocks per cell)

| N, all kept | canonical | alt | | N - 87, not in the A1 look | canonical | alt |
|---|---|---|---|---|---|---|
| 140 | 0.260 | 0.270 | | 53 | 0.054 | 0.064 |
| 160 | 0.290 | 0.318 | | 73 | 0.083 | 0.092 |
| 200 | 0.438 | 0.411 | | 113 | 0.198 | 0.191 |
| 230 | 0.534 | 0.538 | | 143 | 0.271 | 0.278 |
| 250 | 0.578 | 0.583 | | 163 | 0.326 | 0.329 |
| 290 | 0.656 | 0.697 | | 203 | 0.465 | 0.472 |

The gate is passed on both footings from about N = 230. The scout's expected kept count with all q is about 250-290
(not checked: the quality mix of CODE was not seen); at q >= 3.35 au alone it is about 139-160, below the gate. The
power gate is run at the actual N as frozen; these numbers decide nothing.

`oort1_forecast.py` could not be imported (its module body runs the whole forecast and rewrites `oort1_forecast.json`).
The forecast imports `oort1_stats` and `oort1_common` unchanged and reproduces the frozen gate loop exactly as
`oort1_data_orig.py` applies it; the T5 selection is a new function there, `oort1_stats.select` is not altered. The
templates' sha256 are checked against `runs/MANIFEST.txt` before use.

## 7. The fetch (after this file, as A2, is committed alone)

Line copied from the scout, UNKNOWN entries left as UNKNOWN:

> fetch the CODE "Search" result as plain text (original-stage orbits, preferred solutions, all comets visible to an
> anonymous user; exact query URL UNKNOWN) from apollo.astro.amu.edu.pl/CODE (IOA UAM / CBK PAN), about UNKNOWN size,
> about 369 rows (one per comet; up to 983 if all solutions; anonymous subset count UNKNOWN)

Added for A2: the search is made with **no filter on 1/a, q or class** (the control of section 3 needs the old comets;
the cuts are applied by the lane's code, not by the search form). No clone swarms, no per-comet pages beyond the
documentation the owner decision allows.

**Caps (above either, the fetch stops):**
- **Size: 5 MB per export file, 10 MB in all.** The largest plausible full-precision export is every solution at every
  stage with uncertainties, 983 x 5 = 4,915 rows of a few hundred bytes, under about 3 MB; the expected export (one
  original-stage row per comet) is about 0.1-0.3 MB. A file above 5 MB is something else (a clone swarm is 5,001 clones
  per solution). Enforced by the transfer itself (`--max-filesize 5000000`, `--max-time 300`).
- **Rows: 5,000 data lines per file** (just above 983 x 5), counted with `wc -l` before any parsing.
- **Requests: at most 6 export downloads** (pages or stages of the one catalogue), plus the documentation pages.
A file over a cap is not opened or parsed; its size and sha256 are logged, it stays out of git, and the question goes
back to the owner.

**Where kept:** `_external_data/oort1_comets_code/` (new, empty folder, out of git through its own `.gitignore`); URL,
UTC time, HTTP status, size, row count and sha256 of every file in this lane's `FETCH_LOG.md`, under a third-fetch
heading. Anonymous HTTPS GET, generic client name, no personal or project detail. Parsed with `python3 -I`, string
splitting only; nothing in it is executed. The run refuses any file whose sha256 differs from the log (twin T4).

## 8. Order

This file committed alone (as A2) -> the fetch inside the caps -> the branch of section 1.5 and the units recorded in
`FETCH_LOG.md` -> code for the A2 run committed -> one run -> `RESULT.md` addendum. Departures only in `DEPARTURES.md`.
Never written: that the data confirm, support, rule out or close anything.

## What this draft could not fix in advance

- The export's columns, frame statement and size; whether original-stage angles are in it (fallbacks above).
- The class legend (decision tree above) and the true quality mix, hence the kept N.
- The anonymous subset's size and which comets it lacks (a non-random subset could carry its own sky selection; it is
  logged, not modelled).
- The true strength and shape of the Galactic-plane discovery deficit; T5b models a step at |b| < 15 deg on the
  perihelion direction. The control bounds it only as well as its size allows (about 74 comets, sigma_ctrl about 0.035).
- Whether old comets are free of Galactic-tide signature (if not, B is conservative).
- The terms of use of CODE (not stated on the pages the scout read).
