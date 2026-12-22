# NWT27 CANDIDATES (committed alone, before any script or number of this lane)

Spec: `../FROZEN_CRITERIA_NWT27.md` (1bf67762fa). Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED.
Footings canonical (a0 9.3603e-11) / alt (1.1312e-10 m/s^2), never pooled. No network.

## 0. Record check: was it done?

**Not this specification, but a close relative was graded and failed: QX28** (`closure_2026_11_06/QX28_superfluid_two_phase`). There a law read from
baryons only acts below one host mass (2.689e11 Msun, a law speed of about 240 km/s canonical) and cold mass on Newton's law above it. It FAILS on X-COP
(+0.120 dex mean), groups (+0.13 to +0.43), X-ray ellipticals, growth and Cassini. Why this lane still runs:

| | QX28 | here |
|---|---|---|
| cold below the switch | the full share, in a pressure core | none, or capped at 30, 100, 300 rho_crit |
| cold above the switch | 5.562 M_b tracing the baryons | 5.41 M_b in a collapsed (NFW) halo |
| switch | one mass, from galaxies | five speeds |
| G11a (KRR), G13a | not run | run |

QX28's lesson is an expectation, not a blind spot: "the measured clusters sit between the two phases" when the cold traces the baryons.
Other neighbours: DCS1 (both on everywhere), FREECOLD (law off in every lens, galaxies included: G11a 958.6 / 968.7), CCB1 and JNT2 (law plus cold bookkeeping
of form B with a switch, the law's halo made of the cold charge), CCF1 and CSW (the switch speed moved, same bookkeeping), FMC1 (keep-out coupling on one metric).
None grades a baryon-only law below v_c with ordinary cold above it on these rows.

## 1. Which M_b sets v_f = (G M_b a0)^(1/4)

| row | M_b used for v_f | cold above v_c |
|---|---|---|
| G10a | the node's M_b (Upsilon L + 1.33 M_HI), so the side may change with Upsilon; bracket: side fixed at Upsilon 0.5 | 5.41 M_b, DCS1's halo P |
| G11a | every point mass the harness builds: lenses by histogram bin, neighbours, hosts (3 times the lens) | 5.41 M_b, DCS1's halo P |
| groups | M_b(R500), as FLP1 | reading L below |
| X-COP | M_b(R500) | reading L |
| G13a | M_b inside the catalogue R500 | reading L |

**Two readings of the cold amount in hot systems, fixed now.**
- **L, literal, sets the word:** 5.41 times the baryons inside R200. NFW, M200 = 6.41 M_b(R200), R200 at 200 rho_crit(z), Duffy concentration, solved
  self-consistently. Groups: M_b beyond R500 follows the group's own gas slope between R2500 and R500, stars constant. X-COP: gas slope of the last two
  tabulated decades of the profile inside its end. G13a: NWT7's `x` amount (5.41 M_b(R200) on the harness's halo shape).
- **H, information, never the word:** the harness's gas-scaled halo (LFX1; about 8.7 M_b), which is what DCS1's and the frozen file's "passes" refers to. **Its
  mass comes from the hydrostatic masses of the same 20 Lovisari groups**, so the group row passes by construction there.
If L and H give different words, RESULT.md says so in its first lines. Bracket for L: M_b(R500) taken as all the baryons; cold tracing the baryons.
Cold below v_c: NWT7's `core<w>`, wall in rho_crit0 (h 0.674), on the same halo.

## 2. Rows

- **G10a, G11a, G13a**: NWT7's loaders (HSX3, FREECOLD, HSX3 / LFX1), arms rewritten with the step. Lines 0.0660; 73.68 and the law alone 127.03 / 95.08; |Z| <= 2 in both
  h cells at f* 0.034.
- **X-COP inside R500**: GB1's `g_xcop` data and statistic (QX5's `xcop()`, 7 clusters, up to 5 radii 0.1 to 0.7 R500, mean of log10 M_obs / M_model). Stored control:
  law alone +0.467499 / +0.434523. Line |mean| <= 0.05. Points beyond R500 do not exist in it.
- **Groups at R2500.** FLP1 addendum A1, copied: "GROUPS BREAK THE LAW INSIDE R_3: median E_law > 0.10 dex and >= 3 sigma, in every star bracket (s = 0.5, 1, 1.5) and with
  all hydrostatic masses lowered 20 %. GROUPS FOLLOW THE LAW INSIDE R_3: |median E_law| <= 0.10 dex, or within 2 sigma of 0, in the primary and at s = 1. Otherwise
  NO VERDICT." Primary s = 0.75; error = bootstrap of the median and 0.05 dex in quadrature. Here E = lg(M_dyn / M_model). **Pass = FOLLOW**, all 20 groups; FLP1's
  own subset printed beside. Stored control: law alone +0.322 / +0.294 on that subset.

Order of nearness when no pair passes: fewest failed rows, then the smallest sum of excesses over the lines in units of each line.

**Counting systems near v_c:** SPARC galaxies (Upsilon 0.5), groups, X-COP, G13a clusters within 15 per cent of v_c. Lens bins are stacks and are listed separately.
**The jump:** log10 of total mass just above over just below v_c, at 30, 100, 300 kpc and R200, against the group scatter of E and SPARC's rms.

## 3. Step 2a, equations

Static, from NWT9's action with -V added inside the braces: lap phi = 4 pi G rho_b + V'(eta)/4 (+ NWT9's range term 4.5 xi (H0/c)^2 eta), grad eta = W(|grad phi|/a0) grad phi.
V = xi_m K0^2 eta^2 (eta/eta_*)^(m-2), K0 = 3 H0. Only xi_m / eta_*^(m-2) matters, so xi_m = 1 and eta_* is the one number, scanned.
Boundary: regular centre; enclosed source and eta both go to zero outside, found by shooting to 30 Mpc (NWT26's `profile` with the nonlinear term). Sources: point masses for
the galaxies; group and cluster baryons as a beta 2/3 gas sphere, core 0.05 / 0.1 Mpc, cut at 1 / 2 Mpc; point-mass bracket. Primary xi = 0, bracket NWT9's 1 Mpc value 2.9e4 / 2.7e4.
"Extra pull" is W g against the same without V.

## 4. Step 2b, causes, named now

1. **A late kick** given to the cold component in collapsed systems (CK1 to CK4's kick): speed v_k 300 to 650 km/s, released at collapse in haloes above 1e11 Msun. The upper part is the range the
   record ran; no published range can be read here without network, so this row is PROVISIONAL whatever it gives.
2. **The cold component feels Newton only** (NWT9's theorem). Not a new number. It matters because CK1's galaxies kept their kicked cold in the law's deep potential; here
   that potential does not act on it.
Stored inputs: CK4's transfer, growth and forest lines and code; the retention by halo mass measured in the record's kicked run (L388) as the check on "kept in clusters".

## 5. Controls, MUTATE, Lean

v_c = infinity with `none` and with the cores: NWT7's stored values. v_c = 0 with the law kept on: DCS1's uncapped values; v_c = 0 in the model proper is Newton plus the share: G13a reading H must
give LFX1's -1.0923. MUTATE: sides swapped; the word must change, exit 1. Lean: the two sides; the jump; V carries no K, so it leaves the kinetic form alone; a twin that fails.

Expected, per the frozen file: PARTLY 55 / 45. My own addition: G13a under reading L is as likely a breaker as the groups.
Termination line: NWT27; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
