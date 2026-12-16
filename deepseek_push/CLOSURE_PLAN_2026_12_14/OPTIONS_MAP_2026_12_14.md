# OPTIONS MAP — EVERY ROUTE TO A PASS, WHAT IT NEEDS (2026-12-14)

Information only. Written against the registered outcome tables (PRX1,
`closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md`, adopted 2026-12-09b) and
the board at FINAL_CLOSURE §42/§48 (10 PASS / 5 FAILS / 2 NOT DECIDED). kappa = 1/2, 5.41 and
L* FITTED; footings never pooled; adopts nothing; changes no gate word.

The point of the map: after the 12-14 work (G13a gas audit, Legacy+raw-gas lane, X-COP 5-cluster
check, QW23 aperture scan, white-paper assessment) and the swarm's QW18-22 lead, **every PASS
cell in PRX1 is owned either by an external survey-team product or by a dated decision of
Carl's**. No in-repo computation can turn a word.

## G13a — FAILS (Z +4.408 / +4.074, f* 0.034, KiDS-1000)

Registered PASS cell (PRX1 §1): ZN4's G-OUT-M3 Z with **only** the shear profile and its
covariance replaced; |Z| <= 2 in both h cells. D13-B = outer tangential shear at 1.42-3 Mpc
around the same 109-cluster eRASS1 sample, from a survey other than KiDS-1000 **or a deeper
KiDS release (KiDS-Legacy, DES Y6, HSC, Euclid)**, produced by those survey teams.

Tried and what it gave:
- plain KiDS-Legacy shear, record gas (KLC1): **Z +3.6632 / +3.3788 → FAILS**. So the registered
  shear-only arrival with the record's gas cannot pass.
- gas audit (this week): three independent readings of the M3 gas correction agree —
  raw eRASS1 photons with APEC **+0.094 +- 0.006** (RAW13b), five X-COP profiles **+0.099**
  (this week), GS4's two profile-read X-COP rows **+0.122** — against the record's **+0.005**
  (median of 33 single-aperture slope-converted rows, rms 0.116). Passing needs +0.094.
- raw gas (APEC) + KiDS-1000 shear (RAW13b V1): **Z +2.069 / +1.852** at f* 0.034 (h 0.672 over
  by 0.069), +1.733 / +1.534 at f* 0.0615 (passes). Word NOT EVALUABLE (K1 slope plant fails),
  FRAGILE (5 sweep items).
- raw gas + KiDS-Legacy shear (G13A_LEGACY_RAWGAS): **Z +1.256 / +1.546** (0.034) and
  +0.910 / +1.283 (0.0615) → lane PASS, FRAGILE (ARF x1.1 → +2.001, over by 0.001).

Open: (a) a survey-team D13-B profile (not on record; the adjacent arXiv 2611.35104 DES-Y3 /
DECADE eRASS:5 profile fails PRX1's same-sample test); (b) a dated adoption of the raw-gas
normalisation (a measurement correction) — on KiDS-1000 it still reads 0.069 over at f* 0.034,
on the Legacy shear it passes; (c) a re-registered G13a criterion (gas scale, f* cell) — an
owner act. **Not reachable by compute alone.**

## G11a — FAILS — UNIVERSAL (NO-GO)

Registered PASS cell (PRX1 §6): D11a = a raw ESD profile 0.08-2.7 Mpc for isolated lenses
binned as KRR1's, from a release after KiDS-1000 (KiDS-Legacy or Euclid), with the measured
stellar-mass scale; PASSES if every radius group within 2 sigma and chi^2 p >= 0.01 at CENTRAL
in every R_3 variant. Produced by those survey teams.

Tried:
- record's own KiDS-Legacy measurement on host-free lenses (KLG1): FAILS, FRAGILE (0.5-1.1 Mpc
  group at +2.41/+2.32 sigma; chi^2 p 0.068/0.119; additive F1 reads PASSES). KLG1's own
  scope note: self-measured on a post hoc sample → outside PRX1 §6, information only.
- spectroscopically isolated sample on DR1/KiDS (KSI1): NO POWER (4,417 < 5,000 floor).
- isolation-conditioned model inputs (ISO1): FAILS; external field (EFG1): no.

Open: (a) D11a from the survey teams; (b) an owner re-registration (e.g. the additive form F1
would pass — KLG1); (c) the universal supply ceiling A/F 0.780043 < m_min 0.836789 / 0.787286 is
a conservation-type NO-GO: a different universal form is a new criterion, not a computation.
**Not reachable by compute alone.**

## G2 / G15 — FAILS (standing) / CANNOT BE DECIDED

Registered (PRX1 §2-3): D15 = the DR5 wide-binary label via the frozen pipeline and outcome map
(anchors 1.1614 / 1.1917, k = 3, sigma_sys(b) by the frozen O12 procedure). G15 PASSES if
LAW_FIRST_EXCLUDED; G2 then Carl's choice (G2-K keep FAILS, or G2-R retire).
- Today: gamma_hat 1.1375 / 1.1575, sigma_fit 0.0475 / 0.0487, sigma_sys(b) 0.0412 / 0.0300,
  sigma_b 0.0629 / 0.0572; label UNDECIDED both footings.
- A label needs sigma_b <= 0.0538 / 0.0639 if truth is Newton/anchor; the canonical floor
  sigma_sys(b) 0.0412 > 0.0269 (a label wherever gamma_hat lands is impossible without the
  systematic itself falling).
- New external numbers (white paper 2612.15663): measured boost gamma_g = 1.5 +- 0.2 →
  gamma_v = 1.2247 +- 0.0816 (inside alt band 1.1917-1.2267; 0.53 sigma above canonical band).
  DR5 "2030"; 10-15% of triples undetected even with DR5 + followup; 40% of model triples
  survive DR3-only cuts; discrimination at 0.8 <= v-tilde <= 1.5.

Open: DR5 (<= 2030); a screening/followup program on the DR5 sample to cut sigma_sys(b);
an owner re-registration. **Data wait.**

## G10c — FAILS — NO-DATA (105-HUD median -0.422 / -0.459; AGC 114905 -0.658 / -0.697)

Registered (PRX1 §5): D10c = resolved 2D HI (kinematic inclinations, rotation curves) for HUDs
of the 105, >= 12 objects, plus AGC 114905's measured inclination and distance. PASSES only if
the 105-HUD upper 95% end >= -0.10 **and** AGC 114905's own interval reaches the line. Today the
upper ends are -0.285 / -0.323 — about 0.2 dex short; a 12th object alone does not move it.

Tried: AGC 114905 raw VLA (CUBE_CD / RAW_CUBE): -0.658 / -0.697 (central tilt 25 +- 4 deg
confirmed). NRAO restore requests for the other 10 HUDs (17A-210; ~33 EBs) are listed in
`closure_2026_12_10/RAW_CUBE2_17a210_huds/NRAO_REQUESTS_FOR_CARL.md` — **need Carl's clicks**.
New external leads not yet on record: FRIDA (arXiv 2611.14635; 12 gas-rich UDGs, MeerKAT+VLA;
paper I gives HI density profiles and masses, rotation to follow), MeerKAT MALS group UDG
AGC 748816 (already MLS1), "An HI study of a large sample of UDGs" (2608.24225).

Open: NRAO clicks → the 10 raw cubes; the FRIDA/MeerKAT curves when published; a new resolved
sample. **Not reachable by compute alone.**

## G16 — NOT DECIDED

Registered (PRX1 §7): D16 = (i) pulsar line-of-sight accelerations from pulsars not among the 69
rows, or (ii) a published DR4 K_z not RKZ4's source; kill-only read (no PASSES without an
equation fixing the round shape — decision G16-H vs G16-P).
Tried: DPS1 (Donlon-lineage; B1 NO, B2 NO); R1 excluded both footings. The white paper's
pulsar-acceleration paragraph cites only Donlon-lineage work → no independent sample in sight.

Open: D16; the G16-P equation. **Data wait + owner decision.**

## G0b — FAILS — POSTULATED (theory-only)

No data row. The word stays FAILS until a lane with criteria frozen first derives rule 6's
charge from the action's own clock flow; the theta-sector has no period functional (QW15,
39 thm). POSTULATE-P declared the window P = tau* with A = 0.01692958116 / 0.01853029632
(2.720%). Open: that derivation, or an owner re-registration.

## 6. New-external-lead check (arXiv, 2026-12-14; added after the map was drafted)

- **2612.13134** (2026-12-08) eRASS1 gas density profiles, "universality" model: a profile-shape
  model along mass growth tracks; no per-cluster M_gas500 datum quoted -> no new number for the
  G13a gas normalisation.
- **2611.35104** (2026-11-25) DES-Y3 + DECADE weak-lensing 3D density profiles out to 35 Mpc,
  eRASS:5 clusters: already recorded in §48 as the adjacent catalogue; fails PRX1's same-sample
  test (not the 109-cluster G-OUT-M3 sample).
- **2612.01848** (2026-12-01) wide-binary triple contamination: ~18 % of triples survive
  Hernandez-type cuts, ~6 % remain undetectable even after the refined cuts -> feeds sigma_sys(b)
  for G2/G15; no D15.
- **2611.14635 FRIDA** (12 gas-rich UDGs, MeerKAT+VLA; paper I: HI surface densities, masses):
  its 12 AGC targets (198540, 114905, 242019, 121790, 238961, 219199, 198477, 238984, 189096,
  103435, 258576, 226721) have **zero intersection with the 105-HUD list** of HUD-G10c -> no
  D10c route there; AGC 242019 and 114905 are the record's own resolved-curve objects.
- **2611.35656** MeerKAT MALS group UDG AGC 748816: AGC 748816 is in the 105 list; already the
  record's MLS1 lane (its resolved-HI cube is on record).

## What is left, in one sentence each

1. **The only route from compute to a gate word** is a dated Carl decision on a measurement
   correction (G13a: raw gas; possibly with the Legacy shear) or a criterion re-registration
   (G11a additive form; G16-P; G0b; the G2/G15 table; the G10c count).
2. **The data waits** (DR5 <= 2030, D13-B, D11a, D10c, D16) are unchanged today; none delivered.
3. **The one new live lead** is theory-side: QW18-22's quiescence residual (a second argument
   carried by a group's stellar population), with QW23 aperture-robust done. It can move no
   gate word either — it is the B2 programme, not a gate.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
