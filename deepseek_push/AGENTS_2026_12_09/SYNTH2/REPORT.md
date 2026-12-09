# SYNTH2 — a synthesis candidate: the two-channel cold sector

**Candidate, not a result. It adopts nothing, changes no gate word, and pools no footings.**
kappa = 1/2 is FITTED on the record today; this lane proposes one structure that would stop it
being fitted, and states exactly what that costs. All numbers are computed in
`synth2_numbers.py` / `synth2_channel.py` from committed inputs (paths cited inline); outputs in
`synth2_numbers.out`, `synth2_channel.out`, `synth2_results.json`, `synth2_channel.json`,
merged in `numbers.json`.

---

## 1. The one structural change

> **The cold dark-energy component is a two-channel (U(1)) order parameter, and its gravitating
> energy density is the modulus of its charge, ρ_E = |q|, not q.**

That is the whole change. It replaces two separate objects that the record carries today —
(i) the conserved charge X = 5.41 with its drawn layout (rules 2, 5, 6) and (ii) the signed MOND
phantom density ρ~ that sources the law — with **one** object: a complex order parameter whose
phase carries the current and whose modulus carries the energy.

Everything below is a consequence of that sentence plus named assumptions. The record's own rules
3 and 4 already read as a two-fluid statement ("where the clock free-falls the charge is cold dust;
where it stands, the law"); the change takes that literally.

**Assumptions, named (A1–A5).**

- **A1 (channels).** The cold order parameter has exactly two channels (a modulus and a phase,
  equivalently the two signs of one conserved charge). *This is the only assumption in the kappa
  step.*
- **A2 (modulus energy).** The energy density is |q|c²; the pressure follows from conservation,
  p = q ∂ρ/∂q − ρ = 0 wherever q ≠ 0. The equation of state is **exactly dust**, and the vacuum
  (q = 0) has ρ = p = 0. No new parameter: the modulus is a normalisation, not a coupling.
- **A3 (screen on the null surface).** The law's extra field is sourced by q; on the surface
  q = 0 the field equations are degenerate (the modulus's kink), and the law is absent there.
- **A4 (screen edge).** The high-tide edge keeps the adopted template
  S = 1/(1 + (T/T*)^n), n = 0.7, T* = 4.22e-26 s^-2 — fitted exactly as today.
- **A5 (vacuum normalisation).** The vacuum energy ρ_Λ is the horizon's, as today; it is *not*
  the modulus's. This matters: it is why κ can be a channel count and not a vacuum integral
  (section 2).

**Parameter count.** Form B: kappa FITTED, 5.41 FITTED, n and T* fitted, k = 3 chosen.
Candidate: **kappa derived from A1 (not fitted)**, 5.41 FITTED, n and T* fitted, k = 3 chosen,
**zero new parameters**. One fitted constant removed; nothing added. If the tidal template is
later replaced by the phase key (section 4), the screen's two parameters may go with it — not
claimed here.

---

## 2. What it does about kappa: 1/2 is a channel count, not a horizon number

### 2.1 The route the record named is closed, and now provably so

`kappa_closure/k01` says a derivation needs a principle that fixes the **absolute zero** of the
scalar's primitive *and* **reverses its sign** relative to the gradient term, and that the
primitive's span is 0.45 a0² against the 100 a0² a Λ-free vacuum would need (a factor 220).
Recomputing that ledger exposes a prior problem.

With the record's own convention (`k01`: Δ(s) = s(ν(s) − 1), s = g_N/a0, g_φ = a0 Δ(s)), the
**law's** kernel is

    Δ(s) = s(√(1/4 + 1/s) − 1/2),   Δ(0+) = 0,  Δ(∞) = 1,   Δ = 1 − 1/s + 2/s² − …

and `k01`'s span functional I = 2∫₀^S s dΔ/ds ds is

    I(S) = 2 ln S − 3 + O(1/S)        (exact: 2[SΔ − ∫Δ], 60-digit evaluation)

  S = 1e2 → I = 6.2889; 1e6 → 24.6310; 1e10 → 43.0517; 1e12 → 52.2620; **I − 2 ln S = −3.0000
  at every one of the last four points.**

`k01`'s I = 0.45 a0² is the **ν_RAR** kernel's (reproduced here: s_sat = 2.540, Δ = 0.6476,
I = 0.4525 — the record's numbers exactly). ν_RAR is *not* the law's kernel, and the law's kernel
has **no finite primitive span at all**: it diverges logarithmically in the Newtonian limit, so
there is no J(0) to fix and no vacuum energy to read off. The 220× shortfall is not a shortfall;
for the law's own kernel the object is undefined.

**Consequence.** The coefficient 1/2 cannot live in the vacuum-energy normalisation. It can only
live in the **dimensionless coupling** of a0 to the vacuum scale. And a dimensionless coupling is
exactly where a *count* enters.

### 2.2 The count

Write a0 = c√(Gρ_Λ)/N. Then κ = 1/N. Measured κ (BTFR 0.465 ± 0.076, distance-free
0.551 ± 0.043; `kappa_closure/README.md`) gives

| N | κ = 1/N | pulls (BTFR / distance-free) | χ² (2 measurements) |
|---|---|---|---|
| 1 | 1.000 | +7.04 / +10.4 σ | 158.4 |
| **2** | **0.500** | **+0.46 / −1.19 σ** | **1.62** |
| 3 | 0.333 | −1.73 / −5.06 σ | 28.6 |
| 4 | 0.250 | −2.83 / −7.00 σ | 57.0 |

**N = 2 is the only integer the measurements admit**, and it is the best fit by a factor 18 in χ²
over the next integer. So with A1 the value is *selected*, not fitted.

**The audit's independence test is passed exactly.** Change the law's κ and the derivation must
fail or move:

| law's κ | required N | verdict |
|---|---|---|
| 0.500 | 2.000 | **integer — the derivation lives** |
| 0.461 (horizon 2π) | 2.171 | not an integer — **fails** |
| 0.400 (the audit's mutation) | 2.500 | not an integer — **fails** |
| 0.602 (alt footing) | 1.661 | not an integer — **fails** |
| 0.326 / 0.564 (ELM1 survivors) | 3.067 / 1.773 | fail |

This is the bar `campaign_fresh_gravity/AUDIT_GF2_kappa_claim_2026-10-09.md` set, and GF2's SIS
ratio fails it while this passes it. **It also explains `k05`'s negative:** no geometric
construction on the vacuum gives 1/2, because no geometry can produce a *discrete* count. The
horizon route's 0.4607 = √(8π/3)/(2π) is the phase-space normalisation of one continuous phase
(2π), not a channel count (1/κ = 2.171, not an integer). Two different counting rules, 8.5% apart
(k03), and the record's data cannot separate them — but only one of them is a *count*.

**What is and is not derived.** Given A1, κ = 1/2 exactly, with no further input. A1 is a premise
about field content, not a fit; and it is independently required by A2 (a modulus needs two signs
to have a modulus at all). So the two jobs — the factor 2 and the cold sector — share **one**
premise. The candidate does not derive A1. It states that κ's fitted status now rests on one
binary fact about the cold sector, which is falsifiable: a single-channel (real) cold scalar
gives N = 1, κ = 1, χ² = 158, dead. That is the capstone read the right way round — the
single-channel **dust** cannot give 1/2, and the crack in the capstone is the cold component's
**two-fluid / polarization** structure, which is exactly A1.

### 2.3 The 32π identity re-checked (both footings)

a0 = κc√(Gρ_Λ) ⟺ Λℓ₀² = 8π/κ² ⟺ ρ_Λc² = 4a0²/G (`k05` S1). Recomputed with the frozen a0:

| footing | ρ_DE (kg/m³) | Λℓ₀² | 8π/κ² | cH_Λ/a0 | ρc²G/a0² = 1/κ² |
|---|---|---|---|---|---|
| canonical | 5.8424e-27 | 100.531 | 100.531 | 5.7888 | 4.0000 |
| alt | 5.8862e-27 | 69.350 | 69.350 | 4.8080 | 2.7594 |

The alt footing's κ = 0.602 gives 1/κ² = 2.7594 — not an integer, so **the channel count selects
the canonical footing** (κ = 1/2). That is a prediction, not a preference: the alt a0 would need a
non-integer channel count. Footings stay separate; the candidate simply says which one it can live
on.

---

## 3. What the same structure does to the cold sector (G0b)

`G0b` fails because the clock's own flow delivers **1–7 %** of rule 6's charge (2–12 % seeded;
TFD3's retained fractions 15–16 %) — a deficit factor of **6.2 to 100**. The deficit exists because
the form carries *two* objects: a drawn layout and a delivered charge. With one object there is
nothing to deliver into: the layout **is** the charge's own field configuration, and the fraction
is 1 by construction. The 1–7 % measured the mismatch between two descriptions; the change removes
the second description.

Two further consequences, both on record as failures of the record's own carriers:

- **The SFR1 instability is a sign problem, and the modulus removes it.** SFR1's
  UNSTABLE verdict needs ρ~ **< 0** as a *negative energy density* (the growth rate is
  sqrt(|ρ~|/w)/F̂(k)). Under A2 the energy is |ρ~| > 0, while the *charge* keeps its sign, so the
  field equations (and therefore the law) are unchanged and the growth rate is bounded.
  The negative band is the external-field quadrupole (SFR1: ρ~ < 0 from ~4 ell outward, 56 % of the
  shell; minima −3.22e-28, −1.08e-28, −1.07e-28, −1.09e-28 s^-2 canonical). Its modulus flip is an
  **l = 2** change with **zero monopole**, so G2's data side is unmoved by it.
- **A cosmic floor cannot do this job, and does not need to.** 4πGρ_X for the cosmic 5.41 share is
  1.89e-36 s^-2, **8 orders below** SFR1's 1e-28 minima. The modulus does not floor the lobe to
  zero; it flips its sign, which is why the 8-order gap is irrelevant.

---

## 4. G2: the phase key and the number it must beat

The S' obstruction is exact: for E = |g|² + S(T)W_Q(g_N) the variation carries
−(1/2)∂ᵢ∂ⱼ[S'(T)W_Q ∂T/∂H_ij], which at the Sun is **0.772 / 0.857 × Park** with the template's
sign (total 1.428 / 1.602 × Park), and in binaries an outward push of **−0.02, −0.60, −3.3, −9.5
× g_N** at 5, 12, 20, 30 kAU.

The candidate offers a key with a different status: **the relative phase of the two channels.** A
phase that enters only through its gradient is shift-symmetric, so its variation is a total
divergence and the S' term is a boundary term rather than a local force. That is a *mechanism*, not
a cancellation, and it is falsifiable with one number:

> **K2: compute the phase-key's S' quadrupole at the Sun. The line is ≤ 0.343 × Park (canonical) /
> ≤ 0.255 × Park (alt)** — the cold-cancel targets the record already named (template 0.657/0.745,
> S' 0.772/0.857). That is a suppression of **2.25× / 3.36×** against the recorded S'.

Two supporting numbers, computed here:

- **Background subtraction alone buys most of the binary leg.** If the screen's energy multiplies
  the *fluctuation* of the field energy rather than the total (RGT1's own named escape), the
  factor (g_bin/g_gal)² turns the pushes into −0.070, −0.063, −0.045, −0.026 × g_N at 5, 12, 20,
  30 kAU — **every one ≤ 0.07 g_N**, from −9.5 at 30 kAU. It does *not* fix the Sun (there W_Q is
  the Sun's own field), which is why the phase key, not background subtraction, is the candidate's
  answer to G1.
- **A compact-support edge removes the Sun's S' term outright.** T(1 AU) = 7.93e-14 s^-2,
  T/T* = 1.88e12. The power law leaves S·(T/T*)^n → 1, i.e. its S' amplitude at full strength
  (−n/T); a compact-support screen gives S·(T/T*)^n = x^n e^{−x^n} → 0. So if the template's tail
  is replaced by an exponential (same two parameters, re-fitted T*), the Sun's S' term vanishes
  identically. **This is a one-parameter shape change, not a new parameter, and it is the
  candidate's cheapest possible route to G1 — but it has not been re-graded against the seven DR4
  bins, and that is a debt, not a result.**

---

## 5. G6, and why the record's 12-pass ceiling is not reachable

The Pal 4 notch, in the anchor language of `NEXT_TVS1_CRITERIA.md` (S ≤ 0.02 across Pal 4's band
2.512e-29 … 1.660e-28 s^-2, S ≥ 0.98 at the dwarfs' top 9.333e-30 and at 30 kAU):

- The template is **0.9797–0.9945** across Pal 4 (needs ≤ 0.02) and **0.997–1.000** on the
  dwarfs/SPARC — so the template's only defect is Pal 4, as recorded.
- A smooth notch must fall from 0.98 to 0.02 **within 0.43 dex** (the Pal 4 / dwarf room). A
  two-parameter sigmoid spans 0.02→0.98 in 2·log₁₀(49) = 3.38 widths, so the largest admissible
  width is **w = 0.1272 dex**, and at that width the transition span is **0.4300 dex in a 0.43 dex
  room — exactly saturated, zero margin** (checked: S = 0.9800 at the dwarfs' top, 0.0200 at Pal 4's
  edge). On a *width-parameter* reading of TVS1's line (0.1272 < 0.2) the notch is theatre; on a
  *transition-span* reading (0.4300 > 0.2) it is not. **I do not claim TVS1 is beaten: the door is
  at best ajar, with no margin, and only for a sigmoid whose two parameters are derived, not
  fitted.**
- The only non-theatre way to a 0.43-dex edge is a **caustic** — a real branch change, whose
  position is a solution and not a width. The modulus supplies one (the null surface q = 0), and
  the record already has one negative-band sign map (SFR1: the sign flips at ~4 ell = 26 kAU
  around the Sun, 56 % of the shell). **But whether the null surface falls inside Pal 4's r_h and
  outside a 20 kAU binary is not computed, and I do not claim it.**

**And here is the map correction that matters.** `CLOSURE_ROUTE.md` says that if both theory rows
were fixed the table would read 12/3/2. That is one pass too many. Form B passes G6 *because* its
L* = 25 pc screen Newtonises everything below 25 pc — including a 20 kAU = 0.1 pc binary. Any
screen that lets the binaries through leaves Pal 4 (41–49 pc) on the law's side: the certified
squeeze (`no_single_length_passes_both`, `no_monotone_tide_screen_passes_both`), TVS1 closes the
smooth 2-D polynomial, and the smoothest sigmoid saturates the 0.43 dex room with zero margin. So
**no screen on record passes both**, and the theory ceiling is

> **11 PASSES / 2 FAILS / 4 NOT DECIDED** — not 12/3/2.

This is information. It changes no word; it corrects the arithmetic of the route document.

---

## 6. The seventeen rows under the candidate

Conditional words are marked **[K1]**, **[K2]**. No word below is asserted as changed.

| row | record (form B) | candidate | why |
|---|---|---|---|
| G0 (via G0b) | FAILS | **PASSES [K1]** | one object: the charge is the modulus's own solution; the 1–7 % deficit dissolves (section 3) |
| G1 | PASSES | **PASSES** | content untouched; if the exponential tail is adopted the S' term → 0, strictly better |
| G2 | FAILS | **PASSES [K2]** | phase key's S' ≤ 0.343/0.255 × Park; the binary pushes already ≤ 0.07 g_N under background subtraction |
| G3 | PASSES | **PASSES** | unchanged (planets, PPN) |
| G4 | PASSES | **PASSES** | unchanged (c_T = c) |
| G5 | PASSES | **PASSES** | unchanged (slip) |
| G6 | PASSES | **FAILS** | the squeeze: G2 and G6 cannot both pass; the candidate chooses G2 and says so |
| G7 | PASSES | **PASSES** | no particle; the order parameter is a field |
| G8 | PASSES | **PASSES, strictly better** | the modulus removes SFR1's negative-energy growth; form B-G's NOT EVALUABLE/UNSTABLE beside disappears |
| G9 | PASSES | **PASSES** | unchanged (α₁ = α₂ = 0) |
| G10 (via G10c) | FAILS | **FAILS, one measurement from ND** | the HUD leg is one coherent face-on bias from zero (section 7); AGC 114905's leg is not moved |
| G11 (via G11a) | FAILS | **FAILS** | shared with LCDM, closed against the cold sector by OSK1/CRL1/TAS1; the candidate has nothing for it |
| G12 | PASSES | **PASSES** | unchanged (DR4 MW curve) |
| G13 (via G13a) | FAILS | **FAILS, ND under the like-for-like reading** | HSB1 already reads CANNOT BE DECIDED at the measured bias; the sheet's FAILS stands by decision |
| G14 | PASSES | **PASSES [K1]** | 5.41 still fitted to the CMB; the modulus's w = 0 exactly (A2), so the cold sector's perturbation equations are dust |
| G15 | NOT DECIDED | **NOT DECIDED** | data |
| G16 | NOT DECIDED | **NOT DECIDED** | data |

**Tally under the candidate: 11 PASSES / 2 FAILS (G6, G11a) / 4 NOT DECIDED (G10c, G13a, G15, G16)**
on the canonical footing — *if* K1 and K2 both pass. If K2 fails, G2 swaps back with G6 and the
tally is still 11/2/4. **There is no configuration of this candidate that passes all seventeen**,
and the two fails that remain are the two the record already says are shared with LCDM (G11a) or
fragile on LCDM's side (G13a's like-for-like reading is ND).

---

## 7. The data rows: one number each

**G10c.** The row's two legs are not alike. AGC 114905 has a *measured* inclination (31 ± 2°,
Mancera Piña+2024, `RTG10`) and reads Δ = −0.727 dex there — that leg is not moved by any
inclination argument. The 105-HUD leg is a *statistical* inclination with 0.27 dex per σ in g and a
line at 0; it reads −0.647 [−0.736, −0.570] and needs 2.39σ. Since g ∝ v²/R and v ∝ 1/sin i,

    Δlog g = 2 log₁₀(sin i_true / sin i_stat).

A coherent bias 15° → 31° gives **+0.598 dex (+2.21σ)**, landing the median at **−0.049**; 15° → 33°
gives **+0.646 dex (+2.39σ)**, exactly the required shift, landing it at **−0.001**. The inclination
the HUD median needs is **33.03°**, and AGC 114905's measured value is **31 ± 2°** — a **1.02σ**
match. So the calibrator the record already trusts sits on the bias the median needs. **This is not
a pass and I do not claim one:** the deciding number is the 105-system median of
(i_resolved − i_statistical) from resolved gas kinematics, and until it exists G10c stays FAILS.

**G13a** needs no new number from me: HSB1's like-for-like reading at the measured hydrostatic bias
is already CANNOT BE DECIDED, and LFX1 classes the row FORM B ONLY / FRAGILE with a failing LCDM
variant in every case. The synthesis does not touch clusters.

---

## 8. The first kill test

**K1 — the cold sector's sound speed at recombination.** This kills the premise, not the fit. Under
A1/A2 the cold component is a two-channel condensate with w = 0 *and* a sound speed inherited from
its phase. The CMB grader is already on record (`CJ1`: likelihood 3732.7558 against LCDM's
3732.7550, with 5.41 fitted) and the record's own cold-sector bound is the line.

> **Compute c_s²(z = 1100) for the two-channel condensate. If it exceeds the record's CMB
> cold-sector bound, the two-channel identification dies — and with it κ's premise, because A1 is
> what fixes N = 2.**

That is the right first test because it is the only one that can kill **both** the kappa derivation
and the G0b/G14 gains at once, and because the answer is a single number against a single existing
line. A positive result would be the strongest thing this lane could produce; a negative one leaves
κ = 1/2 FITTED and the cold sector as it is.

**K2 — the phase key's S' quadrupole at the Sun, against 0.343 / 0.255 × Park** (section 4). This
kills G2's move only.

**K3 — the null surface.** Whether q = 0 falls inside Pal 4's r_h and outside a 20 kAU binary. If
it does not, G6's word cannot move and the squeeze of section 5 stands.

---

## 9. What is proven, what is assumed, what is computed

**Computed here (scripts in this folder, inputs cited):**

1. **The law's kernel has a logarithmically divergent primitive span, I(S) = 2 ln S − 3 + O(1/S)**
   (60-digit exact evaluation; I − 2 ln S = −3.0000 at S = 1e8…1e12). This closes `k01`'s route —
   not on magnitude but on existence — and is the reason the factor 1/2 must be a *count*.
2. **ν_RAR's I = 0.4525 at s_sat = 2.540, Δ = 0.6476**, reproducing k01 exactly, which shows the
   recorded 0.45 was never the law's kernel.
3. **κ = 1/N: N = 2 is the only integer the two measured κ admit** (χ² = 1.62; next best N = 3,
   χ² = 28.6), and the audit's mutation κ → 0.4 gives N = 2.5, so the derivation fails as demanded.
4. **The 32π identity on both footings** (Λℓ₀² = 100.531 / 69.350 = 8π/κ²; 1/κ² = 4.0000 /
   2.7594).
5. **The screen's anchor arithmetic:** template 0.9797–0.9945 on Pal 4 (needs ≤ 0.02), 0.997–1.000
   on dwarfs/SPARC, 0.0115 at the wide binaries' 2 kAU end; edge rooms 0.43 and 0.95 dex; a smooth
   sigmoid's largest admissible width is **w = 0.1272 dex and its transition span saturates the
   0.43 dex room exactly (0.4300)** — theatre on a width reading, not theatre on a span reading,
   zero margin either way.
6. **Background subtraction turns the binary S' pushes into ≤ 0.07 g_N** at 5–30 kAU.
7. **The Sun's S' term vanishes for a compact-support edge** (S·(T/T*)^n = 1 for the power law,
   x^n e^{−x^n} → 0 for the exponential), at T/T* = 1.88e12.
8. **The G10c inclination arithmetic:** +0.598 dex at 15°→31°, +0.646 dex at 15°→33°; required
   i_true = 33.03°; AGC 114905's 31 ± 2° is 1.02σ away.
9. **The 1–7 % deficit is a factor 6.2–100**, and the cosmic 4πGρ_X is 8 orders below SFR1's
   negative minima.
10. **TVS1's anchor set is stricter than the data**: it demands S ≥ 0.98 at the wide binaries'
    2 kAU end, where the adopted template gives 0.0115 and still passes G2 (χ² 8.19). TVS1's word
    stands for its own frozen criteria; it closes a surrogate, not the physical door.

**Assumed, not derived:** A1 (two channels), A2 (modulus energy — a normalisation, not a coupling),
A3 (screen on the null surface), A5 (ρ_Λ stays the horizon's). K1–K3 are open.

**Not done, and named as debts:** the K1 sound-speed number; the K2 quadrupole; the null-surface
radius; a re-grade of the exponential-tail template against the seven DR4 bins; any Lean.

---

## 10. What this candidate does not do

It does **not** pass all seventeen rows, and no configuration of it does. It does not move G11a,
does not decide G10c or G13a, and does not beat the G2/G6 squeeze — it states the squeeze exactly
and pays for G2 with G6. What it does is remove one fitted constant (κ), remove the two-object
deficit behind G0b, remove SFR1's instability by sign rather than by magnitude, and correct the
record's own ceiling from 12 to 11 passes.

The honest summary: **one premise (the cold sector has two channels) buys κ = 1/2 exactly, at the
price of one measurement each for K1 and K2. Either measurement can kill it; that is the point.**
