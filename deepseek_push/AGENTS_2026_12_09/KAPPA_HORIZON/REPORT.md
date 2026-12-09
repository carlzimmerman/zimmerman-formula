# KAPPA_HORIZON — the horizon-thermal coefficient, and the different principle the law's ½ needs

**Word: 0.461 FROM THE DE SITTER THERMAL SCALE. THE LAW'S ½ IS NOT A HORIZON COUNT — IT NEEDS THE TANGHERLINI FREE-FALL HORIZON AT R✳ = c/√(Gρ_DE) WITH A π-EVEN (NEWTON) COUPLING, AND THAT HORIZON IS NOT IN THE DE SITTER SPACETIME.**

Everything below is computed by `kappa_horizon.py` (19 checks, 0 FAIL, `kappa_horizon.out`); every number is in `numbers.json`. Constants are the repo's committed ones (G = 6.674e-11, c = 2.998e8, Mpc = 3.0857e22, H0 = 67.4, Ω_Λ = 0.685) so the values are comparable with k01/k03/k05 row for row. Footings are separate everywhere; nothing is pooled. Nothing is adopted; no gate word is changed.

---

## 1. The target, the bar, and what "the law's normalisation" means

The law is

    g²/(a0 + g) = g_N,        ν(y) = ½ + √(¼ + 1/y),   y = g_N/a0,

and the coefficient to derive is the one in

    a0 = κ c √(G ρ_DE),       κ = ½ today (FITTED).

**The ½ in ν is not κ.** In the deep limit ν(y)√y → 1 exactly (sympy), so g = √(a0 g_N): a0 is the coefficient of √g_N with no ½ anywhere. In the high-acceleration limit ν − 1 − 1/y → 0, so g = g_N + a0. The ½ in ν is the interpolation's; it does not enter a0's normalisation. This matters because a derivation of κ must not be able to hide inside the interpolating function.

The bar is the audit's (`campaign_fresh_gravity/AUDIT_GF2_kappa_claim_2026-10-09.md`): change the law's κ to 0.4 and the derivation must fail or move. A "derivation" that returns ½ whatever the law says (GF2's SIS ratio) is a naming identification, not a derivation. P-T below returns a fixed number and does not read the law's κ: at κ_law = 0.4 its prediction is 15.2 % high, so it is falsifiable (check G1).

Footings: canonical a0 = 9.3603e-11 m/s² ⇒ κ_foot = 0.49988 on ρ_Λ(Planck H0); alt a0 = 1.1312e-10 m/s² ⇒ κ_foot = 0.60411. Never pooled.

---

## 2. The de Sitter dictionary (exact)

With H_Λ = H0√Ω_Λ = 1.807805e-18 s⁻¹:

| quantity | exact form | value |
|---|---|---|
| de Sitter radius | L = c/H_Λ | 1.658365e26 m |
| surface gravity | κ_sg = c²/L = cH_Λ | 5.419798e-10 m/s² |
| Gibbons–Hawking temperature | T = ħc/(2πLk_B) = ħH_Λ/(2πk_B) | 2.197680e-30 K |
| horizon entropy | S = A/(4ℓ_P²) = πc⁵/(ħGH²) = πL²/ℓ_P² | 3.307826e122 |
| horizon area | A = 4πL² | 3.456e53 m² |
| Komar mass | M = c³/(2GH_Λ) | 1.116676e53 kg |
| vacuum density | ρ_Λ = 3H_Λ²/(8πG) | 5.845184e-27 kg/m³ |

The chain that every horizon route must pass through:

    c H_Λ = √(8π/3) · c √(G ρ_Λ),      Z ≡ √(8π/3) = 2.894405018.

Numerically cH_Λ/(c√(Gρ_Λ)) = 2.894405018233071 against √(8π/3) = 2.894405018233071, relative difference 2.2e-16. The Friedmann normalisation is exact at d = 4: H² = 16πGρ/((d−1)(d−2)) = 8πGρ/3. The 8π is Einstein's; the 3 is (d−1)(d−2)/2 at d = 4.

Also checked exactly (A2–A5):
- S = A/(4ℓ_P²) = πc⁵/(ħGH²) = πL²c³/(ħG), all three agree to 1e-16.
- κ_sg = c²/L = cH_Λ to 0 (the static-patch Killing vector is normalised by |ξ| = 1 at r = 0, so this normalisation is not ambiguous for pure de Sitter).
- T_U(a) = ħa/(2πck_B) at a = cH_Λ equals T_dS exactly: **the 2π cancels in a temperature match.**
- k_BT_dS·S_dS = c⁵/(2GH_Λ) = M_Komar c²: the only ħ-free horizon energy, as it must be, since a0 has no ħ.

---

## 3. Why every horizon answer has the shape κ = N√(8π/3)

There is exactly one acceleration in the de Sitter data. From (c, H_Λ) it is cH_Λ; from (c, G, ρ_Λ) it is c√(Gρ_Λ); the two are the same up to Z (§2). ħ and k_B cannot enter a0 (a0 is classical and the only ħ-free combination of the horizon data is k_BT·S = c⁵/(2GH)). Therefore **any** horizon principle gives

    a0 = N · c H_Λ,    κ = N · Z,    N a pure number.

So a horizon principle can only supply N. The 8π and the 3 are already spent inside Z. This is the same "forced kernel" the repo recorded (`opus_48_extended_research/reviews/DERIVE_Z_FRESH_RUN_VERDICT_2026-06-15.md`, `sonnet55_push/puzzle_32pi/README.md` §6): the remaining content of κ is one pure number.

Consequences, exact:
- κ = ½ requires N = ½/Z = √(3/(32π)) = 0.172747075 — an *irrational* count. No rational count can give ½: κ = N√(8π/3) = ½ forces π = 3/(32N²), rational for rational N (check B2; Lindemann). This alone rules out every "counting" story for ½ that uses integers, halves, quarters or sixths.
- κ = √(8π/3)/(2π) requires N = 1/(2π) = 0.159154943.
- κ_½²/κ_2π² = 3π/8 = 1.178097245, so κ_½/κ_2π = √(3π/8) = 1.085401882: the 8.5 % is a transcendental ratio, not a unit choice.

---

## 4. The derivation I can state: P-T, the horizon thermal scale

**Principle P-T.** *The MOND acceleration is the de Sitter horizon's thermal scale: a0 = k_B T_dS c/ħ.*

Steps, with the exact factors:

1. **The 2π is geometric, not a convention.** Euclidean de Sitter is a round S⁴ of radius L. Smoothness at the horizon (no conical deficit) fixes the thermal-circle period β = 2πL/c, hence T_dS = ħc/(2πLk_B) = ħH_Λ/(2πk_B). The 2π is the circumference of the thermal circle.
2. **Convert the temperature to an acceleration.** a0 = k_B T_dS c/ħ. In natural units (ħ = k_B = c = 1) this is a0 = T_dS: acceleration and temperature both have dimension 1/length. Equivalently, the Rindler length of a0 is the thermal wavelength:
   c²/a0 = λ_T = ħc/(k_BT_dS) = 2πL. Checked: c²/a0 = 1.041982e27 m = 2πL exactly.
3. **Read off the coefficient.**
   a0 = c²H_Λ/(2π) = cH_Λ/(2π) = [√(8π/3)/(2π)] c√(Gρ_Λ).

    **κ_PT = √(8π/3)/(2π) = 0.460658865962**,  a0 = 8.625877e-11 m/s² on Planck H0 / Ω_Λ = 0.685.

Exact algebra: κ_PT² = 2/(3π) = 0.2122066 (sympy), and κ_PT² − ¼ = (8 − 3π)/(12π) ≠ 0. The equality κ_PT = ½ would need π = 8/3.

**What this derivation is and is not.** It is exact, ħ-free, uses only the horizon temperature and the Friedmann normalisation, and produces a fixed number that can be wrong. It is *not* a derivation of the force law: it fixes a0's normalisation only, which is what this lane was asked for. And the crucial step — step 2 — is a **scale identification** (a0 equals the horizon temperature in natural units), not a force derivation. The competing identification of the same thermal data, "match the Unruh temperature of a0 to T_dS", gives a0 = cH_Λ, N = 1, κ = 2.894 (§5, D3): the 2π cancels in a matching and does not cancel in the identification. So horizon thermodynamics does not *force* 0.461 in the strong sense; it offers a discrete family (§6), and 0.461 is the member the data leave standing. I state that plainly rather than dress the identification up as a theorem.

**Status against k01's obstruction.** k01 proved that the present action class has J → J + C, so no equation of the action relates a0 to Λ, and that the coefficient needed in the action route is 7.7 against (2−K_B) ∈ [1.75, 2]. A horizon principle is precisely a structure outside that action: it fixes a0 as a boundary condition of the horizon state rather than as a term of the Lagrangian, so the 7.7 obstruction does not apply. But it also does not solve k01's sign problem: a0 no longer needs to come from the scalar's primitive, so the primitive's negative vacuum energy (K3) is evaded, not cured. If ρ_DE is sourced by the cold component rather than by Λ, H_DE = √(8πGρ_DE/3) replaces H_Λ and every formula above holds verbatim with ρ_DE.

---

## 5. Factor ledger — the five checks the brief asks for

**D1 Friedmann.** H² = 16πGρ/((d−1)(d−2)); at d = 4, 8πGρ/3. Z² = 8π/3 exactly. 32π/3 = 4Z² exactly; the "3" is (d−1)(d−2)/2 = 3 at d = 4. Nothing else is in it.

**D2 de Sitter entropy.** S = A/(4ℓ_P²) = πL²/ℓ_P², so 1/L² = π/(Sℓ_P²) and

    a0² = 3κ²H²/(8π) = 3κ²c²/(8πL²) = 3κ²a_P²/(8S)   ⇒   a0/a_P = κ √(3/(8S_dS)).

At κ = ½ this gives 9.3625e-11 m/s² against the canonical 9.3603e-11 (ratio 0.99976). The 1/√S holographic scaling is exact; it is another way to write the one-parameter family, not a second equation, so it does not fix κ.

**D3 Unruh temperature.** T_U(a) = ħa/(2πck_B). Matching T_U(a0) = T_dS gives a0 = cH_Λ, N = 1, **κ = Z = 2.89396** — 479 % above the canonical footing. This is the well-posed "matching" principle, and it is excluded. The 2π cancels; it cannot be used twice.

**D4 Surface gravity.** κ_sg = c²/L = cH_Λ. Taking a0 = κ_sg is D3 again (N = 1). Taking a0 = κ_sg/2 (Schwarzschild's c²/(2r) at r = L) gives N = ½, κ = 1.447 (§6, row 2). Neither is ½ of the law.

**D5 The 32π/3 factor.** (cH_Λ/a0)² = (Z/N)². At κ = ½, N = 1/(2Z) and (cH/a0)² = 4Z² = 32π/3 = 33.5103. At κ = 2π-form, N = 1/(2π) and (cH/a0)² = 4π² = 39.4784. And

    Λℓ₀² = 8π/κ²,   ℓ₀ = c²/a0;   at κ = ½: 100.531 = 32π;

32π = 8π × 4 with 4 = 1/κ², and 1/κ = c²/(2R a0) is the ratio of the horizon length to the free-fall length: **every π in "32π" is Einstein's 8π, and the only content is 4 = 1/κ².** 32π/3 is 4Z², not an independent number. The "8 × Vol(B³)" reading is a d = 3 coincidence (the d-covariant object is 4 × 16π/((d−1)(d−2))), as `puzzle_32pi` §6 already recorded. And the "Z² horizon area" reading: a horizon with AΛ = 32π² sits at r√Λ = √(8π) = 5.0133, which is R✳ = ZL — see §7, where it is shown not to exist.

---

## 6. The census: every horizon counting number

N = a0/(cH_Λ), κ = N√(8π/3). Pulls are (prediction − measurement)/σ. The six measurement rows and the two footings (§1, §8) are separate everywhere; nothing is pooled.

| principle | N | κ | vs ½ | BTFR 0.465±.076 | dist-free 0.551±.043 | MNRAS BTFR 0.450±.073 | shape 0.58±.18 | CFG493 can 0.417±.095 | CFG493 alt 0.345±.078 |
|---|---|---|---|---|---|---|---|---|---|
| de Sitter surface gravity / Unruh–dS matching / Padmanabhan equipartition (1 bit/Planck area) | 1 | 2.89441 | +479 % | +32.0 | +54.5 | +33.5 | +12.9 | +26.1 | +32.7 |
| Schwarzschild c²/(2r) at r = L (= Newtonian ball at r = L) | ½ | 1.44720 | +189 % | +12.9 | +20.8 | +13.7 | +4.8 | +10.8 | +14.1 |
| Bekenstein-quarter equipartition (N_sur = S_dS, N_bulk = 2E/k_BT) | ¼ | 0.72360 | +44.7 % | +3.4 | +4.0 | +3.7 | +0.8 | +3.2 | +4.9 |
| Verlinde volume-law on the de Sitter horizon (1/6) | 1/6 | 0.48240 | −3.5 % | +0.2 | −1.6 | +0.4 | −0.5 | +0.7 | +1.8 |
| Verlinde's published a0 = cH₀/6 mapped to ρ_DE | 1/(6√Ω_Λ) | 0.58286 | +16.6 % | +1.6 | +0.7 | +1.8 | +0.0 | +1.7 | +3.0 |
| **de Sitter thermal scale [P-T, this lane]** | 1/(2π) | **0.460659** | −7.9 % | −0.1 | −2.1 | +0.1 | −0.7 | +0.5 | +1.5 |
| Newtonian ball of vacuum at R✳ = c/√(Gρ) | 4π/3/Z | 4.18879 | +738 % | +49.0 | +84.6 | +51.2 | +20.0 | +39.7 | +49.3 |
| **Tangherlini/Schwarzschild surface gravity at R✳, (D−3)/2 c²/R✳, D = 4** | 1/(2Z) | **0.50000** | 0 | +0.5 | −1.2 | +0.7 | −0.4 | +0.9 | +2.0 |

k03's two measurements combined (independence assumed, as k03): 0.5301 ± 0.0374. Sigmas: surface gravity 63.2; c²/2L 24.5; quarter equipartition 5.2; Verlinde-on-H_Λ 1.3; **P-T 1.86**; Verlinde-published 1.4; Newtonian ball 97.8; **Tangherlini-at-R✳ 0.81**.

Reading:
- **Every matching-type horizon principle is excluded by the data**: surface gravity/Unruh matching at 26–55σ, c²/(2L) at 5–21σ, quarter equipartition at 3–5σ. The universe's a0 is ≈ cH/5.8, a factor ≈ 6 below the horizon surface gravity. No de Sitter temperature/surface-gravity/equipartition/entanglement construction that sets a0 = cH survives.
- The only horizon numbers inside the band are 0.461 (thermal scale), 0.482 (Verlinde on the de Sitter horizon), 0.5 (Tangherlini at R✳) and 0.583 (Verlinde's published H₀ form). They are 8.5 %, 3.5 %, 0 % and 16.6 % from ½ and **mutually indistinguishable at current errors**.
- The nearest genuine *derivation* to the law's ½ is Verlinde's 1/6 on the de Sitter horizon: κ = √(8π/3)/6 = 0.482400836, 3.52 % below ½, 1.3σ from the combined data. It is the one place where the divisor ≈ 6 the data seem to want has a structural origin instead of being fitted. Its published H₀ version is 0.58286 against ρ_DE, which is 16.6 % high but only 1.4σ.

---

## 7. The different principle the law's ½ needs

### 7.1 The exact step

The ½ is produced, exactly, by one construction (KPE1 c0.V2 / c7.V2; ELM1's premise-A row):

    a0 = (D−3)/2 · c²/R✳,     R✳ ≡ c/√(Gρ_DE),     at D = 4:

    a0 = ½ c²/R✳ = ½ c√(Gρ_DE)   ⇒   κ = ½ exactly.

Equivalently, and identically at every step (all checked):

| statement | identity |
|---|---|
| Schwarzschild/Tangherlini surface gravity at R✳ | a0 = c²/(2R✳), R✳ = c/√(Gρ) |
| Schwarzschild radius of a0 | r_s ≡ c²/(2a0) = R✳ |
| density–length closure | Gρ r_s²/c² = 1/(4κ²) = 1 |
| horizon Gauss curvature | K_Σ ≡ 1/r_s² = 4κ²Gρ/c² = Gρ/c², i.e. K_Σ = ρ_DE (G = c = 1) |
| area | AΛ = 8π²/κ² = 32π² = 315.827 |
| Λ–length | Λℓ₀² = 8π/κ² = 32π |

So **the law's ½ is exactly the statement that the vacuum's free-fall radius R✳ is c/√(Gρ_DE) and a0 is the surface gravity of the horizon at that radius.** This is the "K_Σ = ρ_Λ" / "AΛ = 32π²" / "free-fall horizon at R✳" principle the repo already names (`deepseek_push/GEOMETRIC_EQUATIONS_SYNTHESIS_2026-09-22.md` Part 1; `puzzle_32pi` §1–3). It is a *black-hole* horizon principle, not a de Sitter-horizon principle.

### 7.2 Why it is not a convention, and cannot be reached from the horizon numbers

- The two coefficients differ by an exact transcendental ratio: κ_½/κ_2π = √(3π/8) = 1.085401882, i.e. κ_½² = 1/4 versus κ_2π² = 2/(3π). No choice of units, of the normalisation of the Killing vector, or of the entropy area element changes a dimensionless ratio of two coefficients; the difference is the presence/absence of one factor π. That is content, not convention.
- κ = ½ needs N = √(3/(32π)), which is not any horizon count: the counts available are 1, ½, ¼, 1/6, 1/(2π), 4π/(3Z). No rational count can give ½ at all (B2). The only way to get ½ is a "count" that carries 1/Z, cancelling the √(8π/3) the Friedmann normalisation supplies. R✳ is exactly such a length: R✳ = ZL, so
  c²/(2R✳) = cH_Λ/(2Z) = ½ c√(Gρ_DE).
  The π of the Friedmann 8π is cancelled by the Z in R✳ = ZL, and the Tangherlini ½ is what remains. That is why the ½ is a *black-hole* coefficient at a special radius, not a horizon temperature.
- π-parity is the same statement in the repo's language. ELM1 (`closure_2026_12_01/ELM1_elimination_to_kappa/RESULT.md`) found that every data-free eliminator removes ½ and that ½ survives only under **premise A**: the a0 sector's coupling is π-even, i.e. Newton's constant. κ_½² = 1/4 is π-free; κ_2π² = 2/(3π) carries one π. My horizon census reaches the same conclusion from the other side: **the ½ requires a π-even (Newton-force-constant) coupling at a Tangherlini horizon; the thermal coefficient is the π-odd (field-equation/Friedmann) coupling.** The "different principle" the law's ½ would need is therefore premise A — a reason the a0 sector is normalised by Newton's force constant G rather than by a field-equation coupling — applied at R✳, not at L.

### 7.3 Why that horizon cannot be the de Sitter horizon (reproduces k05 S2/H1)

R✳ = c/√(Gρ_Λ) = 4.79998e26 m = 2.894405 L_dS = ZL. It lies **outside** the cosmological horizon. In Schwarzschild–de Sitter (f = 1 − 2M/r − Λr²/3, G = c = 1):

- R✳√Λ = √(8π) = 5.013257, while every SdS horizon has r√Λ ≤ √3 = 1.732051. No horizon exists there.
- The mass that would put one there is M√Λ = −18.492852: **negative**.
- A horizon at R✳ would have AΛ = 32π² = 315.827, against the cosmological bound 12π = 37.699 (8.378× too large) and the black-hole bound 4π.
- A pure Schwarzschild hole with r_s = R✳ has M = 7.519885 M_Nariai: not a solution of this universe either.

So the ½'s principle describes a horizon no spacetime with this Λ contains. The de Sitter horizon offers only the counts of §6, and none of them is ½. This is the sharpest statement I can make: **the law's ½ is a π-even Newton-coupling number at a horizon that does not exist; 0.461 is the horizon number at the horizon that does.**

### 7.4 The second-dimension discriminator

Because the shape is κ = N Z_d with Z_d² = 16π/((d−1)(d−2)), the two candidate principles separate immediately outside d = 4: P-T gives κ = Z_d/(2π) = 0.3257 at d = 5, while the Tangherlini rule (D−3)/2 gives 1.0. A d = 5 statement of either would decide between them; d = 4 alone cannot (`puzzle_32pi` §7's challenge stands).

---

## 8. Data status and what would move a line

The coefficient question and the H0 question are the same question at current precision:

- a0(κ = ½, Planck 67.4) = 9.362543e-11 m/s²; a0(κ = 2π-form, SH0ES 73.0) = 9.342567e-11 m/s²; ratio 0.997866 (0.21 %). **½ on Planck and 0.461 on SH0ES predict the same a0.**
- Separating ½ from 0.461 at 3σ needs 2.85 % on a0 (k03 P1). The corpus BTFR mass-budget floor is 9.47 % — a factor 3.3 too coarse, and a floor, not a statistics floor. Gaia DR4 gives 21 %.
- On the canonical footing P-T's 0.461 is −7.85 % from the footing's 0.5; on the alt footing it is −23.75 %. The alt footing therefore favours ½ at fixed ρ_DE and disfavours the thermal coefficient by 24 %.
- Against the measurements (table §6) P-T is at worst −2.1σ (the superseded distance-free row) and at best −0.1σ; ½ is at worst −1.2σ and at best +0.5σ. **No committed line separates them.**

What would move the row:
- **0.461 confirmed (a0 low by 7.9 % at 3σ, i.e. 2.85 % on a0):** κ = ½ FITTED → 0.461 with the P-T principle named; the ½ would need premise A at R✳, which §7.3 says is unavailable.
- **½ confirmed at 3σ:** P-T excluded; the surviving horizon-thermodynamic alternatives are Verlinde 0.482 (3.5 % away — needs 1.2 % on a0 to separate) and nothing else.
- **a0 measured at cH/6 = 9.03e-11 with 2 % errors:** Verlinde-on-H_Λ (0.482) would be the leading candidate, and its 1/6 would be the first derived κ in the record.
- **Any d ≠ 4 statement:** §7.4.

The exact line to beat: k03 P1 — σ(a0)/a0 ≤ 2.85 % for a 3σ separation of ½ from 0.461, against the 9.47 % BTFR mass-budget floor. Until a measurement beats that, κ stays FITTED and no gate row moves.

---

## 9. Proven, assumed, not done

**Proven (sympy exact, plus numerics that reproduce the committed record):**
- cH_Λ = √(8π/3)c√(Gρ_Λ); the five ledger identities D1–D5; S = A/4ℓ_P² = πc⁵/(ħGH²); T_U(cH) = T_dS.
- κ_PT² = 2/(3π); κ_½² = 1/4; κ_½/κ_2π = √(3π/8) = 1.085401882; κ_PT ≠ ½ (would need π = 8/3).
- The shape lemma: κ = N√(8π/3), and no rational N gives ½ (π = 3/(32N²)).
- The ½ ⇔ R✳ ⇔ Gρr_s²/c² = 1 ⇔ K_Σ = ρ_DE ⇔ AΛ = 32π² ⇔ Λℓ₀² = 32π chain.
- The no-go: R✳√Λ = √(8π) = 5.013 > √3; M√Λ = −18.49; AΛ(R✳) = 32π² = 315.83 > 12π = 37.70; M/M_Nariai = 7.52. Reproduces k05 S2/H1.
- The census and all pulls; the H0 degeneracy 0.21 %.

**Assumed:**
- P-T itself: a0 = k_BT_dSc/ħ. This is a scale identification, not a force derivation. Its rival (Unruh matching) gives cH and is excluded by the data; the choice between them is made by the data, not by the principle.
- ρ_DE = the vacuum energy that sets the de Sitter horizon, ρ_Λ = Λc²/(8πG). If the cold component is not exactly Λ, H_DE = √(8πGρ_DE/3) replaces H_Λ and nothing else changes.
- d = 4, and a0 ħ-free (both are the law's own premises).

**Not done:**
- No Lean file. The identities (κ² = 2/(3π), κ ≠ ½) are elementary and provable, but the Mathlib import on this machine did not finish inside the lane's time box (>300 s for a one-line probe), so nothing here is claimed as machine-certified. The sympy checks are exact and are the ones quoted.
- No derivation of the interpolating function: this lane fixes a0's normalisation only.
- No independent re-derivation of Verlinde's 1/6; the two Verlinde rows are the published coefficient mapped onto this framework's ρ_DE two ways (H_Λ and total H₀), and are labelled as such.

**Readings I did not take:** a horizon principle that produces ½ without R✳. §3 and §7.2 are the argument that none exists: ½ needs an irrational count, and the only way to supply it is a length that carries 1/Z, which is what R✳ = ZL does. If someone produces a horizon count equal to √(3/(32π)) from a principle other than R✳, this conclusion moves; I did not find one and the census says there is none among the standard counts.

---

## 10. Files

| file | contents |
|---|---|
| `kappa_horizon.py` | the whole computation: dictionary, shape lemma, P-T, ledger, census, no-go, d-covariance; exit 0 |
| `kappa_horizon.out` | the run log (19 PASS, 0 FAIL) |
| `numbers.json` | every number with units, the exact strings, the pulls, the footings |
| `REPORT.md` | this report |

Committed inputs used: `kappa_closure/README.md`, `k01_zero_mode_theorem_and_lambda_free_vacuum.py/.out`, `k03_half_vs_two_pi_precision.py/.out`, `k05_is_32pi_special.py/.out`, `closure_2026_11_30/KPE1_kappa_premise_engine/{RESULT.md,kpe1.py}`, `closure_2026_12_01/ELM1_elimination_to_kappa/RESULT.md`, `sonnet55_push/puzzle_32pi/README.md`, `ai_slop/research/Z2_HALI_SYNTHESIS.md`, `campaign_fresh_gravity/AUDIT_GF2_kappa_claim_2026-10-09.md`. No other repo file was modified.
