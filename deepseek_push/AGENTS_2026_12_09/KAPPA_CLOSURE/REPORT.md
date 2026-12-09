# KAPPA_CLOSURE — the factor in a0 = κ c √(G ρ_DE)

**Lane** `deepseek_push/AGENTS_2026_12_09/KAPPA_CLOSURE`. **Date** 2026-12-09.
**Word: NO-GO — the channel-count / two-fluid / cold-polarization structure does not supply the
law's κ. It supplies κ = 1/(1+ε), and every perfect fluid (dust, radiation *and* Λ) has ε = 0,
hence κ = 1, which the measurement excludes at 6.1σ (canonical) / 8.4σ (alt). κ = 1/2 needs
ε = 1 exactly: an anisotropic stress of the order of the energy density. That is the exact
missing premise, and it is named in §6.**

`κ = ½` and `5.41` stay **FITTED**. Footings are never pooled. Nothing is adopted; no gate word is
changed; no Lean is written (nothing here is fully proven, so nothing is claimed as a proof).

Script: `kappa_two_channel.py` → `kappa_two_channel.out` (28/28 PASS, exit 0),
`kappa_two_channel_MUTATE.out` (`KAPPA_MUTATE=1`, κ_law = 2/5, 28/28 PASS, exit 0).
Numbers: `numbers.json` (normal), `numbers_MUTATE.json` (rename run). Every number below is either
computed there or read from a committed file whose path is given.

---

## 1. What this lane did

The brief's target is a derivation of the law's κ from a structure, with the audit's independence
test as the bar: set the law's κ to 0.4 and the derivation must fail or move. The parallel horizon
lane reports (hand-off, this task) that no horizon counting number gives 1/2: the Unruh/GH reading
gives a0 = cH_Λ/(2π), κ = √(8π/3)/(2π) = 0.4607, and 1/2 would need the pure number
a0/(cH_Λ) = 0.172747. The steer was to work the capstone's channel-count route and the two-fluid /
cold-polarization crack.

That is what §§4–5 do, with sympy algebra from the metric. The result is a closure, not a
derivation: the channel count gives κ = 1 for the framework's source and needs a relativistic
anisotropy (ε = 1) to give 1/2. §§2–3 are the clue ledger and the structural reasons behind it.

---

## 2. The identity web (exact, both footings)

All eleven rows are sympy identities (`kappa_two_channel.out` §B–C); none is a reason for another.

| id | identity | note |
|---|---|---|
| L1 | a0 = κ c √(G ρ) | the law; κ FITTED |
| L2 | Λ = 8πGρ/c² | definition of the vacuum density |
| L3 | l ≡ c/√(Gρ) | the π-free length (KFP1 D3) |
| L4 | a0 = c²/(2ξl) | ξ = c²/(2a0l) |
| L5 | κ = 1/2 ⟺ ξ = 1 | KFP1 E1 |
| L6 | Λc⁴/a0² = 8π/κ² (= 32π at ½) | KFP1 E2 |
| L7 | Gρ = a0²/(κ²c²) (= 4a0²/c² at ½) | KFP1 E3 |
| L8 | Z := cH_Λ/a0 = √(8π/3)/κ | 5.7888 at ½ |
| L9 | Ω_Λ = 32πa0²/(3H0²c²) at ½ | Friedmann tautology (GF1 R1) |
| L10 | a0(z)/a0(0) = √(ρ_DE(z)/ρ_DE(0)) | the law's epoch tracking (CFG891 L08; CFG689) |
| L11 | rival a0 ∝ H(z), normalisation k_H fitted | CFG891 L09 — TRADE |

Numbers on both footings (`numbers.json` → `footings`), never pooled:

| footing | ρ (kg/m³) | l = c/√(Gρ) (m) | a0 at κ=½ (m/s²) |
|---|---|---|---|
| canonical (ρ_DE) | 5.842471e-27 | 4.800866e26 | 9.360345e-11 |
| alt (ρ_crit) | 8.532892e-27 | 3.972553e26 | 1.131206e-10 |

Both reproduce KFP1 §7 to <2e-4 (checks A1, A2).

Two identities worth carrying because they are used below and are new to the record in this form:

* **the law is a geometric progression**: g² = g_N(a0+g) means (g_N, g, g+a0) is a GP with ratio
  ν (check B3). The ½ in ν = ½ + √(¼ + 1/y) is the root of t² − t − 1/y (check B6) — an *algebraic*
  half, not κ. Any derivation that reads the law's κ off that ½ is a naming coincidence.
* **the law is AQUAL with the "simple" μ**: μ = x/(1+x) ⟺ y = μ²/(1−μ) (check B4); the hyperbola
  form g_N = √(g² + a_L²) − a_L, a_L = a0/2, is the rest-mass reading (check B5, p61).

---

## 3. Clue ledger

**Scope, stated honestly.** The exhaustive instrument already exists: `campaign_fresh_gravity/
CFG891_kappa_D3_c_term_census` scanned 36 theory files and the register and classified **67
relations in which c meets a0**, with π-weight and ħ-weight, N_half = 0 (the five π-free ½'s all
carry the target; one π-free determinate value, CFG380's S⁴ volume, gives κ² = 2√6/3). The
register `campaign_fresh_gravity/CFG894_kappa_campaign_ledger/kappa_attempts_register.csv` now
holds **848 rows (K001–K848), 74 of them outputting exactly ½, every one voided or conditional**
(measured: `len(rows)=848`, `half=1 → 74`).

This ledger does not redo that. It (i) adds the **σ²/v² family**, which CFG891 does not cover and
which the task names, (ii) separates the **six distinct ½'s**, and (iii) re-derives **15
determinate rows** in sympy so that every κ and π-weight quoted here is machine-checked
(`kappa_two_channel.out` §O, `numbers.json` → `ledger`).

| id | relation | provenance | class | κ | π-weight of κ² |
|---|---|---|---|---|---|
| L1–L11 | §2 | FORMULAS.md; CFG894 rules §0; GF1 R1; CFG891 L08/L09 | DEF/ID/TRADE | κ free, or ½ | — |
| H1 | dS horizon surface gravity c²/L | k05 R2; FORMULAS R3 | POSIT | 2.894405 | 8/3·π |
| H2 | Hubble sphere as its own Schwarzschild radius | k05 R2; FORMULAS R2/R6 | POSIT | 1.447203 | 2/3·π |
| H3 | a0 = cH_Λ/(2π) (GH as Unruh) | k03; hand-off 2026-12-09 (17/17) | POSIT | 0.460659 | 2/3·π⁻¹ |
| H4 | Newtonian ball of vacuum at R* | k05 R2 | POSIT | 4.188790 | 16/9·π² |
| H5 | Newtonian ball, active mass \|ρ+3p\| = 2ρ | k05 R2 | POSIT | 8.377580 | 64/9·π² |
| H6 | Poisson L = c/√(4πGρ) | FORMULAS R1 | LAW | 1.772454 | π |
| H7 | Jeans L = c√(π/(Gρ)) | FORMULAS R5 | LAW | 0.282095 | ¼·π⁻¹ |
| H8 | free-fall L = c t_ff | FORMULAS R4 | LAW | 0.921318 | 8/3·π⁻¹ |
| H9 | Gauss-ball tidal 4πGρ/3 | FORMULAS R7 | LAW | 1.023327 | 1/3·π |
| H10 | per-steradian count = premise A | FORMULAS P2 | PREMISE | **0.5** | ¼·π⁰ |
| S1 | σ² = C/2, C = √(GM_b a0) | GF2 README | DERIVED | — | — |
| S2 | v_flat² = C | GF2 README | DERIVED | — | — |
| S3 | σ²/v_flat² = ½ | GF2; AUDIT_GF2 (2026-10-09) | DERIVED (halo) | **0.5** | ¼·π⁰ |
| S4 | v_flat⁴ = G M_b a0 (BTFR) | the law at ½ | ID | **0.5** | ¼·π⁰ |
| S5 | v_c² = 2σ² (textbook SIS) | AUDIT_GF2 | LAW | — | — |
| S6 | κ = 1/(1+σ²/c²) | **this lane** | DERIVED | →1 | — |
| S7 | κ = ½ ⟺ \|Π\| = ρc² (c_B=1) | **this lane** | DERIVED | **0.5** | ¼·π⁰ |
| K1 | BIMOND: Λc⁴/a0² = I_ν/(1+α) | p21/p25/p53 | CONDITION | — | — |
| K2 | exchange symmetry: I_ν = 16π/κ² (64π at ½) | p29/p53 | TRADE | κ free | — |
| K3 | turn-off y_t = 128.9 at κ=½ (k=2) | p45 | TRADE | ½ by hand | — |
| K4 | four-form κ² = 2β²/(Z+2bβ²) | k04 | TRADE | κ free | — |
| K5 | k01: needed coefficient 7.7 vs (2−K_B) ∈ [1.75,2] | k01 K6 | CLOSURE | — | — |
| K6 | k02: ⟨L_φ⟩/ρ_Λ = 0.6–2.3e-5 | k02 | CLOSURE | — | — |
| K7 | Cassini: κ < 0.11 (1σ) in the QUMOND/BIMOND class | p58 | BOUND | — | — |
| A1 | ELM1 survivors without premise A: 0.326, 0.418, 0.461, 0.564 | ELM1 RESULT | MENU | — | — |
| D1 | κ_Λ = 0.417 ± 0.095; κ_crit = 0.345 ± 0.078 | CFG493 via rules §0 | OBS | — | — |
| D2 | BTFR combined 0.450 ± 0.073 (the only allowed quote) | rules §0 | OBS | — | — |
| D3 | σ(a0)/a0 ≤ 2.8% needed to separate ½ from 0.461 | k03 | OBS | — | — |

**π-parity count (machine, check O1):** of the 15 determinate rows, **7 have odd π-weight**, and
the 6 π-free rows are exactly {L5, L9, H10, S3, S4, S7} — every one of them is an *identity at ½*,
the target written in, a Friedmann tautology, or the SIS ratio. **No π-free row produces ½ from a
source normalisation.** That is CFG891's empirical finding, reproduced.

### 3.1 The six distinct ½'s (the taxonomy the ledger turns on)

| # | the ½ | provenance | status |
|---|---|---|---|
| T1 | κ in a0 = κc√(Gρ_DE) | brief; kappa_closure/README | **FITTED — the target** |
| T2 | ν = ½ + √(¼ + 1/y) | README l.9; FORMULAS | algebraic root; κ-free (B6) |
| T3 | σ²/v_flat² = ½ | GF2 README; AUDIT_GF2 | a0-free, c-free, ρ_DE-free |
| T4 | κ_sg = ½ f′(r_h) | k05 S2; puzzle p12 | Killing normalisation; no object at r* = l |
| T5 | a = c²/(2L) | FORMULAS K2/P1 | kinematics; P1 is a premise (fails in SR, K3) |
| T6 | a_L = a0/2 | p61 | identity: the hyperbola's rest acceleration |

T1–T6 are numerically equal and logically independent. The audit's rule (`AUDIT_GF2`) is that
matching numbers across T1/T3 is a naming identification; §5 shows the only bridge that exists,
and it is κ = 1/(1+σ²/c²), i.e. the SIS ratio reaches the law only if v_flat = c.

---

## 4. Why the ledger looks like this: two structural reasons

**(4.1) The vacuum's only available charge is its energy density.** For w = −1 exactly,
T_μν = −ρ g_μν: the null energy T_ab k^a k^b and the traceless (shear) part Π_ij both vanish
identically. So ρ_DE cannot source any *null* flux, any horizon focusing equation, or any slip.
It can source only a *timelike* energy Gauss law — and every such law in d = 4 carries 4πG
(Poisson), 8πG/3 (Friedmann) or 3/(8π) (the uniform sphere). Those π's are why the ledger's
H and ρ rows carry odd powers of π (the two exceptions, H4/H5, are π² because they square a solid
angle). This is the structural reason behind CFG891's census, not a new assumption: it is the same
statement as "Λ enters only through 8πGρ/c²".

**(4.2) The required length is super-horizon.** With r* ≡ c²/(2a0) = l/(2κ):

  r*/L_dS = √(8π/3)/(2κ) = 2.8944/(2κ),  L_dS = c/H_Λ.

| κ | 0.345 | 0.417 | 0.461 | 0.5 | 1.0 |
|---|---|---|---|---|---|
| r*/L_dS | 4.19 | 3.47 | 3.14 | **2.894** | 1.447 |

r* > L_dS for every κ < √(8π/3)/2 = 1.4472 (check I1). So for every data-consistent κ the
"a0 horizon" lies **outside** the cosmological horizon: it is not a causal object of this
universe, and no local horizon process can supply it. (This is p06/p12/p19's point in κ-general
form; the numbers are in `numbers.json` → `super_horizon`.) Together with 4.1 this leaves only
three homes: a global constraint (k02: five orders short), a modified-potential vacuum (Cassini:
κ < 0.11 at 1σ, p58), or a coupling-normalisation premise.

---

## 5. The candidate: the two-channel static response, extended to a source with stress

This is the capstone's route (`opus_48_extended_research/kappa_audit_2026/CAPSTONE_kappa_nogo.md`)
and PD01's chain (`κ = 1/n`, `n` the number of static Poisson channels), worked through the
two-fluid / cold-polarization crack.

### 5.1 The two sectors (sympy, from the metric; checks D1–D3)

For ds² = −(1+2Ψ)dt² + (1−2Φ)δ_ij dx^i dx^j, to first order:

```
G^0_0 = −2∇²Φ      ⇒  ∇²Φ = 4πG ρ            (channel A: energy density)
G^k_k =  2∇²(Ψ−Φ)  ⇒  that slot = 12πG p     (the ij-trace combination)
G^i_j = (Φ−Ψ),_{ij} (i≠j)                     (the slip slot, channel B)
```

`∇²(−GM/r) = +4πGM δ` fixes the sign (D1's Newtonian control).

### 5.2 The trap (withdrawn in the same breath)

The ij-trace line reads `∇²(Ψ−Φ) = 12πG p`, i.e. ε = 3w, hence κ = 1/(1+3w): **κ = 1/2 for a
traceless source (w = 1/3) and κ = 1/4 for Λ taken in magnitude.** This reading is **wrong** and
is withdrawn here (check E1 is labelled `[declared]` accordingly):

* for a perfect fluid in hydrostatic equilibrium the ij-trace equation is not an independent
  source equation: a perfect fluid has zero anisotropic stress, the pressure term is cancelled by
  the pressure's contribution through the momentum constraint (hydrostatic equilibrium), and the
  solution has γ_PPN = 1 — Φ = Ψ — for every perfect fluid in GR, at every order;
* the exact dS static patch's Φ ≠ Ψ in isotropic coordinates is a coordinate artefact — dS is
  conformally flat and its gauge-invariant Weyl potential vanishes.

The correct gauge-invariant statement is the standard one:

```
k²(Φ − Ψ) = 8πG Π ,     Π ≡ traceless anisotropic stress,
```

so channel B is sourced by **anisotropic stress only**, and Π = 0 for **every** perfect fluid —
dust, radiation and Λ alike. (This is the capstone's "rank 1 for dust" extended: it is rank 1 for
*any* perfect fluid, including the dark energy.)

### 5.3 The formula, and how it contains PD01 and the capstone

With channel B's drive a fraction ε of channel A's, the OR composition
μ = 1 − (1−p_A)(1−p_B) — PD01's equal-channel case generalised to unequal drives, an assumption
declared here — has slope 1+ε, so

```
κ = 1/(1+ε),      ε = c_B |Π|/(ρ c²),      c_B = 2 derived (c_B = 1 tabulated).
```

* ε = 1 (two *equal* channels) is exactly PD01's count-2 case: κ = 1/2.
* ε = 0 (dust) is exactly the capstone's rank-1 obstruction: κ = 1.
* the capstone and PD01 are the two ends of one line, and the line is not a count — it is the
  *source's* stress.

`c_B = 2` comes from the same two equations: |Φ−Ψ|/|Φ| = (8πGΠ/k²)/(4πGρ/k²) = 2Π/ρ.

### 5.4 The source menu (numbers from `numbers.json` → `source_menu`)

| source | Π/(ρc²) | κ (c_B=1) | κ (c_B=2) |
|---|---|---|---|
| perfect fluid (dust, radiation, **Λ**) | 0 | **1** | **1** |
| cold medium, σ = 100 km/s | 1.11e-7 | 1 − 1.1e-7 | 1 − 2.2e-7 |
| cold medium, σ = 1 km/s | 1.11e-11 | 1 − 1.1e-11 | 1 − 2.2e-11 |
| two streams 5.41:1, Δu = 100 km/s | 1.47e-8 | 1 − 1.5e-8 | 1 − 2.9e-8 |
| two streams 5.41:1, Δu = 300 km/s | 1.32e-7 | 1 − 1.3e-7 | 1 − 2.6e-7 |
| null fluid (maximal anisotropy) | 2/3 | 3/5 = 0.600 | 3/7 = 0.4286 |
| DEC-saturating mixed stress | 4/3 | 3/7 = 0.4286 | 3/11 = 0.2727 |

The framework's cold-to-baryon ratio 5.41 enters as ρ₁ρ₂/(ρ₁+ρ₂)² = 5.41/6.41² = 0.1317.

### 5.5 The two-fluid crack: real, and seven orders short

Two cold streams have a genuine anisotropic stress, the ram pressure
Π = [ρ₁ρ₂/(ρ₁+ρ₂)²] Δu². It *does* engage channel B — so the crack is not structurally empty —
but

* Δu ≈ 100 km/s gives ε = 1.5e-8, κ = 1 − 1.5e-8 (c_B=1) / 1 − 2.9e-8 (c_B=2);
* κ = 1/2 requires ε = 1, i.e. **Δu = 2.76 c** (c_B=1) or **1.95 c** (c_B=2).

A superluminal relative flow is not available. The crack is closed by magnitude, not by structure.

### 5.6 The cold-polarization crack: same answer

A single cold medium with 1-D dispersion σ has Π = ρσ², so ε = c_Bσ²/c²:

* σ = 100 km/s → ε = 1.1e-7 (c_B=1), κ = 1 − 1.1e-7;
* κ = 1/2 requires **σ = c/√2 = 0.707 c** (c_B=1) or **c/2** (c_B=2) — a relativistic medium,
  not a cold one.

This is also the exact size of the σ²/v² bridge: writing the law as κ = 1/(1+σ²/c²) shows that the
SIS ratio σ²/v_flat² = ½ becomes the law's κ **only if v_flat = c**. For σ = 100 km/s (the SIS's
v_flat = 200 km/s), σ²/c² = 1.1e-13 and κ = 1 − 1.1e-13. GF2's number cannot make the crossing
(AUDIT_GF2, reproduced as M1–M3).

### 5.7 Best case, and the look-elsewhere warning

The most anisotropic DEC-respecting source available is a null fluid, Π = (2/3)ρc², giving
κ = 3/5 = 0.600 (c_B=1) or 3/7 = 0.4286 (c_B=2). The DEC bound Π ≤ (4/3)ρc² gives κ ≥ 3/11 = 0.273.

**3/7 = 0.4286 sits 0.12σ from the canonical measurement (0.417 ± 0.095) and 1.07σ from the alt
(0.345 ± 0.078).** That is a coincidence, not a result, and the ledger says why: the same physical
statement (DEC saturation) gives 3/7 at c_B = 1 and 3/11 at c_B = 2 — the O(1) convention moves the
"prediction" by 0.16, more than the data's error. A route whose free convention dominates its
output is a MENU under `KAPPA_CAMPAIGN_RULES.md` §4, never a hit. Recorded so that nobody quotes
3/7.

### 5.8 The boundary-term structure: a pure-tension wall (TRADE)

The third structure the brief names is a boundary term. The record's sharpest statement is the
Israel junction for a pure-tension wall in de Sitter: its proper acceleration is a_wall = 2πGσ for
*every* H (`puzzle_32pi` §12 H1, which corrects §9), and its radius obeys
1/R² = H² + (a_wall/c)². Taking the wall's surface density from the vacuum's own column,
σ = ρ_DE L, gives (check Q1)

```
a_wall = 2πGρL   ⇒   κ = a_wall/(c√(Gρ)) = 2π L/l .
```

So the boundary route reproduces Milgrom's 2π naturally but has one free scale: κ = 1/2 requires
**L = l/(4π) = 0.0796 l = c/(4π√(Gρ))**, a π-carrying thickness with no independent origin, and
κ = 0.4 would require 0.0637 l. The wall itself sits at R/L_dS = √((8π/3)/(8π/3+κ²)) = 0.9854,
i.e. just inside the cosmological horizon, with acceleration a0 exactly — a genuinely attractive
feature (p12 H1: a0 = H/Z is reachable) that does not survive as a derivation: one free scale,
hence a TRADE.

### 5.9 The five structure families, scored

| family (brief's list) | candidate actually built here | result |
|---|---|---|
| principle | channel count / OR composition with the source's stress | **no-go**: κ = 1/(1+ε); ε = 1 needed; perfect fluids give κ = 1 |
| boundary term | pure-tension vacuum wall, a = 2πGσ = 2πGρL | **TRADE**: one free scale; κ = 2πL/l; κ=½ needs L = l/(4π) |
| global constraint | vacuum-energy sequestering average (k02, cited) | 5 orders short (⟨L_φ⟩/ρ_Λ = 0.6–2.3e-5) |
| topology | four-form flux / Gauss–Bonnet (k04, p08, cited) | fixes Λ only; the ratio Z_q/β² stays free |
| new field | null fluid / maximally anisotropic stress Π = 2ρc²/3 | κ = 3/5 (c_B=1) or 3/7 (c_B=2) — MENU, not ½ |

None of the five closes. The principle and the new field are the two that come closest (they can
reach 1/2 in principle, with ε = 1); the boundary term, the global constraint and the topology all
leave exactly one free ratio.

### 5.10 Verdict on the candidate

κ = 1/(1+ε) is determinate and parameter-free once the source's stress is fixed. For the
framework's source (a perfect fluid at every level: dust, radiation, Λ) it gives **κ = 1**, which
is excluded:

| κ | pull, canonical (0.417 ± 0.095) | pull, alt (0.345 ± 0.078) |
|---|---|---|
| 1 (perfect fluid / channel count) | **+6.14σ** | **+8.40σ** |
| 3/5 (null fluid, c_B=1) | +1.93σ | +3.27σ |
| 3/7 (null fluid, c_B=2) | +0.12σ | +1.07σ |
| 3/11 (DEC-saturating, c_B=2) | −1.52σ | −0.75σ |
| 0.5 (the law) | +0.87σ | +1.99σ |
| 0.461 | +0.46σ | +1.48σ |

So the channel-count route is not merely underivable: **it predicts 1 and is falsified at 6–8σ**
by the κ measurement. Independently of the a0 normalisation, κ = 1 changes the interpolation's
slope to n = 1, and the corpus's SPARC slope comparison (PD10 C2: s₂/s = 1.0000 ± 0.0033, with
even the much closer 2π form's 0.922 at 24σ) puts n = 1 some 300σ out. That is the answer to the
steer: the factor 2 is not a channel count, and the two-fluid / cold-polarization crack cannot
supply it.

---

## 6. The exact missing link

Three equivalent forms; the third is the one this lane establishes.

**(a) Structural (the record's standing form).** A π-free, G-normalised coupling of ρ_DE into the
a0 sector: ξ = 1, i.e. premise A (`kappa_closure/README.md`; `KAPPA_CLOSURE_2026-11-03.md`;
ELM1's binary π-parity premise; `puzzle_32pi` §59, the one-pi-obstruction Lean: "a Gauss
balance with a π-free source"). Equivalently:
a principle that makes c√(Gρ) itself the natural unit. Every field equation sourced by ρ supplies
4πG or 8πG/3, so κ² ∈ ℚ·π^odd and exact 1/4 is impossible (§3, check O1).

**(b) Dynamical (the only structure in the record that computes a coefficient).** In BIMOND's
exchange-symmetric vacuum the coefficient is not free: Λc⁴/a0² = I_ν/(1+α) with
I_ν = ∫₀^∞ 2y(ν−1)dy, and κ = 4√(π/I_ν) (p25/p29/p53). κ = 1/2 needs **I_ν = 16π/κ² = 64π =
201.06**, which for the exact law diverges linearly (slope a0/2) and needs a strong-field turn-off
at y_t ≈ 258 (p45's shape formula, doubled for the exchange case). Nothing fixes y_t; the class is
Cassini-excluded at κ = 1/2 (p58); TNOs disfavour the required turn-off (p56). Missing: **a UV
completion of the MOND kernel that makes ∫2y(ν−1)dy converge to exactly 64π without a free scale.**

**(c) Channel form (this lane).** **ε ≡ c_B|Π|/(ρc²) = 1**: an anisotropic stress of the order of
the energy density in the sector that normalises a0 — i.e. a *relativistic* anisotropy
(|Π| = ρc²/2 at c_B = 2), not a cold one. (With the other common normalisation ε′ ≡ Π/(ρc²) the
same target reads ε′ = 1/2.) The framework has none: its cold component is cold
(Π = 0 exactly as a perfect fluid), and every two-fluid / dispersion version is (v/c)²-suppressed
(ε ≲ 2e-7). A background anisotropy of that magnitude is also excluded by FRW isotropy by
construction.

(a), (b) and (c) are the same gap in three languages: a0's normalisation needs a *source* whose
coupling to the vacuum is not Einstein's 8πG and whose stress is not that of a perfect fluid. The
record's name for (a) is premise A; this lane's computation shows that within the channel-count
programme (c) is what premise A looks like — and that no cold structure supplies it.

**What is NOT the missing link:** a channel count. PD01's "the metric presents two Poisson
operators" is true of the carrier and irrelevant to the slope: the slope is 1+ε, and the source
fixes ε. The capstone's rank-1 obstruction is the ε = 0 case; this lane shows ε = 0 for Λ too.

---

## 7. The independence test (κ_law = 0.4)

Run: `KAPPA_MUTATE=1 python3 kappa_two_channel.py` → `kappa_two_channel_MUTATE.out`,
`numbers_MUTATE.json` (28/28 PASS, exit 0).

**7.1 The channel-count prediction does not move — and that is the point.** κ_pred = 1/(1+ε) has
no κ_law in it. With κ_law = 0.4 the prediction stays 1, fails the law by 150%, and is **killed**.
The route is therefore not a rename: it is a genuine (false) prediction.

**7.2 The route's prediction does not move; its inverse does.** Two statements, kept separate:

* *as a prediction* (7.1): it does not track κ_law, so it kills 0.4 rather than accepting it.
* *inverted to ask what source would match a given κ_law*: ε = 1/κ_law − 1, so

| κ_law | ε required | within the DEC-allowed range? |
|---|---|---|
| 0.5 | 1.000 | yes, at both c_B = 1 (max 4/3) and c_B = 2 (max 8/3) |
| 0.4 | **1.500** | **no at c_B = 1** (1.5 > 4/3); yes at c_B = 2 |

So at c_B = 1 the route rejects 0.4 outright; at c_B = 2 it merely needs a more anisotropic source.
Because ε is not independently fixed by anything in the framework (S6), the inverted reading is a
MENU — which is the honest classification of the whole route: **CONDITION/MENU, not an EXACT
CANDIDATE.** The no-go of §5.5–5.6 stands regardless: for the actual source ε ≲ 2e-7.

**7.3 The trade routes all move (they are fits, not derivations):**

| quantity | at κ_law = 1/2 | at κ_law = 0.4 | moves? |
|---|---|---|---|
| l_law/l = c²/(2a0l) = 1/(2κ) | 1.000 | 1.250 | yes → the length is fitted |
| four-form Z_q/β² = 2/κ² − 2b | 8 − 2b | 12.5 − 2b | yes (k04's 7.96 is b = 0.02) |
| BIMOND exchange I_ν = 16π/κ² | 64π = 201.06 | 100π = 314.16 | yes → the kernel is fitted |
| y_t from p45's shape | ≈128.9 | ≈200 | yes |
| wall thickness L/l = κ/(2π) | 0.0796 | 0.0637 | yes |
| GF2's σ²/v_flat² | 0.500 | 0.500 | **no** → not the law's κ |

The last row is AUDIT_GF2's test reproduced (M3): GF2's ½ contains no a0, so it cannot move.

**7.4 Why this test, and not the data.** 0.4 sits 0.18σ from the canonical measurement
(0.417 ± 0.095) and 0.71σ from the alt. Separating ½ from 0.4 at 3σ needs σ(a0)/a0 ≤ 6.7%
(`numbers.json` → `separability`), below the record's 9.3–9.5% shared floor. **The data cannot
distinguish κ_law = 0.4 from 0.5 today**, so the rename test is the only available discriminator —
which is exactly why the audit made it the bar.

---

## 8. The horizon number from the hand-off

Checked in sympy/numerically (`numbers.json` → `horizon`):

* κ(GH-as-Unruh) = √(8π/3)/(2π) = **0.460659**, matching the horizon lane's 0.461 and k03.
* a0/(cH_Λ) at κ = ½ is κ/√(8π/3) = **1/√(32π/3) = 0.172747075**, i.e. √(3/(32π)).
* **The hand-off's "1/(2Z)" is half the right value.** Z ≡ cH_Λ/a0 = √(32π/3) = 5.788810 =
  2√(8π/3), so 1/(2Z) = 0.086374, while the quoted 0.172747 = 1/Z = κ/Z₀ with Z₀ = √(8π/3) =
  2.894405. The identity is **N = κ/Z₀ = 1/Z**, not 1/(2Z). This is the same factor-2 slip the
  lane is about, one level up; it is flagged so the horizon lane's 17/17 does not carry it.

This is consistent with the steer's conclusion: no horizon counting number gives ½. Add this
lane's result and the two count routes (horizon counts, channel counts) are both closed, which is
why §6(a)'s coupling premise is the only structure left.

---

## 9. Verdict against named lines, and what would move them

**Gate row.** κ is not one of the 17 gate rows (G0b…G16); it is a *theory* row — "κ = ½ FITTED"
(`KAPPA_CAMPAIGN_RULES.md` §0; `KAPPA_CLOSURE_2026-11-03.md` §1). This lane does not move it: **κ
stays FITTED**, now with a stronger negative — the channel-count route that was PD01's candidate
predicts κ = 1 and is excluded at 6.1σ/8.4σ, and the capstone's dust obstruction extends to the
dark energy itself.

**The line any future derivation must beat.** Data: κ_Λ = 0.417 ± 0.095 and κ_crit = 0.345 ± 0.078
(CFG493), with the BTFR quote 0.450 ± 0.073. Separating ½ from 0.461 needs σ(a0)/a0 ≤ 2.6–2.8%
(k03; reproduced as P1); separating ½ from 3/7 needs 4.8%; from 0.4 needs 6.7%. The shared floor
is 9.3–9.5%, so **no coefficient question is decidable by data today**; a derivation must be
judged by I4 (the rename test) and by S1–S8, not by a landing in the window.

**Second prediction (S4), and it is a definite number.** κ = 1/(1+ε) fixes the normalisation
absolutely: a perfect-fluid source gives κ = 1, i.e. a0 = c√(Gρ_DE) = **1.8721e-10 m/s²**
canonical and **2.2624e-10 m/s²** alt, with no free parameter and no dependence on the law's κ.
That is falsifiable, and it is falsified: the two footings' measurements imply a0 = 7.807e-11 and
7.805e-11 m/s², a factor 2.4 below the prediction (6.1σ and 8.4σ in κ). The mechanism therefore
makes a second, independent prediction and fails it — the strongest form of the negative, and the
reason κ stays FITTED rather than moving to a derived value.

---

## 10. Proven vs assumed

**Proven here (sympy, exact, 28/28):** the identity web of §2; the two static Poisson sectors and
their source slots (D1–D3); the Newtonian sign control; the SIS chain σ² = C/2, σ²/v² = ½
(M1–M2); the arithmetic of §8; the ledger's π-weights and the seven odd-weight rows (O1).

**Assumed / cited, not re-proven:** PD01's OR composition and κ = 1/μ′(0) (cited, not re-derived);
the standard slip equation k²(Φ−Ψ) = 8πGΠ and γ_PPN = 1 for perfect fluids (standard GR, cited);
CFG493's measurement; k03's precision requirement; p45's turn-off shape formula; p58's Cassini
bound; p56's TNO result; BIMOND's vacuum coefficient (p25/p29/p53); k04's four-form relation.

**Not claimed:** that κ is underivable in principle; that a relativistic anisotropy is impossible
in some future theory; that 3/7 or 3/11 is a prediction. The result is a closure of the
channel-count and two-fluid routes with one exact missing premise, and a demonstration that the
factor is not a count.

---

## 11. Files

* `kappa_two_channel.py` — the lane (sections A–Q; `KAPPA_MUTATE=1` for the rename test).
* `kappa_two_channel.out` — 28/28 PASS, exit 0.
* `kappa_two_channel_MUTATE.out` — κ_law = 2/5, 28/28 PASS, exit 0.
* `numbers.json`, `numbers_MUTATE.json` — every number with its section.
* `REPORT.md` — this file.
