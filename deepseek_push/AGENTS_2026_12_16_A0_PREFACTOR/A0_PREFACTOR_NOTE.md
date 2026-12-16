# A0_PREFACTOR — the ½ of a₀ = ½ c √(G ρ_Λ): the three avenues, μ(x), and a covariant completion

Lane `deepseek_push/AGENTS_2026_12_16_A0_PREFACTOR`. Charter `3a1eed472d` committed alone before
any script or number; checks `a0_prefactor_checks.py` (39/39 PASS, `.out`, `numbers.json`);
SPARC scan `sparc_mu_scan.py` (`.out`, `.json`). Information only; adopts nothing; changes no gate
word; κ = 1/2, 5.41 and L* FITTED; footings never pooled.
Constants: c = 299792458, G = 6.67430e-11, H0 = 67400 (m/s)/Mpc, Ω_Λ = 0.6847 (canonical) / 1.0
(alt), Mpc = 3.0856775814913673e22. The record's canonical a₀ = 9.360324825e-11, alt 1.131203541e-10.
(The brief's "0.97e-10" is 1.0363 × the canonical value — a rounding.)

## 0 · Answer first

- **The ½ is not derived by any of the three avenues.** Avenue A (Misner–Sharp / unified first law)
  produces κ_sg/2 = 2.8944 a₀, the vacuum ball at R* = 8.3776 a₀, and κ_sg = 5.7888 a₀ — never a₀.
  Avenue B (action) cannot fix it: a₀ is a parameter of the scalar sector and Λ a constant; the only
  dimensionless invariant is a₀²/(Λ c⁴) = 1/(32π), and κ = ½ needs D = 64π out of O(1) inputs.
  Avenue C (Unruh/Verlinde/elasticity) gives the closest coefficient-free numbers: the de Sitter
  thermal scale **κ = √(8π/3)/(2π) = 0.460659** (−7.87 % from ½; Milgrom's 2π) and Verlinde's 1/6
  **0.482401** (−3.52 %); Unruh matching gives 2.8944 (+479 %); the transcendental ratio
  κ_½/κ_2π = √(3π/8) = 1.0854019.
- **What the ½ exactly is** (the record's identification): a₀ = c²/(2R*), R* = c/√(G ρ_Λ) =
  √(8π/3)·L_dS = 2.894405 L_dS — the Schwarzschild/Tangherlini surface-gravity coefficient (D−3)/2 at
  D = 4 evaluated at a radius 2.894 × **outside** the de Sitter horizon. No horizon of any
  Schwarzschild–de Sitter spacetime with this Λ lies there: R*√Λ = √(8π) = 5.0133 > √3, the mass
  that would put one there is negative (M√Λ = −18.4929), and its area would be AΛ = 32π² = 315.83
  against the de Sitter horizon's 12π = 37.70. It is a postulate (record: EQN1, "One Postulate…",
  DOI 10.5281/zenodo.24900125); Lean: `KAPPA_LOGIC_2026_10_20.half_not_derivable`.
- **μ(x)**: for the locked a₀ the rms of every family on the committed SPARC RAR export is tied
  (0.1964–0.1979 dex, spread ≤ 0.0015); the discriminator is the mean bias: with a₀ = 0.97e-10 the
  standard μ(x) = x/√(1+x²) is the centred one (mean −0.0014 dex), the record's μ_Q(x) = x/(1+x)
  sits at −0.070. Inside the record's own SPARC grader (per-galaxy Υ, 175 galaxies) the graded PASS
  is μ_Q at the canonical a₀ (rms 0.054087/0.053718 algebraic; 0.056047/0.055826 exact field).
  Recommendation: **μ_std** to pair with 0.97e-10 on the raw RAR and Cassini (fastest Newtonian
  fall-off, 1−μ ~ a₀²/(2g²)); **μ_Q** if the record's law and grader are kept.
- **Relativistic viability**: one metric, Einstein–Hilbert tensor sector (c_T = c to 6e-32), the
  scalar/aether carries no tensor mode (mass ≤ 5.8e-46), slip ≤ 5.9e-15, PPN γ = β = 1 to 1e-12,
  Cassini margin ≥ 4.8e7 — the record's v3s action; clusters/CMB are its known failures (not this
  brief).

## 1 · The dictionary (all sympy-exact)

Sympy: S1–S6 PASS (a0_prefactor_checks.out). With Λ = 8πGρ_Λ/c²:

| quantity | exact | canonical value |
|---|---|---|
| H_Λ | c√(Λ/3) = √(8πGρ/3) | 1.807422e-18 s⁻¹ |
| L_dS | c/H_Λ = √(3/Λ) | 1.658675e26 m |
| κ_sg | c²/L_dS = cH_Λ = √(8π/3) c√(Gρ) | 5.418514e-10 m/s² |
| ρ_Λ | Λc²/(8πG) | 5.842446e-27 kg/m³ |
| **a₀** | ½ c√(Gρ) = c²√(Λ/(32π)) = κ_sg √(3/(32π)) | **9.360324825e-11 m/s²** |
| a₀/κ_sg | √(3/(32π)) = 1/√(32π/3), √(32π/3) = 5.788810 | 0.172747 |
| a₀/κ_sg, alt footing | same (the ratio is Λ-free) | 0.172747 |

On the alt footing: H_Λ = 2.184285e-18, κ_sg = 6.548322e-10, ρ_Λ = 8.532855e-27, a₀ = 1.131203541e-10
(N1 both reproduce the record footings to 1e-12 relative).

The critics' two statements are both correct and both are **about κ_sg, not a₀**: R_dS = √(3/Λ) =
√(3/(8π))·c/√(Gρ) = 0.34549·c/√(Gρ) ≠ c/√(Gρ) = R* = 2.894405·L_dS; and κ_dS = c²/R_dS = cH_Λ, no ½.
The chain ρ → r = c/√(Gρ) → c²/(2r) is exactly c²/(2R*) = ½ c√(Gρ) — see §5 for what R* is.

## 2 · Avenue A — Misner–Sharp mass and the unified first law

Exact steps (checks A1–A5 PASS; H² = 8πGρ/3):

1. Static de Sitter patch: f(r) = 1 − H_Λ²r²/c².
2. Misner–Sharp mass: m_MS(r) = (c²r/2G)(1 − f) = H_Λ²r³/(2G) = (4π/3) ρ r³.
3. At the horizon r = L_dS: m(L) = c³/(2GH_Λ) = c²L/(2G) = 1.1167e53 kg.
4. First-law energy: T_dS = ħc/(2πk_BL), S = k_BπL²c³/(ħG); T_dS S = c⁴L/(2G) = m(L)c² (A5 PASS)
   — the first law is satisfied by the same two scales (it reproduces the Friedmann equation; it
   carries no new dimensional data).
5. Every acceleration the construction offers (numbers, canonical; ×a₀):

| candidate | exact | value | × a₀ |
|---|---|---|---|
| G m(L)/L² = c²/(2L) = κ_sg/2 | √(8π/3)·a₀ | 2.709257e-10 | **2.8944** |
| vacuum ball at R*: (4π/3)GρR* = (4π/3)c√(Gρ) | (8π/3)·a₀ | 7.841687e-10 | **8.3776** |
| κ_sg (surface gravity) | √(32π/3)·a₀ | 5.418514e-10 | **5.7888** |
| thermal acceleration k_BT_dS c/ħ | (κ_sg/2π) | 8.6238e-11 | 0.9213 |
| a₀ | — | 9.3603e-11 | 1 |

**Verdict (A): NO-DERIVATION.** None equals a₀. Why structurally: every formula built from the
horizon's data returns c√(Gρ) times a rational/π-geometry number (½, 1, 4π/3, 8π/3, √(8π/3), …);
a₀ = ½·c√(Gρ) is the definition; relative to the horizon's own surface gravity a₀ = κ_sg·√(3/(32π)),
and √(3/(32π)) = √3/(4√(2π)) is irrational in π — no horizon count produces it. The nearest
Avenue-A object (Gm(L)/L²) is precisely the Schwarzschild ½ applied to the dS horizon, and it is Z
a₀ = 2.894 a₀ too big.

## 3 · Avenue B — the covariant action

Sympy: B1–B5 PASS.

- **Dimension count.** For the constants (G, c, a₀, Λ) the (L,M,T) matrix has rank 3 and a
  one-dimensional nullspace: the **only dimensionless invariant is Π = a₀²/(Λ c⁴)**. On the
  a₀ = ½c√(Gρ) footing Π = 1/(32π) = 0.009948. So the whole content of "Λ = 32π a₀²/c⁴" is a pure
  number (1/32π) that no dimensional or symmetry argument supplies.
- **Master formula** (record KAPPA_ACTION, reproduced): write the vacuum energy in a₀ units,
  ε_vac = D a₀²/(16πG) ⇒ κ² = 16π/D; **κ = ½ ⇔ D = 64π = 201.0619**. 64π = 16π × 4: the 4 is the
  4-D vacuum trace T^μ_μ = −ρ + 3p = −4ρ; the 16π is Einstein's normalisation. A derivation must
  produce D = 64π out of O(1) inputs.
- **The action (record v3s, the scalar sector; closure_2026_11_05/CLOSURE.md §1):**
  S = (c³/16πG)∫√−g [R − 2J(Y) + 2K(Q)] − (γ_L/2)∫√−g[max(D·P,0)]² + S_m[g,matter],
  J(Y) = Λ − 2a_geo²[u − ln(1+u)], u = √Y/a_geo, a_geo = a₀/c²; K(Q) = μ_K²(Q−1)².
  a₀ enters only through a_geo; Λ is a separate additive constant. A field redefinition cannot
  trade one for the other: a₀ is dimensionful and belongs to the symmetry-breaking scalar sector.
  The shift symmetry τ→τ+c leaves J→J+C and removes the scalar's value from the equations (the
  record's k01 zero-mode theorem): no equation of this action relates a₀ to Λ. A potential W(J)
  that breaks the shift can pin J(0), but the coefficient it delivers is D = (2−K_B)j₀ −
  (2−K_B)²/(2λ) — a chosen number (j₀), not 64π.
- **Deep-MOND scaling.** The deep limit ∇·(|∇Φ|∇Φ) = 4πGρ is invariant under Φ→λΦ, ρ→λ²ρ; that
  symmetry does not act on a₀ or Λ at all (a₀ drops out of the limit) — it cannot fix their ratio.
- **Verdict (B): NO-DERIVATION** (a no-go: the class has a₀ and Λ as independent parameters; the
  only coefficient-free horizon structure the record found is the Gibbons–Hawking one, κ =
  0.46066, §4).

## 4 · Avenue C — Unruh, Verlinde, vacuum elasticity

Sympy C1–C5 PASS; numbers as κ (the coefficient in a₀ = κ c√(Gρ)); "dev" is from ½:

| principle | κ exact | κ | dev | note |
|---|---|---|---|---|
| **de Sitter thermal scale** T_dS = ħH/(2πk_B), a_T = k_BT c/ħ = c²/(2πL) | √(8π/3)/(2π) | **0.460659** | **−7.87 %** | κ² = 2/(3π); "Milgrom's 2π" |
| **Verlinde 1/6 on H_Λ** | √(8π/3)/6 | **0.482401** | −3.52 % | his volume-law |
| Verlinde's published cH₀/6 mapped to ρ_DE | √(8π/3)/(6√Ω_Λ) | 0.582986 | +16.6 % | H₀ vs H_Λ |
| Bekenstein quarter equipartition | √(8π/3)/4 | 0.723601 | +44.7 % | |
| Unruh matching T_U(a₀)=T_dS | √(8π/3) | 2.894405 | +479 % | 2π cancels: gives κ_sg |
| Tangherlini at R* (D−3)/2 = ½ | 1/(2Z')·Z | 0.500000 | 0 | needs R*, §5 |

- **Unruh:** T_U(a) = ħa/(2πck_B) set equal to T_dS gives a = c²/L = κ_sg exactly (the 2π cancels).
  No route through the Unruh temperature alone gives a number below κ_sg.
- **Thermal scale:** a_T ≡ k_BT_dS c/ħ = κ_sg/(2π) is the only coefficient-free acceleration the
  horizon temperature defines; it is κ = 0.460659, 8.5 % (in κ) below ½. ½ from it needs the
  factor √(3π/8) = 1.0854019 (C4), a transcendental ratio.
- **Vacuum elasticity:** the Λ-vacuum has moduli ρc² and p = −ρc²: the only accelerations an
  elastic/ longitudinal-wave argument returns are c²/L and c²/(2L), i.e. κ = Z (2.894) or Z/2
  (1.447) — the rows above. No elastic constant produces √(3/(32π)).
- **Verdict (C): NO-DERIVATION TO ½.** The only coefficient-free values are 0.460659 (thermal) and
  0.482401 (Verlinde 1/6); neither is ½.

## 5 · What the ½ is — the exact identification and its no-go

Checks D1–D9 PASS. With R* ≡ c/√(Gρ_Λ) = √(8π/3)L_dS = 2.894405·L_dS:

| statement | identity |
|---|---|
| a₀ = c²/(2R*) | = ½ c√(Gρ) |
| r_s ≡ c²/(2a₀) = R* | Gρr_s²/c² = 1 |
| K_Σ ≡ 1/r_s² = Gρ/c² | (horizon Gauss curvature) |
| Λℓ₀² = 32π | ℓ₀ = c²/a₀ the free-fall length of a₀ |
| AΛ at r_s = 4πr_s²Λ = 32π² = 315.83 | de Sitter horizon: 12π = 37.70 |

No-go (D7–D9): a Schwarzschild–de Sitter horizon satisfies x³/3 − x + 2M√Λ = 0 with x = r√Λ; for
any M ≥ 0, x ≤ √3 = 1.7321. R* has x = √(8π) = 5.0133 > √3: no horizon exists there; the mass
that would place one there is M√Λ = (x − x³/3)/2 = −18.4929 < 0. So the ½'s principle
(a₀ = (D−3)/2·c²/R* at D = 4) describes a horizon no spacetime with this Λ contains; it is a
black-hole surface-gravity coefficient at a special radius, a postulate — not a horizon
temperature. (Record: KAPPA_HORIZON §7; EQN1 postulate; Lean `half_not_derivable`.)

## 6 · Ranking of the avenues (most → least defensible as a derivation of the ½)

1. **C — de Sitter thermal scale, κ = 0.460659** (exact, coefficient-free, uses only T_dS; 7.9 %
   below ½; the 2π is geometric — Euclidean smoothness fixes β = 2πL/c). The record's P-T
   principle: a₀ = k_BT_dS c/ħ. *A scale identification, not a force law.*
2. **C — Verlinde 1/6 on H_Λ, κ = 0.482401** (exact inside emergent gravity's volume-law; 3.5 %
   below ½; more assumptions: volume-law, screen entropy).
3. **B — the action**: a no-go, not a wrong number — proves a₀ and Λ are independent parameters
   of the class; a chosen constant can deliver any κ (D = 64π is one choice).
4. **A — Misner–Sharp/first law**: reproduces GR bookkeeping; its best candidate is κ_sg/2 =
   2.894 a₀ (the Schwarzschild ½ at the dS horizon, Z too big); no number of its own.
5. **The R* Tangherlini principle** (exact ½) — least defensible as *horizon* physics because no
   such horizon exists in this spacetime (§5).

## 7 · The interpolating function μ(x) for the locked a₀

### 7.1 Identities (sympy Q1–Q7 PASS)

- **The record's law L_Q**: μ_Q(x) = x/(1+x) ⇔ ν(y) = ½ + √(¼ + 1/y) — exact dual pair
  (y = xμ(x), ν = x/y). Deep: ν ~ y^(−1/2); Newton: ν − 1 ~ 1/y. μ_Q(1) = ½, ν(1) = (1+√5)/2.
- **The μ_n family** μ_n(x) = 1 − (1+x/n)^(−n): n = 1 is μ_Q; μ_n(1) = 0.5 (n=1), 0.5556 (2),
  0.5781 (3), 0.5904 (4); deep slope 1 for all n.
- **Standard** μ_std(x) = x/√(1+x²): 1−μ_std ~ 1/(2x²) (faster than μ_Q's 1−μ ~ 1/x).

### 7.2 The scan (committed SPARC RAR export: 3389 points, x = gbar/a₀_can, y = gobs/a₀_can, Υ = 0.70)

r = log10(y_obs/y_pred), y_pred = y_b·(a₀/a₀_can) with y_b μ(y_b) = x·(a₀_can/a₀).

| family | rms at a₀_can | mean at a₀_can | rms at 0.97e-10 | mean at 0.97e-10 | best-fit a₀ |
|---|---|---|---|---|---|
| μ₁ = x/(1+x) (record) | 0.19641 | **−0.06490** | 0.19638 | −0.07005 | 8.7275e-11 |
| μ₂ = 1−(1+x/2)^−2 | **0.19638** | −0.04129 | 0.19642 | −0.04660 | 9.8402e-11 |
| μ₃ | 0.19651 | −0.03306 | 0.19657 | −0.03842 | 1.0089e-10 |
| μ₄ | 0.19661 | −0.02890 | 0.19668 | −0.03428 | 1.0191e-10 |
| μ_∞ = 1−e^−x | 0.19711 | −0.01630 | 0.19719 | −0.02175 | 1.0242e-10 |
| **standard** x/√(1+x²) | 0.19790 | **+0.00399** | 0.19789 | **−0.00141** | 9.1292e-11 |

(At 1.20e-10 the means are −0.101 (μ₁) … −0.034 (μ_std): every family is biased low in a₀.)

**Reading.** (i) The rms is the RAR's intrinsic scatter: all six are tied to ≤0.0015 dex — the
scatter does not select a family. (ii) The mean bias does: at the locked a₀ the standard μ is the
centred one and the record's μ_Q overpredicts by 0.065 dex in this fixed-Υ export; the family's
best-fit a₀ rises with n (0.87 → 1.02e-10). (iii) In the record's own grader (per-galaxy Υ,
175 SPARC galaxies, QX8 exact field) the graded PASS is μ_Q at the canonical a₀: rms 0.054087 /
0.053718 (algebraic), 0.056047 / 0.055826 (exact field), line 0.0660 (G10a, PASS). The literature
value 1.20e-10 is the per-galaxy-Υ fit value for the standard μ; this fixed-Υ export does not
reproduce it.

### 7.3 Recommendation

- **If a₀ is locked at 0.97e-10 and a μ is to be chosen (the brief's question): use the standard
  μ(x) = x/√(1+x²).** With it the fixed-Υ RAR is unbiased (mean −0.0014 dex at 0.97e-10, +0.004
  at the canonical a₀) and its Newtonian correction is the fastest (1−μ ~ a₀²/(2g²)) → the safest
  for Cassini / Solar-System ephemeris. Its rms equals μ_Q's within 0.0015 dex.
- **If the record's law is kept**: μ_Q(x) = x/(1+x) (ν = ½+√(¼+1/y)) — the only family the record
  graded on SPARC at the canonical a₀ (G10a PASS) and the one the v3s action's static limit
  yields; accept its −0.065 dex mean offset on the fixed-Υ export (its best-fit a₀ is 8.73e-11).
- **Solar System / Cassini** (the record's numbers for the v3s action): PPN γ = β = 1 to 1e-12
  (V3W W1), Cassini margin ≥ 4.8e7 (C6P 8c5703da06), slip ≤ 5.9e-15: μ_Q passes; μ_std passes a
  fortiori on the asymptotic criterion (both μ→1; 1−μ falls as 1/x for μ_Q, 1/(2x²) for μ_std).
  Do not use step-like or logit-like shapes (QW31: linear in the observable is the adequate form).

## 8 · Relativistic viability — the minimum completion

Requirements: (i) c_GW = c (GW170817: the tensor sector must be pure Einstein–Hilbert, or c_T = 1
by construction); (ii) lensing = dynamics (the fifth force must act on the lensing potential:
slip γ = 1); (iii) Solar System (Cassini, PPN).

The record's covariant completion, v3s (closure_2026_11_05/CLOSURE.md §1):

    S = (c³/16πG) ∫√−g [ R − 2 J(Y) + 2 K(Q) ] − (γ_L/2) ∫√−g [max(D·P, 0)]² + S_m[g, matter]
    J(Y) = Λ − 2 a_geo² [u − ln(1+u)],  u = √Y/a_geo,  a_geo = a₀/c²
    K(Q) = μ_K² (Q − 1)²,  γ_L = K L*²/2

τ is the khronon (preferred foliation), A its acceleration, Y = A·A/c⁴, P an independent spatial
covector; one metric for matter, photons and gravitons. Committed numbers: c_T = c to 6e-32 (V3W
W4a); new tensor mass ≤ 5.8e-46; slip ≤ 5.9e-15; PPN γ = β = 1 to 1e-12; Cassini margin ≥ 4.8e7;
FRW exact at q = 2; galaxy lensing = dynamics PASS. Its own graded failures are clusters and the
CMB lensing/growth (outside this brief); and the one-action scorecard's ten carries are "PROVED"
(AC2q/QX19) on the same list.

So the minimum completion is: **a single-metric scalar–tensor (khronon/AeST-type) action with a
shift-symmetric scalar whose static limit is AQUAL with μ_Q, Λ entering as the same constant that
sets ρ_DE, a₀ hand-set (κ = ½), and a stiffness term that screens the Sun** — the tensor sector
untouched (c_T = c) so GW170817 passes, and the scalar's stress in Φ = Ψ so lensing sees the same
force as dynamics. (A bimetric/TeVeS-style completion with a second metric for matter is excluded
by GW speed.)

## 9 · The concrete next calculation

In this folder: `python3 sparc_mu_scan.py` (4 s) reproduces §7.2 from
`qwen_4_push/QW_MONKEY_LAB/data/rar_sparc_a0units.json`.

Next step (test the locked a₀ against per-galaxy Υ, the record's own convention):

```python
# for each of the 175 SPARC rotmod files (real_research/data/sparc_data/*_rotmod.dat):
#   r, Vobs, eVobs, Vgas, Vdisk, Vbul;  Vbar^2 = Vgas^2 + Yd*Vdisk^2 + Yb*Vbul^2  (Yb = 1.4*Yd, as in Lelli+16)
#   gN = Vbar**2 / r / a0 ;  mu_Q: g = gN*(1 + sqrt(1 + 4/gN))/2 * a0  (the exact root of g*mu(g/a0)=gN)
#   (or solve g*mu(g/a0)=gN by Newton for any mu)   Vmodel = sqrt(r*g)
# grid Yd in [0.1, 1.5], a0 in {locked 9.3603e-11, 0.97e-10, 1.20e-10, free}:
#   chi2(Yd, a0) = sum_i (Vobs - Vmodel)^2 / eVobs^2 ; report sum chi2, dof, and the a0 that zeros
#   the mean log residual for each mu family; Delta chi2(locked - best) decides the locked a0.
```

That fit is the one the brief asks for ("standard MOND fits a₀ = 1.20e-10"): with Υ free per galaxy
the offsets of §7.2 disappear and the question becomes whether a₀ = 9.36e-11 (or 0.97e-10) sits
within the Υ-marginalised interval of each μ family — the record's G10a answer is that for μ_Q it
does (PASS at the canonical footing on both footings).
