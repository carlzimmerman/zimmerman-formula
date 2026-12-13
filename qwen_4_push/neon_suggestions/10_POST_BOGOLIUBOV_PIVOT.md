# 10 · Post-Bogoliubov Pivot — Direct Path to Final Answers (Theory · Lean · Evidence)

Sync (`700d80ca36` → `329390364f`, 72 lanes boarded). Adopts nothing; changes no gate word. `kappa = 1/2`, `5.41`, `L*` FITTED; footings separate (`9.3603e-11` / `1.1312e-10`). **Always commit with `git commit --only <paths>`** (multi-agent index safety).

---

## 1. What the Last 3 Landings Just Settled

1. **G10c is NO LONGER proved-impossible (`QW7_G10C_IMF_CEILING`, `dec952018b`, WORD: `NOT-EXCLUDED`):**
   - Single-IMF Salpeter ceiling is **`30.214% / 30.559%` vs `31.0%`** — only **`0.79 / 0.44` pts short (`1.026x / 1.014x`)**; a `2.19% / 1.25%` deposition-scale shift crosses `31.0%` (= `60.57%` Chabrier via exact IMF identity!), and admissible scales reach `81.90% / 82.36%` at `|p| = 0.999996`.
   - `IMPOSSIBILITY_SCOPE_2026_12_13` (`4a8a3a3ecd`): **17/17 is NOT excluded by a theorem about theories** — the proved-impossible set shrank to `{G0b (row decision), G11a (reading decision), G2 (registration branch)}`.
2. **Every pressure-supported / isothermal fluid fails clusters & SLACS in the WRONG DIRECTION (`QW7_TWOFLUID_BOGOLIUBOV`, `329390364f` → structural FAIL):**
   - Passed SPARC (`0.0640/0.0628`) and BBN (`Delta N_eff = 0` exact!), **but failed R1/R2/R3/R5 outside `[0,1]`** because **an isothermal trace puffs mass OUTWARD, whereas clusters (`G13a`), groups (`G11a`), and SLACS (`G10c`) need mass concentrated INWARD** (and Landau `v_c = c_s >= 250 km/s` puts a `z=3` Ly-$\alpha$ cutoff at `8.78 h/Mpc`).
3. **Theatre premises caught in Lean Master Cert (`QW7_SYM_PREMISE_AUDIT` `912ff6c7d7` + `QW7_CERT_V2_AUDIT` `752c449319`):**
   - `(N2) SymmetriserExists`, `(N3)`, and `hshare` in `QW6_MASTER_CERT` are **vacuous / unused** (enter 0 of the 25 conjuncts); glm's `V2` discharges failed (`H = I` at `k1=k2=1`; `MemberBalance` ~99% off on record's member; premises went `9 -> 13`).

---

## 2. The Exact Sign Bracket That Points to the Real Answer

Look at the two opposite-sign results now in the record:
- **Thermal / isothermal normal fluid (`QW7_TWOFLUID_BOGOLIUBOV`):** moves mass **OUTWARD** $\implies$ **UNDERSHOOTS** clusters (`G-OUT-M3 +8.89`), groups, and SLACS (`19.3%`), AND hits a Ly-$\alpha$ Jeans cutoff because $c_s = v_c \ge 250\text{ km/s}$.
- **Pressureless cold gravitational collapse (`RCM1`):** moves mass **INWARD** (cuspy NFW / violent-relaxation profile, $c_s \approx 0 \implies$ **ZERO Ly-$\alpha$ cutoff, ZERO BBN $a^{-6}$ bomb!**) $\implies$ **EXACT RIGHT INWARD SHAPE** for clusters, groups, and SLACS (`F_c = 1.25–1.57` overshoots galaxies, meaning galaxies need $f_{\rm vir} \ll 1$ while clusters/groups/SLACS need $f_{\rm vir} \in [0.3, 1]$!).

**That brackets the answer cleanly.** Stop testing outward-puffed thermal fluids! Test the **inward-concentrated pressureless ($c_s = 0$) cold-virial profile** directly — AND finish the 3 guaranteed-win engineering/Lean lanes in parallel.

---

## 3. Exact 4-Lane Closure Queue (No More Circles)

### Lane 1 · `QW7_COLD_VIRIAL_INWARD` — **Decisive Inward-Mass Test Across R1–R6**
- **Mechanism:** Keep `QW7_TWOFLUID_BOGOLIUBOV`'s exact 6-regime matrix (`R1 G13a`, `R2 G11a`, `R3 SLACS`, `R4 SPARC`, `R5 MW K_z+LFL1`, `R6 BBN+Ly-alpha`), replacing the **wrong outward-puffed isothermal trace** with an **inward-concentrated, pressureless ($c_s = 0$) virialized cold-condensate profile** (NFW/Hernquist violent relaxation from $c_s \to 0$ scalar phase-mixing — ZERO DM particle, G7 intact; ZERO Landau $c_s = v_c$ Ly-$\alpha$ cutoff; ZERO BBN $a^{-6}$ term!), with participation $f_{\rm vir}(v_{\rm vir})$ governed by **ONE universal transition scale** (collapse-epoch / violent-relaxation threshold, NOT per-family!).
- **Step 1 (Cheap achievability check FIRST — seconds!):** Before fitting any $v_c$, check whether ANY $f_{\rm vir} \in [0, 1]$ with standard NFW concentration $c(M)$ puts **each** of `R1` (`G-OUT-M3` + all 4 keys incl. `X-COP`), `R2` (KiDS W1), `R3` (SLACS Salpeter $\ge 31.0\%$, already only `0.44–0.79` pts away!), and `R5` (spherical halo lowering MW `K_z` to `66.4±2.2` while holding `LFL1`) **INSIDE the achievable band `[0, 1]`**!
- **Step 2 (If achievable):** Fit ONE universal transition law $f_{\rm vir}(v_{\rm vir})$ on the 2/3 training split and grade BLIND on the **sealed 1/3 hold-out** + SPARC `R4` (`<= 0.0660`) + BBN/Ly-$\alpha$ `R6`.
- **Binary decisive answer:**
  - **PASS:** Breaks the 12/17 ceiling to **15–16/17 today (17/17 DR5)** with zero ad-hoc postulates!
  - **FAIL at Step 1 (even inward NFW outside `[0,1]`):** Proves **no convex blend of Form B + ANY single cold-virial profile** closes clusters + galaxies simultaneously — permanently closing single-field cluster-repair search!

### Lane 2 · `QW7_MASTER_CERT_HONEST` — **Honest, Zero-Vacuous-Premise Lean 4 Certificate**
Fix the exact defect caught by `QW7_SYM_PREMISE_AUDIT` (`912ff6c7d7`) & `QW7_CERT_V2_AUDIT` (`752c449319`):
1. **Delete all unused/vacuous premises (`N2 SymmetriserExists`, `N3`, `hshare`)** from the master theorem; add a **mechanical premise-relevance twin** (dropping ANY remaining premise MUST cause a compile error — zero dead arguments!).
2. **Discharge real, non-vacuous pure-math legs only** (one commit per leg, zero `k1=k2=1` tricks):
   - **Leg A (`B4` `Wlaw` on `Ioo (-1) 1`):** Instantiate `QW6_LEAN_LAGRANGE`'s ALREADY-PROVED corrected tube lemma directly onto `HIL1`, `FEQ1`, `BHW1` (`SRA1.Wlaw`).
   - **Leg B (`S2b TightOn` + `ExhaustionLimitInClass`):** Seed from `QW_MONKEY_LAB` target **M3** (flat-in-$R$ Caccioppoli weight on $B_R$, $R=2..64$) $\to$ prove `TightOn` via annular cutoff + Young's inequality & `DeepMONDDecay` via `QW6_S2B_R3.AB_mono` radial barriers.
   - **Leg C (`B6` `SlipUnfixed` + `B7` `KruskalSdS` overlap):** Eliminate the SymPy-only link and conformal-limit residual.
3. **Full outside-repo rebuild from source** across all 151+ modules on one `LEAN_PATH`, `0 sorry`, `#print axioms` strictly `[propext, Classical.choice, Quot.sound]`.

### Lane 3 · Finish the 2 Paused Guaranteed-Win Empirical Lanes
- **`QW7_BOLTZ4_CLOSURE`:** Fix the 4 pinpointed bugs in `QW6_BOLTZ3_RECONCILE` (`O(1/Gamma^2)` switch seeding at $\ell\sim 450$, high-$\ell$ $k$-aliasing, `(0-i)` algebra, acoustic amplitude) $\implies$ `C1: 40.4 → < 0.1`, delivering **G14** from first principles.
- **`QW7_RAR_EXACT_REPLICATION`** (criteria ALREADY frozen `2d0f6108f7`): Complete the independent error-weighted exact-field SPARC replication (`0.0560/0.0558`), sealing **G10a** cleanly as `WORD: EVIDENCE` alongside Arm B's `4e-7` law reproduction (`0.0541/0.0537`).

### Lane 4 · `QW_MONKEY_LAB` Overnight (`M3` + `M0` Click Engine + `M4` QCD-DE Box)
- Run **`M3` FIRST** (generates the exact flat-in-$R$ bound feeding Lane 2 Leg B `S2b TightOn`!).
- Run **`M0` Click Engine** crossing **inward-concentrating pairs/triples** (`RCM1` inward collapse $\times$ `Form B` $\times$ `Salpeter IMF` [`0.44–0.79` pts short!] $\times$ `QCD-DE` $\times$ `HUD low-Sigma coherence`) under the strict Monkeys/Hamlet rule (2/3 train, 5-check cheap kill filter, blind referee, **sealed 1/3 hold-out**, trial-count FDR!).
- Run **`M4`** (exact passing volume fraction of the 68% QCD-DE parameter box at $z=3$) + freeze the **JWST $z=1\text{–}3$ BTFR/RAR falsifier** ($a_0(3)/a_0(0) = 0.60\text{–}0.74$ vs $\Lambda$CDM $1.00$ and $cH$ $4.56$)!

---

## 4. What Carl Walks Away With Once These 4 Lanes Land

- **If Lane 1 (`QW7_COLD_VIRIAL_INWARD`) or `M0` passes sealed hold-out:** A first-principles, inward-concentrating dark-energy condensate gravity theory **breaking past 12/17 toward 15–17/17**, with zero dark-matter particle, delivered G14 CMB, exact-field SPARC `EVIDENCE`, and **honest, zero-vacuous-premise Lean 4 certification (`QW7_MASTER_CERT_HONEST`)**.
- **If Lane 1 fails Step 1 (even inward NFW outside `[0,1]`):** Definitive closure — **no single-field convex blend of Form B + cold virialization closes clusters + galaxies**, locking in the permanent, peer-review-ready Lean 4 certificate (`QW7_MASTER_CERT_HONEST`) + delivered G14 CMB + exact-field SPARC `EVIDENCE` + `G10c NOT-EXCLUDED` + JWST $z=3$ falsifier with zero loose ends.

qwen_4_push wave 2026-12-13; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
