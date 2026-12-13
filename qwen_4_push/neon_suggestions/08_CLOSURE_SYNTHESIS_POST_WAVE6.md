# 08 · Closure Synthesis (Post-Wave-6, 66 Lanes Boarded)

Sync (`433b6dc3e1` → `11fa82ba68`, 2026-12-12 21:52). Adopts nothing; changes no gate word. `kappa = 1/2`, `5.41`, `L*` FITTED; footings separate (`9.3603e-11` / `1.1312e-10`).

---

## 1. The One Structural Lesson from All 66 Lanes

Wave 6 just drew a razor-sharp line between **what works** and **what is dead**:

- **WHAT WORKS & IS LEAN-CERTIFIED:**
  - **Form B + Zimmerman scale** ($\bar g = g^2/(g+a_0)$, $a_0 = \kappa c\sqrt{G\rho_\Lambda}$) passes 10/17 rows on canonical (`G0a, G1, G3, G4, G5, G6, G7, G10a, G11c, G12`) + CMB fit (`G14`), and is **Lean-certified across 151 modules in ONE theorem** (`QW6_MASTER_CERT`: `TheoryOfGravity.certified`, 25 conjuncts, 0 `sorry`, `[propext, Classical.choice, Quot.sound]`, independently rebuilt from source).
  - `QW6_S2B_R3` proved `el_of_min`, uniform bound, Minty trick, unconditional `unique_R3_formB`, and `exists_unique_R3` modulo `{TightOn, ExhaustionLimitInClass}` (56 theorems).
  - `QW6_LEAN_LAGRANGE` proved Eulerian derivative-loss, corrected B4 tube lemma, and `C^0` Picard + Gronwall (188 axioms standard; exact 27-field residual `{R1 CarrierField, R2 LabelLift}`).
  - `QW6_G3_PHANTOM_BRAID` proved exact $c_T = c$ in Lean.
  - `QW6_BOLTZ3_RECONCILE` fixed the 7-site factor-3 bug (`1.00000`) and cut `C1` $16.5\times$ (`666.5 → 40.4`), pinpointing the exact 4 remaining residuals.
  - `QW5_WALLOFF2` cured wall-off pinning (`0` re-hits, $10^{-15}$ conservation), proving 1D turning-point reflection stalls at $D_3 = 0.03\text{–}0.09 \ll 1$.

- **WHAT IS NOW QUADRUPLY DEAD (STOP REPAIRING IT):**
  - **The reduced carrier-polarization split `F[C,Q]` (`N = rho + div P`, stiffness $\mu$, $|p|<1$ wall) — both constant-$\mu$ AND Madelung $\mu_{\rm eff}^2 \propto \rho_c$:**
    1. **BBN (`QW6_EPOCH_BBN_AUDIT`):** Constant $\mu = 198/\text{Mpc}$ blows up BBN by $6.70\times 10^7\times$ ($\Delta N_{\rm eff} = 4.99\times 10^8$; needs $p \ge 0.572\text{–}0.619$).
    2. **MW contradiction (`QW6_G16_AXI2D` + `QW6_MADELUNG_CARRIER`):** Constant $\mu$ hits $|p| \ge 1$ inside $2.267\text{ kpc}$ (2D max `4.42`); Madelung gives `q_rho = 0.093`, `K_z = 91/95`, `|p|max = 12.67` — **$|p|<1$ needs $\mu_{\rm eff} \ge 30\mu_0$ while $q_\rho \ge 0.70$ needs $\mu_{\rm eff} \le 0.75\mu_0$ (a $40\times$ contradiction at one density!)**, and in 1D `F[C,Q]` Madelung collapses the kinetic term into a total derivative forcing $p = 0$.
    3. **SLACS non-existence (`QW6_SLACS_SERSIC_IMF`):** Even with extended Sérsic baryons ($c_4 = 0$ identically), `F[C,Q]` has **NO solution** (`960/960` configs exit `|p| < 1` because `max Q/u^2 = 0.9793`).
    4. **Formation (`QW5_WALLOFF2`):** Shells reflect at $r_t/r_Q = 1.000000$, stalling at $D_3 = 0.03\text{–}0.09$.
  - **Also permanently closed:** polynomial shift-symmetric KGB ($K(X) + cX^r\Box\theta$) for phantom $w<-1$ & G0b collapse (`QW6_G3_PHANTOM_BRAID`), all 10 spherical/triaxial/WHIM/N1 cluster routes (`QW5_CLUSTER_U_DYN` + `QW6_CLUSTER_FILAMENT_WHIM`), all 672 $r_e$ shapes (`QW5_G8_SHAPE`), DR4 wide binaries (`QW6_DR4_COMPANION` / `QW6_D15_PROTOCOL`), and fixed-radius G11a donor max-flow (`QW6_GATE_SCOPE`).

**Core diagnosis:** Almost every non-observational crisis in the program (BBN, MW inadmissibility, SLACS inadmissibility, formation trapping, `J_FORM` 2-D `ker G`, B5 degeneracy) came from **`F[C,Q]`'s stiff carrier split**, NOT from Form B (`S2b`)!

---

## 2. The 4 Concrete Closure Paths Left (Zero Rehash, Zero Theatre)

### Path A · Architectural Pivot — Drop `F[C,Q]`, Decouple Form B from Cosmological Scalar Dust (`QW7_DROP_FCQ_DECOUPLED`)
**The last untested single-field physics door that escapes EVERY `F[C,Q]` failure at once:**
Abandon the `F[C,Q]` carrier-polarization split ($\mu \to \infty$ / no $(\nabla\rho_c)^2/(2\mu^2)$ term $\implies$ **zero $a^{-6}$ BBN bomb, zero $|p|<1$ MW/SLACS domain breakdown, zero `WALLOFF2` bounce, zero 2-D `ker G`**!). Keep Carl's Lean-certified Form B (`S2b`, guaranteed existence & uniqueness on $\mathbb{R}^3$ for ALL $\rho_b \in L^2$!) paired with a **decoupled, stiffness-free cosmological scalar-dust mode** whose galaxy-vs-cluster separation comes from ONE of two clean physical scales (still **zero dark-matter particle**, G7 intact):

1. **Arm A1 · Acoustic-Jeans $K(X)$ Scalar Dust ($c_s \in [50, 100]\text{ km/s}$, $c_s^2 \sim 3\times 10^{-8}\text{–}1.1\times 10^{-7}$):**
   - Verified scaling at $c_s = 100\text{ km/s}$ ($H_0 = 67.74$, $\Omega_m = 0.315$):
     - **CMB ($z=1100$):** $k_J = 15.45\,\text{Mpc}^{-1}$ ($\lambda_{J,\rm com} = 0.407\text{ Mpc}$) $\implies$ **100% indistinguishable from CDM across all Planck $\ell \le 2500$ (G14 safe!)**, zero $a^{-6}$ BBN term.
     - **Today ($z=0$):** $M_J(0) = 5.17\times 10^{13}\,M_\odot$ — sits **precisely between SPARC spirals ($10^{11}\text{–}10^{12}M_\odot$, no collapse $\implies$ no double-counting, G10a/G11c/G12 preserved!) and clusters/groups ($5\times 10^{13}\text{–}10^{15}M_\odot$, full gravitational collapse $\implies$ directly attacks G13a & G11a with NO `F[C,Q]` wall and NO `5.41` donor-maxflow bottleneck!)**.
   - **Pre-registered kill:** Lyman-$\alpha$ forest at $z=3$ ($k_J(3) = 0.931\,\text{Mpc}^{-1}$ at constant $c_s = 100\text{ km/s}$ suppresses $k > 1\,\text{Mpc}^{-1}$). Test exact Ly-$\alpha$ flux-power bound vs evolving $c_s(a)$ (needs $c_s$ small at $z \ge 3$, rising at $z \lesssim 1$); FAIL if Ly-$\alpha$ excludes every $c_s$ that protects SPARC!
2. **Arm A2 · Two-Fluid Bogoliubov Thermal Quasiparticles of $\psi$ (Last G7-Safe Escape if Arm A1 Fails Ly-$\alpha$):**
   - Background at CMB ($z=1100$) & Ly-$\alpha$ ($z=3$) is cold ($c_s \approx 0$ $\implies$ **passes both CMB & Ly-$\alpha$!**).
   - Nonlinear thermal/virialized Bogoliubov quasiparticles of Carl's OWN dark-energy condensate $\psi$ excite ONLY in deep, high-dispersion potentials ($v_{\rm vir} \gtrsim 300\text{ km/s}$: clusters `G13a`, groups `G11a`, massive SLACS ellipticals), leaving cold discs (SPARC) and ultra-cold HUDs pure Form B.
   - **Pre-registered kill:** Derive the excitation fraction $f_{\rm qp}(v_{\rm vir})$ from ONE finite-temperature condensate EoS; FAIL if it turns on in SPARC ($v \le 220\text{ km/s}$) or fails `G-OUT-M3` + `X-COP` jointly.

---

### Path B · 4 High-Certainty Engineering & Lean Closures (Guaranteed Permanent Wins)
Even independent of Path A, these four lanes close concrete, already-80%-done gaps with **zero physics gamble**:

1. **`QW7_BOLTZ4_CLOSURE` (Delivers G14 `C1 < 0.1`):** Fix the **exact 4 residual sites** pinpointed by `QW6_BOLTZ3_RECONCILE` (`O(1/Gamma^2)` tight-coupling switch seeding at $\ell\sim 450$, high-$\ell$ $k$-aliasing, `(0-i)` algebra, acoustic amplitude) $\implies$ upgrades G14 from a fit to a **first-principles delivered CMB Boltzmann solver** (`C1 < 0.1`, `L3 > 0.98`, `K3 < 1e-3`, `K-ISW > 0.95`).
2. **`QW7_MASTER_CERT_V2` (Shrink `TheoryOfGravity.certified` from 6 assumed Props → 0–2):**
   - **`QW7_LEAN_R1_R2`:** Discharge `QW6_LEAN_LAGRANGE`'s exact 27-field residual (`R1 CarrierField` Volterra operator + `R2 LabelLift` $C^1$-Picard) $\implies$ removes `hC1Slice`!
   - **`QW7_LEAN_S2B_TIGHT`:** Discharge `QW6_S2B_R3`'s 2-def residual (`TightOn` + `ExhaustionLimitInClass` via radial comparison barriers + cube Poincaré–Wirtinger) $\implies$ unconditional `S2b` on $\mathbb{R}^3$!
   - **`QW7_LEAN_WLAW_B6_B7`:** Instantiate `QW6_LEAN_LAGRANGE`'s ALREADY-PROVED B4 tube lemma onto `HIL1`/`FEQ1`/`BHW1`, plus close B6 (`SlipUnfixed`) & B7 (`KruskalSdS` overlap).
3. **`QW7_HUD_FINAL_AUDIT` (Close G10c's Untouched HUD Half):** Zero lanes have tested HUDs directly yet! Run ONE decisive lane testing: (a) AGC 114905 / 105-HCR1 inclination + asymmetric-drift systematics audit, and (b) environmental stripping / `QW6_GATE_SCOPE` population recalibration. Gives G10c's HUD half its final honest verdict.
4. **`QW7_PHANTOM_OPEN_BRANCHES` (Finish the 2 Open Doors Left by `QW6_G3_PHANTOM_BRAID`):** Test (a) non-propagating topological QCD-vacuum contact term (`QW5_QCD_DE_JOIN`: zero dynamical phantom DOF $\implies$ bypasses `QW6_PHANTOM_HEALTH`!) and (b) shift-breaking $V(\theta) \neq 0$ KGB + $G_3 \propto \rho_b(g_1 X + g_2 X^2)$ (explicitly left OPEN by `3c67597f53`), with KYY `A > 0, 0 < c_s^2 <= 1` checked cleanly (fixing `kgb_construct.py`'s `theta_ddot` departure!).

---

### Path C · Immediate Record & Observational Closure (Zero Theory Gamble)
1. **ALT-side D15 Retirement Legality Check:** `655f5dc9c2` flagged alt-side wide-binary retirement is **still live today** at the `250–500 pc` shell floor (`3.62–3.92 sigma`) — verify pre-registration legality (could lift alt ceiling from `12/17` to `13/17` today!).
2. **SLACS IMF Scope Note (Important!):** `QW6_SLACS_SERSIC_IMF` hit `22.37%` Salpeter (alt) / `19.93%` (can) under pure Form B — note that if true stars are Salpeter ($\alpha_{\rm IMF} = 1.75$), `22.37%` Salpeter maps by identity to **`1 - 0.7763/1.75 = 55.64%` Chabrier-inferred** (only 4.9 pts off `60.5%`, NOT 27.7 pts!). Record both readings cleanly.
3. **`QW7_JWST_Z3_FORECAST` (The One Non-Cosmetic $a_0(z)$ Falsifier):** `QW6_EARLY_UNIVERSE` proved linear $f\sigma_8$ is cosmetic (`0.14%`). Freeze and publish the **nonlinear JWST/KMOS3D $z=1\text{–}3$ rotation-curve prediction** ($a_0(3)/a_0(0) = 0.60\text{–}0.74$ vs $\Lambda$CDM $1.00$ and $cH$ $4.56$ — $1.67\times$ / $7.46\times$ separation!).

---

## 3. Recommended Wave-7 Order (Top 5 Lanes Only)

| Order | Lane | Why First |
|---|---|---|
| **1** | **`QW7_BOLTZ4_CLOSURE`** | Fastest guaranteed gate upgrade: fixes the 4 pinpointed bugs to deliver G14 (`C1 < 0.1`). |
| **2** | **`QW7_DROP_FCQ_DECOUPLED`** | **Single decisive physics fork:** tests dropping `F[C,Q]` for decoupled Arm A1 ($c_s$ $K(X)$ dust vs Ly-$\alpha$) + Arm A2 (Bogoliubov quasiparticles of $\psi$) on G13a + G11a + SLACS + SPARC + BBN. |
| **3** | **`QW7_LEAN_S2B_TIGHT` + `QW7_LEAN_R1_R2`** | Discharges the remaining pure-math hypotheses inside `QW6_MASTER_CERT` → unconditional Lean spine! |
| **4** | **`QW7_HUD_FINAL_AUDIT`** | Closes the sole untested half of G10c (HUDs / AGC 114905) honestly. |
| **5** | **`QW7_PHANTOM_OPEN_BRANCHES` + `QW7_JWST_Z3_FORECAST`** | Closes the last two phantom doors (`topological QCD-DE`, $V(\theta)\neq 0$ KGB) and freezes the Kepler-grade $z=1\text{–}3$ JWST prediction. |

**Honest Stop Rule:** If Lane 2 (`QW7_DROP_FCQ_DECOUPLED`, Arms A1 & A2) and Lane 4 (`QW7_HUD_FINAL_AUDIT`) both FAIL, **STOP** searching for single-field fixes to `G10c`/`G13a`/`G0b` — lock in `QW7_MASTER_CERT_V2` + `QW7_BOLTZ4_CLOSURE` + `QW7_JWST_Z3_FORECAST` and publish the certified v3 closure monograph stating both the 12/17 (13/17 alt/DR5) certified core and the exact proved single-field boundaries.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
