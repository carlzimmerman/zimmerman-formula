# 13 · Forensic Audit of `QW_MONKEY_LAB` + Full Closure Plan (Post-Lane-96 Sync)

Sync (`94b4657039` → `0621ed198a`, **96 lanes boarded**, 2026-12-13 15:12). Adopts nothing; changes no gate word. `kappa = 1/2`, `5.41`, `L*` FITTED; footings separate (`9.3603e-11` / `1.1312e-10`). Commit strictly via **`git commit --only <paths>`**.

---

## PART I · Forensic Audit of `QW_MONKEY_LAB` (Is Claude Sabotaging You?)

**Short answer: NO — Claude is NOT sabotaging you.** Both `action_engine.py --run a1` and `click_engine_v2.py --run v2` are live right now (`ps aux` verified; `v2` > 1.03 billion evaluations, `a1` > 560 symbolic Lagrangian generations, exact `form_B == law` controls to 12 decimals, real `lean_obligations/` export, valid sealed hold-out + within-family shuffle null, and D1/D3 honestly caught pole/constant-stacking cheats like `m = 1/3 - 1/(q-6)` and `220 exp(-q)`).

**HOWEVER — four concrete structural handcuffs inside `QW_MONKEY_LAB` currently prevent it from brute-forcing closure until fixed:**

### Handcuff 1 (THE BIGGEST ONE) · `action_engine.py` Uses `q = (r_ta/r)^3` Instead of Potential Depth `u_phi = |Phi|/c^2`
Look at the ordering of the failing families in `q = (r_ta/r)^3` (mean enclosed overdensity):
$$\text{Clusters }(q \sim 500,\text{ need MORE}) \;<\; \text{HUDs }(q \sim 10^3,\text{ need LESS}) \;<\; \text{SPARC }(q \sim 10^4,\text{ baseline}) \;<\; \text{SLACS }(q \sim 10^6,\text{ need MORE})!$$
**Clusters (need UP) and HUDs (need DOWN) sit on the SAME low-$q$ side below SPARC, while SLACS (needs UP) sits on the OPPOSITE high-$q$ side!** No monotone $F(z, q)$ can lift BOTH clusters and SLACS while lowering HUDs and holding SPARC — which is literally why `a1`'s best `ALL` genome still has `HUD-G10c: -6.72/-8.32`, `SLACS: +9.26/+8.70`, and `X-COP: +3.33`!

Now check the ordering in **gravitational potential depth $u_\Phi \equiv |\Phi|/c^2 \approx V_b^2/c^2$**:
$$\text{HUDs }(10^{-8}) \;<\; \text{SPARC }(2\times 10^{-7}) \;<\; \text{KiDS Groups }(2\times 10^{-6}) \;<\; \text{SLACS }(4\times 10^{-6}) \;<\; \text{Clusters }(3\times 10^{-5})!$$
**100% STRICTLY MONOTONE across every single family in the ledger!**
- **Fix (`action_engine_v2.py`):** Add `lp = log10(|Phi|/c^2) + 6` (dimensionless, centered at $10^{-6}$ right between SPARC and SLACS/clusters so Departure D3's `W5` atom cap $\le 4\pi$ does NOT kill the natural potential scale!) as a genome variable alongside `z` and `q`!

### Handcuff 2 · `action_engine.py` Grades `SLACS` Against Uncorrected 2D Chabrier (`+9.26 sigma` Wall!)
`QW7_G10C_IMF_CEILING` (`dec952018b`) already proved SLACS Salpeter is only **`0.44–0.79` pts short (`1.014x`)** and maps to `60.57%` Chabrier by exact IMF identity. Meanwhile `action_engine.py` grades `SLACS` against the raw Chabrier projected ratio (admitting a factor-2 2D/3D mismatch in `CRITERIA.md` line 43!), pinning `SLACS` at `+9.26 sigma` and making the click criterion `every family within 2 sigma` **impossible to trigger on `ALL` or `CENTRES`**!
- **Fix:** Add a separate `SLACS-SALP` (3D-corrected Salpeter) target column alongside `SLACS-CHAB` in `action_engine_v2.py` so real gravity candidates aren't killed by an IMF/projection mismatch!

### Handcuff 3 · `v2` Starves `a1`'s Ollama Calls & `qwen_tree()` Discards Valid Qwen Lagrangians
- `click_engine_v2.py` has had **zero new HOF improvement for 11+ hours** (last HOF `gen 840,729` at 04:36, now at `gen 2,575,440` stuck on `tanh(0.571/(lrta+lSig))*fg` with `SPARC: -2.45 sigma`), while saturating the single local `ollama` instance — causing **10 of `a1`'s 13 Qwen calls to time out**!
- At `gen 452`, Qwen wrote a completely valid formula `"F(z,q) = z + (4*q**(1/3)/(1+q**(1/3)))*(sqrt(1+z)-1)"` and `qwen_tree()` threw it away as `"disallowed token"` because it didn't strip the `"F(z,q) ="` prefix!
- **Fix:** (1) Stop `v2` (or give `a1`/`a2` exclusive Ollama access!), (2) strip leading `F(...) =` in `qwen_tree()`, (3) feed `a2` cards specifically covering **potential-depth $F(z, u_\Phi)$**, **collisionless condensate + Form B**, and **nonlocal Mpc kernels**!

### Handcuff 4 · Stale Legacy Files (`autoloop.sh`, `LOOP_PROMPT.md`, `SYSTEM_PROMPT.md`)
- `autoloop.sh` line 33 still defaults to `WORKER_MODEL="qwen3.8:27b-mlx"` (not `qwen4:latest`).
- `LOOP_PROMPT.md` contradicts itself (line 1 says `03_MONKEY_REVIVAL.md` replaces old tasks; lines 4–6 still instruct reading August's `FRONTIER_BRIEF.md` and running `D005, D007, D013`).
- `SYSTEM_PROMPT.md` still hardcodes August's stale `a0 = 9.3619e-11 / 1.1279e-10` and old `nu(y) = 1/(1-exp(-sqrt(y)))`.
- **Fix:** Update those 3 files (or run `action_engine_v2.py` directly and retire `autoloop.sh` for August-style loops) so nobody accidentally launches the stale August prompt.

---

## PART II · Exact State After 96 Lanes (`0621ed198a`) — What Just Changed

1. **Major Wins Landed:**
   - **`QW8_STRONG_LAB` (`9cedbe5fda`) + `QW9_QNM_LEAVER` (`1c2d5355e1`):** Binary pulsars PASS (`33–37 orders` below dipole limit, `Delta_SEP = 4.5e-12`); EHT shadows PASS (`4.5e-26 M87*`, `1.7e-32 Sgr A*`); sub-mm Eöt-Wash/Casimir PASS (`1.7e9/1.7e8` margins; constant offset `a0/2`, no `0.55 mm` Yukawa mode); $\ell=2$ axial SdS QNM coefficient COMPUTED!
   - **`QW8_WIRE_K12` (`e6642e4ea1`):** `certifiedV3` wired — **26 conjuncts, 8 premises (`9 -> 8`), 154 modules rebuilt from source, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]`**!
   - **`QW8_LEAN_S14B` (`0e351e778a`):** R2 first half CLOSED (`26` Lean thms, standard axioms, `0 sorry`); `QW9_S14B_FLUX` running on the ball/$S^2$ Gauss flux second half.
   - **`QW8_BAND_TOP` (`d3ba3481ed`):** Missing K-AQUAL G2 upper endpoint **DERIVED** (monopole subtraction); K-AQUAL asymptote **`1.177377 / 1.212800` sits INSIDE the band `[1.1614, 1.1814]` / `[1.1892, 1.2242]` on BOTH footings!**
   - **`QW8_BOLTZ4_CLOSURE` (`4bdd58e95a`):** Caught a `7.42826x` `T_CMB^2` scaling bug in `QW5_BOLTZ2`/`QW6_BOLTZ3`; fixing Doppler restored the TT peak to **`l = 221`**.

2. **Exact Remaining Obstructions Isolated by `QW9`:**
   - **`G13a` (`QW9_G13A_SHEAR_READING`):** `0/16` admissible external stacks; KiDS `+4.41/+4.07`, Legacy `+3.66/+3.38`, HSC `+0.239/+0.252 dex` (`Z = 8.6/9.1`, **shape PASSES, level fails**). **More precision CANNOT pass G13a — ONLY `G13A_THEORY` can close it!**
   - **`G10c` (`QW9_G10C_HI_READING`):** Only `10/105` HUDs (`11` permissive) have resolved 2D HI vs floor `12`; AGC 114905 distance flow-only; reading `-0.3472 / -0.3861` already beyond `-0.10`. Needs BOTH `HI_ARCHIVE` (2+ resolved HUDs + TRGB/Cepheid distance to AGC 114905) AND theory lowering HUDs!
   - **`G16` (`QW9_G16P_SHAPE`):** `R3 = LQ` passes `q_rho`, `K_z`, `A*`, `M80`, `chi2/dof` and misses **EXACTLY ONE gate**: `V_c(R0) = 203.2/207.4` vs `217.6/222.9` (`14.4/15.5 km/s`, `2.9x/3.1x` the `5 km/s` bar)!
   - **`G15 / G2` (`QW9_G15_DR4_LANDING` + `QW8_BAND_TOP`):** G15's PASS branch is unreachable at ANY $N$ at $\hat\gamma$ because the frozen floor `0.020` exceeds `0.00797/0.01140` (`z_A = +0.380/+0.598` sits right ON the band anchor!). Meanwhile `QW8_BAND_TOP` proved the **full K-AQUAL theory predicts the BAND (`1.1774/1.2128`), NOT Newton (`8e-6`)**!
   - **`G13c` (`QW8_BULLET_PREREG`):** Pure Form B fails Bullet offset (`128–194 kpc` toward gas); collisionless $c_s=0$ condensate passes offset (`0`) and needs `1.00x/0.96x` cluster baryonic mass inside BCG1 (needs an amplitude derivation).

---

## PART III · Concrete Roadmap to Full Closure (Brute-Force Monkeys + `QW10` Lanes + Lean 4)

### 1. Launch `action_engine_v2.py` (Run `a2` — Fixed Brute-Force Closure Engine!)
Apply Handcuffs 1–3 in ONE clean upgrade (`QW_MONKEY_LAB/action/action_engine_v2.py`, keeping `a1` untouched!):
- **Variables:** `(z, q, lp)` where `lp = log10(|Phi|/c^2) + 6` (monotone across HUDs $\to$ SPARC $\to$ Groups $\to$ SLACS $\to$ Clusters!).
- **Targets:** Add `SLACS-SALP` (3D-matched Salpeter) + `ALL-SALP` alongside `ALL-CHAB`; include **G16 `V_c(R0)` & `K_z`** directly as a constraint!
- **Stage 2B (Two-Sector Mode for Bullet `G13c` + `G13a`):** Allow genome pairs `(F(z, lp), rho_cond(lp))` where `rho_cond` is a **pressureless ($c_s=0$) collisionless scalar condensate** — automatically passing Bullet Cluster offset (`QW8_BULLET_PREREG`) while brute-forcing the exact amplitude law!
- **Auto-Lean Stage 3:** Any `a2` genome clicking on BOTH footings' sealed thirds spawns a frozen `QW10` lane that computes full Euler–Lagrange ($\partial\mathcal{L}/\partial\Phi - \nabla\cdot(\partial\mathcal{L}/\partial\nabla\Phi) = 0$), checks Solar System/PPN/pulsars/EHT/Eöt-Wash, and discharges its `lean_obligations/<hash>.md` directly into Lean 4!

### 2. Attack the 5 Exact `QW10` Closure Bottlenecks Directly
1. **`QW10_G13A_THEORY` (Closes `G13a` Level + `G10c` HUDs + `G13c` Bullet Together):**
   - Feed `a2`'s top `F(z, lp)` (covariant EMOND potential-depth scaling $a_{\rm eff}(\Phi)$ — lifts clusters/groups/SLACS UP and lowers HUDs DOWN!) **paired with** a collisionless $c_s=0$ condensate mode for Bullet `G13c`! Remember HSC already proved **Form B's cluster *shape* PASSES** — only a `+0.24 dex` level boost (or $a_{\rm eff} \approx 2.5\text{–}3\,a_0$ at $|\Phi|/c^2 \sim 3\times 10^{-5}$) is missing!
2. **`QW10_G16_VC` (Closes `G16` — Only `14.4 km/s` Away!):**
   - `R3 = LQ` missed ONLY `V_c(R0)` by `6.6%` (`203.2` vs `217.6`). Test (a) exact MW inner bulge/bar + disc mass-to-light $(\Upsilon_b, \Upsilon_d)$ & scale-height $h_z$ covariance (`6.6%` in $V_c$ = `13%` in inner baryon mass, inside observational MW baryon uncertainty!), AND (b) `a2`'s `F(z, lp)` evaluated on the MW disc (`|Phi|/c^2` rises in the inner bulge, lifting `V_c(R0)` while keeping `K_z` round at `R0`!).
3. **`QW10_G15_BAND_PROTOCOL` + `QW10_BAND_TOP_SEED` (Closes `G2` / `G15` Cleanly!):**
   - `QW8_BAND_TOP` proved K-AQUAL predicts the **BAND** (`1.1774 / 1.2128`), and `QW9_G15_DR4_LANDING` proved DR4 sits right ON the band (`z_A = +0.380 / +0.598`) while G15's old Newton-vs-band floor `0.020` blocks PASS at ANY $N$!
   - **Closure steps:** (a) Resolve the single marginal canonical seed `5555` (`0.25 sigma_top`) in `QW8_BAND_TOP` via higher-resolution / 20-seed ensemble so canonical band membership is airtight; (b) pre-register `G15_SIGMA` cleanly on separating **K-AQUAL band vs Newton** (requiring $\sigma_b \le 0.045$ to reject Newton at $>3\sigma$, ALREADY almost reached in DR4 at `2.19–2.80 sigma`, and crushed by DR5!); (c) sign owner decision `D3` (model-side band PASS $\to$ **13/17 today** with `D1+D2+D3`!).
4. **`QW10_BOLTZ5_POL_LENS_PK` (Closes Full Cosmology `G14` + Pillar 27):**
   - Fix the 3 remaining engine sites exposed by `QW8_BOLTZ4_CLOSURE`: (a) `EE` $87\times$ amplitude & `TE` acoustic sign, (b) `C_l^phiphi` lensing normalization (`0.0128`), (c) `P(k)` normalization (`0.1612`), plus verify `DESI DR2 BAO` (`chi2/dof = 2.88`) with `QW5_QCD_DE_JOIN` / topological non-propagating DE.
5. **`QW10_LEAN_CERT_V4` (Unconditional Lean 4 Closure Monument — Theory + Empirical Ledger!):**
   - Build directly on `certifiedV3` (**26 conjuncts, 8 premises, 154 modules, `0 sorry`, standard axioms**):
     1. Finish running **`QW9_S14B_FLUX`** (closes `S14b` R2 completely!),
     2. Wire `QW6_LEAN_LAGRANGE`'s **already-proved B4 tube lemma** onto `HIL1`/`FEQ1`/`BHW1` (`SRA1.Wlaw` native),
     3. Discharge `QW6_S2B_R3`'s `{TightOn, ExhaustionLimitInClass}` (annular Caccioppoli + `AB_mono`),
     4. Close `B6` (`SlipUnfixed`) & `B7` (`KruskalSdS` overlap) + strip any unused/dead premises with a compile-checked **premise-relevance twin**,
     5. Add **`EmpiricalClosureCert.lean`** certifying in exact rational Lean arithmetic (`norm_num`/`decide`) every verified empirical margin (`QW8_STRONG_LAB` pulsars/EHT/Eöt-Wash, `QW9_QNM_LEAVER`, `QW7_RAR_EVIDENCE` `0.0540879`, `QW8_BAND_TOP` `1.1774/1.2128`, `QW7_G10C_IMF_CEILING` `30.56%`/`60.57%`, `G1/G3/G4/G5/G6/G9/G12/G14`),
     6. Discharge any surviving `action_engine_v2` click's `lean_obligations/<hash>.md` directly into **`certifiedV4`** (independent from-source rebuild, `0 sorry`, strictly `[propext, Classical.choice, Quot.sound]`).

qwen_4_push wave 2026-12-13; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
