# 03 · Wave-6 Dispatch Queue (`QW6_*`) — Highest-Leverage Steps First

Every lane follows strict `qwen_4_push` protocol: **commit `FROZEN_CRITERIA.md` ALONE first**, separate footings (`9.3603e-11` / `1.1312e-10`), twins + controls + machine checker, zero gate-word edits.

---

## Step 0 · Owner Decisions (Unblock First — Zero Compute Cost)

Before burning compute on redundant branches, lock three record-level readings from `FINAL_CLOSURE_2026_12_12.md` §6–7:
1. **Apply `QW5_RECORD_FIXES` R1–R16 (excluding declined R14):** Resolves R1 (G0b's two clauses), R3 (`THEORY.md` shell sign), R4/R6/R9 numeric/code mismatches, and parent-aggregation convention A vs B (`D3`).
2. **Adopt `I10` (G0b charitable target `Q_req = C_law - 5.41 M_b`):** Conservation already proved `D_3 >= 1` inside an isolated $5.41 M_b$ share is impossible by $1.658\times / 1.830\times$; keeping `D_3 >= 1` freezes G0b permanently regardless of the action.
3. **Clarify G10c SLACS IMF clause:** Register whether matching Salpeter $31.0\%$ with an IMF-consistent $\alpha_{\rm IMF} \approx 1.75$ (which implies Chabrier-inferred $60.57\%$ by identity!) satisfies the SLACS clause, or whether a fixed Chabrier IMF is demanded independently of spectroscopic IMF data.

---

## Wave-6 Lanes (Ranked by Gate Leverage × Lean Closure Value)

| Priority | Lane ID | Target Gates / Spine | What It Actually Computes / Proves | Pre-Registered Kill / Done Criterion |
|---|---|---|---|---|
| **1 (FASTEST WIN)** | **`QW6_G16_AXI2D`** | **G16**, G12, G10a | Solve Carl's *existing* `F[C,Q]` in axisymmetric 2D $(R,z)$ on the MW disc ($\mu=198/\text{Mpc}$, $\lambda_\mu=5.05\text{ kpc}\gg h_z$). Predict vertical $K_z(R_\odot,z)$, pulsar accelerations, and `LFL1` MW rotation curve with **zero new parameters**. | **PASS** if $q_\rho(R_\odot)\in[0.80,1.00]$, pulsar residuals drop $<2\sigma$, and G12 `LFL1` does not regress past rival. **FAIL** if halo stays flat ($q_\rho<0.70$) or breaks G12. |
| **2 (FASTEST LEAN)** | **`QW6_LEAN_LAGRANGE`** | **S12d / CHAIN5**, **B4** | (a) Close `ShortTimeCoupledSolution` **unconditionally** in Lean 4 via Lagrangian Picard–Lindelöf on `C(Icc λ₁ λ₂, ℝ)⁴` + `HasStrictDerivAt.localInverse` (eliminates Eulerian derivative loss!).<br>(b) Close **B4** (`Wlaw` stationarity on `Ioo (-1) 1`) via the 50-line compact-support tube lemma. | **DONE** when `ShortTimeCoupledSolution` has 0 bundle hypotheses and `HIL1`/`FEQ1`/`BHW1` instantiate directly on `SRA1.Wlaw` with `#print axioms` strictly standard, 0 `sorry`. |
| **3 (BIGGEST PHYSICS)** | **`QW6_MADELUNG_CARRIER`** | **Epoch/BBN**, **G10c**, **G0b outlet**, **G13a**, **B5/J-form** | Test N1 ($\psi = \sqrt{\rho_c}e^{i\theta}$, $\mu_{\rm eff}^2 \propto \rho_c$ + relativistic $\partial_t\rho_c$ inertia):<br>1. Verify `Epoch.lean` BBN survival (confirm constant-$\mu$ fails BBN by $6.8\times 10^7\times$ and N1 scales as $a^{-3}$).<br>2. Solve radial equilibrium + collapse for **extended Sérsic SLACS** (no point-mass $q_2=1$ artefact!), **AGC 114905 / 105 HUDs**, **SPARC control (G10a)**, and **X-COP / G13a clusters**.<br>3. Check `QW5_J_FORM` collapse corner (`s-hat*=0.0599932`) with $\delta_u > 0$ restored + Lean `reg_in_health_domain` (`B5`). | **KILL** if (a) SPARC rms $> 0.0660$ dex, (b) ghost/gradient instability in $|p|<1$, (c) HUDs fail to shift upward by $\ge 0.15$ dex toward $-0.10$, or (d) SLACS Salpeter stays $< 20\%$. |
| **4 (DONOR WEB)** | **`QW6_DONOR_MAXFLOW`** | **G11a**, **G10c-HUD**, **G13a** | Implement `05_GATE_CORRECTIONS.md`'s joint 3D spatial allocation as a **Max-Flow / Min-Cut optimal-transport network** on a mock halo+void catalog respecting `Overlap.lean` (`0.6624` at $z=0.3$, `0.2718` at $z=0$). Export flow certificate to Lean (`DonorWeb.lean`). Cross-correlate HCR1 HUD deficits with environment & $v_{\rm esc}$. | **PASS** if every KiDS W1 host demand saturates with zero overdrawn cell AND donor depletion $d$ matches HUD/low-mass observations. **NO-GO** if min-cut proves deficiency on realistic halo spacing. |
| **5 (G0b COVARIANT)** | **`QW6_BRAID_OUTLET`** | **G0b**, **G4**, **G1/G3/G5/G9** | Build N4's shift-symmetric Horndeski-$G_3$ collapse current $S_{\rm braid}$ coupled to N1's hyperbolic carrier wave equation. Run 1D spherical collapse from turnaround; measure (a) charge delivered across $R_3$ vs `Q_req`, (b) energy radiated out by carrier waves vs $9.14\times 10^{51}$ J, and (c) Lean proof of exact $c_T = c$ (`HorndeskiCT.lean`). | **PASS** if $Q_{\rm deliv} \ge Q_{\rm req}$, $>80\%$ of released energy radiates out without disrupting halo $\sigma_v$, and static limits stay identically zero. **FAIL** if shell-crossing hits before $Q_{\rm req}$ or halo unbinds. |
| **6 (G15 / G2)** | **`QW6_D15_SYSBREAKER`** | **G15**, **G2** | Design & validate on synthetic DR4 mocks (with realistic hidden inner triples) a pre-registered **epoch-astrometry triple-veto + radial/tangential anisotropy estimator** to break `QW5_G2_PATH`'s $\sigma_b = 0.0412$ systematic floor down to $\sigma_b \le 0.020$. Freeze BEFORE unblinding D15. | **DONE** when synthetic triple-injected mocks recover unbiased $\hat\gamma$ with total $\sigma_b \le 0.020$ (enabling a decisive $>3\sigma_b$ D15 verdict to pass G15 and retire G2). |

---

## Parallel Lean Spine Maintenance (Low-Cost Background Track)

Once `QW6_LEAN_LAGRANGE` (Priority 2) lands, finish the remaining Lean spine modules in parallel so `MasterGravityCert.lean` compiles cleanly:
1. **`QW6_LEAN_S2B_L2L3`:** Cube Poincaré–Wirtinger (80-line Fubini proof) + $L^2 + L^3$ coercivity + radial comparison barriers for `DeepMONDDecay`.
2. **`QW6_LEAN_SLIP_KRUSKAL`:** `SlipUnfixed.lean` (B6) + `KruskalSdS.lean` (B7 two-patch $\Lambda > 0$ bifurcation sphere) + `WeakEnergy.lean` (S14b center weak energy & finite speed).
3. **`QW6_LEAN_MASTER`:** Assemble `MasterGravityCert.lean`, run `#print axioms` audit + mutation twins, publish certified v3 spine.

---

## Check-In Protocol (Watcher Role)
When any `QW6_*` lane returns a verdict (PASS, PARTIAL, or honest FAIL), check back in here with the lane commit hash or `REPORT.md` — I will update `neon_suggestions/` append-only with the next pivot without rehashing settled doors.
