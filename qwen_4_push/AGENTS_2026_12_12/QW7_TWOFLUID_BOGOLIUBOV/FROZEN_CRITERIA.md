# QW7_TWOFLUID_BOGOLIUBOV — FROZEN CRITERIA

Lane `qwen_4_push/AGENTS_2026_12_12/QW7_TWOFLUID_BOGOLIUBOV`, qwen_4_push wave 2026-12-12.
This file is committed ALONE, before any script, number, `.out` capture or result JSON exists in
this folder. It states the model, the six frozen lines, the single-`v_c` protocol, the twins, the
controls and the words. It changes nothing it does not own: information only, adopts nothing,
changes no gate word. `kappa = 1/2`, the share `5.41` and `L*` are FITTED. Footings are computed,
reported and compared SEPARATELY and are never pooled: canonical `a0 = 9.360324825027975e-11
m/s^2`, alt `a0 = 1.1312035414413022e-10 m/s^2`. No network. No fabricated number.

---

## 0 · The question this lane answers

Action B (`qwen_4_push/neon_suggestions/09_MASTER_CLOSURE_PLAN_FIRST_PRINCIPLES.md` §2, Part III
lane 3; `08_CLOSURE_SYNTHESIS_POST_WAVE6.md` Path A, Arm A2) claims that ONE complex dark-energy
condensate with a Landau two-fluid quasiparticle fraction, ONE universal `v_c` in `[250, 380]`
km/s and ZERO per-family constants attacks six failing/open gates at once: `G13a`, `G11a`,
`G10c-SLACS`, `G10a` (SPARC), `G16`+`G12` (Milky Way) and `BBN`+Ly-alpha.

This lane tests that claim against all six regimes simultaneously. The word is **PASS only if all
six regimes pass** the frozen lines of §2 with ONE `v_c`; **PARTIAL** names exactly which regimes
fail; **FAIL** is issued if the single-`v_c` requirement cannot hold (including the case where no
`v_c` in the allowed window satisfies the training gate, and the case where the training gate is
degenerate in `v_c` while another regime is not).

---

## 1 · The model, stated exactly (frozen before any number)

**(M1) Ontology.** ONE complex dark-energy condensate `psi = sqrt(rho_psi) exp(i theta)`. No
dark-matter particle is added (`G7` intact). All dark mass is the stress-energy of `psi`. No second
scalar. No `F[C,Q]` carrier-polarization split: the stiffness `mu` is taken to infinity
(`L_stiff == 0` identically), which is the Action B limit of
`09_MASTER_CLOSURE_PLAN_FIRST_PRINCIPLES.md` §2.1.

**(M2) The two fluids.** The condensate has a superfluid component and a normal (quasiparticle)
component with Landau fraction

    f_norm(T/Tc) = min(1, (T/Tc)^(3/2))                                        (L)

with ONE universal critical velocity `v_c = sqrt(k_B Tc / m_eff)` in `[250, 380] km/s` and ZERO
per-family constants.

**(M3) The single temperature map (stated once, applied identically to all six regimes).**

    k_B T(v_vir) = (mu/2) m_p v_vir^2,      mu = 0.6                            (T-map)
    k_B Tc       = m_eff v_c^2,             m_eff === (mu/2) m_p                (matching)

The second line is the declared matching convention that makes the map depend on the velocity
ratio only; it introduces no per-family constant. Hence

    x === T/Tc = (v_vir / v_c)^2,      f_norm = min(1, (v_vir / v_c)^3).        (F)

`mu = 0.6` is the fully ionised cosmic-mean molecular weight; it cancels identically in (F) and is
printed only so that (T-map) is a complete statement.

**(M4) The virial velocity of a system** is its own circular speed at its own outer boundary
`R_out`:

    v_vir = sqrt( G M_tot(<R_out) / R_out ),                                    (V)

with `R_out` the system's outer measured boundary and `M_tot` the total (baryons + dark) mass the
system is measured to have there. For a rotation-supported system (SPARC, MW) the same number is
the observed circular speed at `R_out`. `v_vir` is therefore a data-anchored quantity, never a
fitted one.

**(M5) The mass model.** The dark sector's total mass in a system is the record's own counted-once
budget `M_d,tot` (rule 5/6: the charge at `R_out`). The split does not create mass:

    M_dark(<r) = (1 - f) * M_sf(<r) + f * M_qp(<r),        M_dark(R_out) = M_d,tot.     (S)

- **Superfluid component (Form B).** `M_sf(<r)` is the record's own Form B response profile for
  that system (clusters/groups/SLACS: the committed charge profile `f(r_ta)` of the ZN1/GLX1
  machinery at `f = 0`, i.e. the record's own layout; SPARC/MW: the phantom mass implied by
  `g_law(g_bar) = g_bar/2 + sqrt(g_bar^2/4 + a0 g_bar)`, i.e.
  `M_ph(<r) = (g_law - g_bar) r^2/G`).
- **Quasiparticle component (collisionless, follows the potential).** PRIMARY, frozen: the
  singular isothermal sphere, the unique equilibrium trace with a flat rotation curve and no new
  length scale,

        M_qp(<r) = M_d,tot * (r / R_out),       0 <= r <= R_out,   M_qp = M_d,tot beyond.   (I)

  No core radius, no concentration, no scale length is introduced.
- **The observed field.** `g_obs(r) = g_bar(r) + G M_dark(<r)/r^2` everywhere. In the `f = 0`
  limit this is exactly the record's Form B law; in the `f = 1` limit the dark sector is a pure
  collisionless isothermal halo of the same total mass.

**(M6) `R_out` per system (the system's own outer measured boundary, stated once):** clusters and
KiDS groups = the record's turnaround radius `r_ta` (groups: `3.5 x_ta`, the device's outer
boundary, identical to the radius at which the record's `X M_b` charge is defined); SLACS = `3.5
x_ta` of the record's lens device; the Milky Way = 80 kpc (the DESI DR2 III mass extent the record
uses); SPARC = each galaxy's outermost measured rotation-curve point.

**(M7) Degeneracy warning, frozen as part of the protocol.** `f_norm` saturates at 1 whenever
`v_vir >= v_c`. Because `v_c <= 380 km/s`, every cluster, every group and every SLACS lens in the
committed samples has `f_norm = 1` identically. The training gate of §3 is therefore blind to
`v_c`; the protocol below states in advance what that means for the word.

---

## 2 · The six regimes and their frozen lines

Every number below is computed on BOTH footings, separately. Nothing is pooled. `|Z| <= 2` means
the committed grader's own `Z`. "Both h cells" means `h0672` and `h0686`. A regime passes only if
EVERY clause passes on BOTH footings.

### R1 — G13a, cluster shear (`QW5_CLUSTER_U_DYN` machinery)
Frozen line: the committed OTA1/ZN1 driver at `f* = 0.034`, gas `+0.005`, run through a wrapper on
`zn1_fn` that substitutes the mass model (S): **`|Z| <= 2` in both h cells for ALL FOUR keys**
`X-COP` (|mean| <= 0.05 and rms <= 0.10), `G-MID-b`, `G-OUT-all`, `G-MID-T1`.
Controls: the base job must reproduce the committed `+4.408134 / +4.073681` (1e-6) and X-COP
`+0.0129 / 0.0750` (1e-4); the `f = 0` wrapper must be an exact identity (max |dZ| = 0).
Comparator, printed not gated: the committed U-shape cells `+0.551 / +0.328 / -0.299 / -0.447`
and U X-COP `+0.1918 / 0.2090` (canonical), `+0.1342 / 0.1561` (alt).

### R2 — G11a, KiDS groups (`QW6_GATE_SCOPE` + `QW5_G11A_WITNESS` + G11R1/GLX1 machinery)
Two clauses, both required:
- **(a) the W1 table reading.** The committed G11R1 harness (GLX1 prefix of ISO1's build, layout
  C0 = rule 6, CENTRAL, `a1` neighbours, `c_F 0.013`), with `M3_formB` replaced by the mass model
  (S), read on `W1` counts: in EVERY one of the three `R3` variants (`c`, `m`, `p`) on BOTH
  footings, every one of the five radius groups (`G100`, `G200`, `G300`, `G1M`, `G3M`) must satisfy
  `|z| <= 2` AND the row's `chi2` must satisfy `p >= 0.01`.
  Control: the unpatched harness must reproduce the committed base `chi2 = 199.11175882823207`
  (canonical) / `195.82665415200586` (alt) exactly, and the committed `m = 1.0` rows must reproduce
  `70.5911 / 72.3518 / 72.9159` and `68.4094 / 71.8533 / 68.4512` (1e-3).
- **(b) the fixed-radius max-flow deficit disappears.** The committed `QW6_GATE_SCOPE` catalog
  (216 hosts, `z = 0.3` and `z = 0`, 64 fixed-seed Poisson catalogs each, shell `[1, 3.5] x_ta`,
  debit `m (11.81 - F)/((1-F)(3.5^3-1))`), rerun with each host's demand reduced by the
  quasiparticle mass supplied in situ by its own model (S), must return **zero deficient cuts in
  64/64 (z = 0.3) and 64/64 (z = 0)** on both footings. The committed deficient counts
  `56/64` and `64/64`, the exact two-host bound `c_max = 0.6624033712 / 0.2717586183`, and
  `F = 0.56178`, `A = 0.43822` are the comparators.

### R3 — SLACS ellipticals (`QW6_SLACS_SERSIC_IMF` machinery)
Frozen line: `f_DM(<R_E)` from the committed estimator on the frozen baryon family (`n = 2.5`,
Salpeter), with the dark charge replaced by the mass model (S): the 70-lens MEDIAN must be
**>= 0.28 Salpeter** on both footings; the Chabrier value is mapped by the record identity
`f_C = 1 - (1 - f_S)/1.75` and must be **>= 0.58**.
Comparators, printed not gated: the pure-Form-B baseline `0.19932` (canonical) / `0.22365` (alt)
Salpeter and `0.27606 / 0.30478` Chabrier (committed `QW6_SLACS_SERSIC_IMF`); the datum `0.310`
Salpeter / `0.605` Chabrier; identity `0.6057142857`.

### R4 — SPARC (`QW7_RAR_EVIDENCE` QX8 convention)
Frozen line: the record's QX8 convention exactly as committed by `QW7_RAR_EVIDENCE` arm B — one
`U_d` per galaxy on `{0.30 .. 1.20 step 0.01}`, `U_b = 1.4 U_d`, mask `GB > 0 & GO > 0 & Vobs > 0`,
weights `W = 1/(eV/Vobs)^2`, pooled weighted rms `sqrt(sum W r^2 / sum W)` — recomputed with
`g_obs -> g_bar + G M_dark(<r)/r^2` from the mass model (S). The pooled rms must be
**<= 0.0660 dex** on both footings.
Controls: the `f = 0` run must reproduce the committed `0.0540879` (canonical) and `0.0537180`
(alt) to `1e-6`; the `a0*` grid minimum must be reported.

### R5 — Milky Way (`QW6_G16_AXI2D` + `QW6_AXI2D` machinery)
Frozen line, two clauses:
- `K_z(R0, 1.1 kpc) = 66.4 +- 2.2 Msun/pc^2`: the model's `K_z` must satisfy
  `|K_z - 66.4| <= 2.2` on both footings.
- `LFL1 does not prefer the rival halo`: the model's `V_c(R)` must lie inside the committed LFL1
  Form-B bands at ALL six radii (8.122, 20, 30, 40, 50, 60 kpc) on both footings. The bands are
  `217.6-234.7 / 193.9-204.8 / 184.7-193.8 / 179.4-188.0 / 176.1-184.5 / 173.9-182.1` (canonical)
  and `222.9-240.0 / 200.9-212.0 / 192.1-201.5 / 187.0-195.9 / 183.8-192.4 / 181.6-190.1` (alt).
Controls: the `f = 0` run must reproduce the committed exact-field `K_z = 92.39 / 96.98` and the
committed M1 `68.68 / 69.63` (the latter as the carrier reading, not this lane's model).

### R6 — BBN and Ly-alpha (`QW6_EPOCH_BBN_AUDIT` + Tinker08 machinery)
Frozen line, two clauses:
- `Delta N_eff < 0.1`: in the Action B limit `mu -> infinity` the stiff term
  `(K D/(c mu))^2 a^-6` is identically absent. Must be shown as an exact symbolic zero and as
  `Omega_stiff,0 = 0` exactly, hence `Delta N_eff = 0 < 0.1` on both footings.
  Comparator: the committed constant-`mu` blow-up `Omega_stiff,0 = 6.852053366514e-14`,
  `R(3e8) = 6.697660602640e7`, `Delta N_eff = 4.989224458875e8`, `p_min = 0.6188596588144082`.
- `Ly-alpha flux-power null at z = 3`: the background must be cold at `z >= 3`, quantified as
  (i) the condensate sound speed is zero (no Jeans cutoff above the healing length; the healing
  length must be printed and `k_heal >> 3 h/Mpc`), and (ii) the cosmic mass fraction in
  quasiparticle-dominated halos at `z = 3`, `f_qp,cosmic(z=3) = (1/rho_bar) Int_{M: v_vir > v_c}
  M n(M,z=3) dM` from the record's own Tinker08 mass function (`closure_2026_12_10/
  FDP1_field_depletion_cost/fdp1.py`, read-only), must be `< 1e-2`. Both clauses on both footings
  where footing-dependent.

---

## 3 · The single-`v_c` protocol (frozen)

1. Grid: `v_c = 250, 251, ..., 380` km/s (131 values).
2. **Training gate: R1 only.** For each `v_c`, run R1 and record whether it passes §2 R1 on both
   footings. The training statistic, used only for reporting and for the tie-break, is
   `T(v_c) = max over {footings, h cells, four keys} |Z|` and `max |X-COP mean|/0.05, rms/0.10`.
3. **`v_c*` (frozen, decided before the blind run):**
   - if the passing set `P` is non-empty: `v_c* = min(P)` (the smallest critical velocity the
     training gate actually requires);
   - if `P` is empty: the training gate fails, the word is at best FAIL, and `v_c* = argmin T`
     is used ONLY to grade R2-R6 blind, and reported as such.
4. **Blind grading.** R2-R6 are computed at `v_c*`, with the criteria of §2, and their words are
   issued without further adjustment. No regime may re-tune `v_c`, `mu`, the profile, `R_out`, a
   normalisation or a target.
5. **The structural warning of (M7) is part of the protocol.** If `P = [250, 380]` (R1 passes for
   every allowed `v_c`), the training gate does not select `v_c`; the frozen rule `v_c* = min(P) =
   250 km/s` then applies, and R2-R6 are graded at 250 km/s. The degeneracy is reported as a
   finding, not hidden.
6. **Sensitivity, printed and not gated:** R2-R6 are also evaluated across the whole grid (or a
   stated sub-grid where cost forbids the full one) so the reader can see whether ANY single `v_c`
   in `[250, 380]` would pass all six. If some `v_c` passes all six but `v_c*` does not, that is
   reported as a finding in the REPORT and does not change the word issued at `v_c*`.

---

## 4 · The amount-band diagnostic (frozen, printed not gated)

The split (S) can only redistribute a fixed budget between two profiles. For each regime and each
gated radius the achievable band is `[min_{f in [0,1]} M_dark(<r), max_{f in [0,1]} M_dark(<r)]`.
The lane prints, per regime and radius, the band and the dark mass the frozen datum requires. A
datum outside the band cannot be met by ANY `v_c`, because `f` cannot leave `[0,1]`; that is the
lane's structural kill and is reported with numbers.

---

## 5 · Twins (each must FAIL on content) and controls (each must pass)

Twins, committed under `twins/`:
- **T1 `v_c -> 0`**: `f_norm = 1` everywhere (a pure collisionless isothermal dark sector at every
  scale). Must FAIL R4 (SPARC): adding a full isothermal halo to every galaxy must push the pooled
  rms above `0.0660`. Report the rms.
- **T2 `v_c -> infinity`**: `f_norm = 0` everywhere (pure Form B at every scale). Must FAIL R1
  (G13a): the pure record layout must reproduce `+4.408134 / +4.073681` and therefore `|Z| > 2` on
  `G-OUT-M3`. Report the four keys.
- **T3 `(T/Tc)^(3/2) -> (T/Tc)`**: the Landau exponent replaced by 1. Must change at least one
  regime's word relative to `v_c*`. Report which word changed and by how much.
Additional twins required by the house rules, if a gate is graded with a fitted quantity: the
`f = 1` and `f = 0` ends of (S) are themselves controls (both are exact and must reproduce the
record's own numbers at `f = 0`).

Controls, committed under `twins/controls/`:
- **C1** cluster base reproduction `+4.408134 / +4.073681` and X-COP `+0.0129 / 0.0750`.
- **C2** the `f = 0` wrapper identity (max |dZ| = 0 over the 15 keys, both footings, both h).
- **C3** G11a base `chi2 = 199.11175882823207 / 195.82665415200586` and the `m = 1.0` six rows.
- **C4** SPARC QX8 `0.0540879 / 0.0537180` at `f = 0`.
- **C5** MW exact-field `K_z = 92.39 / 96.98` at `f = 0`, and the committed M1 `68.68 / 69.63`
  reproduced from the committed path.
- **C6** BBN `Omega_stiff,0 = 6.852053366514e-14` and `Delta N_eff = 4.989224458875e8` reproduced
  for finite `mu = 198/Mpc`, and `0` exactly for the Action B limit.

---

## 6 · Words (frozen)

- **PASS** — all six regimes of §2 pass with the ONE `v_c*`: R1 all four keys in both h cells on
  both footings; R2 both clauses; R3 both footings; R4 both footings; R5 both clauses; R6 both
  clauses.
- **PARTIAL** — the model is well defined and at least one regime passes, and the regimes that
  fail are named with their numbers.
- **FAIL** — the single-`v_c` requirement cannot hold: no `v_c` in `[250, 380]` satisfies the
  training gate, or a regime's required dark mass lies outside the achievable band of §4 at every
  `v_c`, or any regime needs a per-family `v_c` (a different `v_c` per family) to pass. A FAIL is a
  deliverable, not a failure of the lane.
- The lane reports, in every case, the per-regime `f_norm` values (clusters, groups, SLACS, MW,
  SPARC, and the z = 3 halos) so the reader can see whether one `v_c` can serve all six.

No gate word is changed. No record file is edited. The parent re-verifies every number.

---

## 7 · What counts as a number

Every number is printed by a committed script of this lane from committed read-only files, or read
from a committed record file named inline with its commit pin in `SOURCES.md`. Scratch lives in
`_scratch/` and is not committed. Absolute repo paths are not committed. Footings are never pooled;
IMFs are never pooled; arms are never pooled.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
