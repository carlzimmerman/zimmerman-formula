# W1 / D01+D02 frozen criteria: Reeb–Morse halo membership and the collision-operator leaf label

**Written and frozen before any graded number was computed in this folder.** Date: 2026-12-30.
Order of work: this page → `d02_casimir_leaf.py` (part a) → `d01_two_halo_3d.py` (part b) →
`RESULT.md`. The sha256 of this file is recorded in every run JSON.

**Information only; adopts nothing; moves no gate word.** κ = ½, 5.41 and L\* FITTED.
Footings canonical (a0 = 9.360324825e-11 m/s²) and alt (1.131203541e-10) are graded apart and
**never pooled**. Cold dark energy is a gravitating field component, never a particle.
No edits outside `hy_41_flash_push/waves/w1_d01_d02/`; repo programs are read only.
All numbers from `python3 -B -W ignore` scripts in this folder.

---

## 0. What is being tested, in one paragraph

`CLO1 §2` proves that no single push-sharing strength `s ∈ [0.2, 0.83]` spares small satellites
and still joins equal halves. `OPEN_DOORS` D01 replaces the strength by a **topological** label:
the connected component of a sublevel set of the combined effective potential (a Reeb-graph leaf),
with a merger being the Morse-fold death of the index-1 neck saddle. D02 replaces the hand-set
halo flag by a **conserved** label of the same kind: the discrete leaf index carried by the
collision invariants of `FTC2 §6`. Both are tested here, on their own pre-registered lines, at
3-D with realistic profiles. Neither is allowed to change a gate word if it passes.

## 1. Definitions fixed by this page (no fitted number anywhere)

- **Gravitational potential of a settled galaxy.** Ordinary matter is a Hernquist sphere
  `M_b(<r) = M_b r²/(r+a)²` with `a = r_half/2.414`; the record's half-mass radii are
  2, 4, 8, 8, 11 kpc for 1e9, 1e10, 6.6e10, 1e11, 3e11 M_sun (`GRH6 §4`).
  The cold charge settles on the law, so the **total** (gravity-only) mass inside `r` is
  `M_tot(<r) = M_b(<r) (1 + a0/g(r))` with `g` the positive root of `g² = g_N (a0 + g)`,
  `g_N = G M_b(<r)/r²`; this is exactly `g_N = g²/(a0+g)`. It is cut at
  `r_edge = 50.09 √(M_b/1e10) kpc` (canonical) / `45.57` (alt) (`NEW_RESULTS` R2), beyond which
  `M_tot` is constant `= (1 + 1/D0) M_b = 14.4878 M_b`, `D0 = 0.0741`, `eps = 0`.
- **Discs.** Miyamoto–Nagai baryons `(M, a, b) = (1e11, 5.7, 0.3) kpc`, with the phantom built
  from the angle-averaged enclosed MN mass. A spherical-host cross-check is run beside it.
- **Cluster.** NFW `M200 = 5e14`, `r200 = 1600 kpc`, `c = 5` (`r_s = 320`), pure gravity:
  clusters are 99.8 % free charge (`FTC2 §7`), so no push there.
- **Satellites.** The record's own 26-row table `_external_data/grh5v/sat_canonical.jsonl`
  (read only): `near` (kpc), `Mc` (M_sun), `re` (kpc), `u0` (km/s). Each is a Hernquist sphere
  `(Mc, re)`; the table's own `vesc` agrees with `√(2 G Mc/re)` (known-answer check KA5).
  Host: 6.6e10 M_sun of ordinary matter (`GRH5`'s satellite host).
- **The leaf label.** For a static potential `Φ` and a bit of energy `E = ½v² + Φ(x)` (plus
  warmth where booked), `ℓ(x,E)` is the index of the connected component of `{Φ < E}`
  containing `x`. `ℓ` is defined with 6-connectivity on the 3-D grid and with exact bisection
  on the 1-D line of centres.
- **The union condition (merger).** One leaf iff no index-1 critical point of `Φ` lies above
  the **shallower** well's bottom: `Φ_s < max(Φ_A(0), Φ_B(0))` in the pair frame. Equivalently
  the neck saddle has annihilated with the lesser minimum (Morse fold). `d_c` is the separation
  at which this happens.
- **The separation condition (satellite).** A bit at the satellite's centre keeps its own leaf
  iff `E_core = ½u0² + Φ_sat(0) + Φ_host(d) < Φ_s`, and its leaf is resolved iff the exact Hill
  radius `r_H = |x_saddle − x_sat|` exceeds the satellite's own scale `re`.

## 2. Case order and pass conditions (pre-registered; **drop at the first failure**)

Cases in the handoff's order (`JOBS.md` Job 1, `OPEN_DOORS` D01). Each case passes only if the
**same** criterion — no per-case parameter, no fitted threshold — returns the handoff's wanted
outcome, and the stated timing/robustness conditions hold.

| # | case | masses / orbits | wanted (`JOBS.md`) | PASS iff |
|---|---|---|---|---|
| C1 | mergers, halves and 0.15 lesser part | (1e11,1e11), (3e11,3e11), (1e11,1.5e10), (3e11,4.5e10) | one halo, on the law | (a) a fold exists at finite `d_c`; (b) `2(a_A+a_B) < d_c < 1 Mpc`; (c) the dissipation needed to reach `d_c` from a 1 Mpc turn-around is ≤ what the meeting law supplies on the way in (§4) |
| C2 | a disc that swallowed a small galaxy | host 1e11 (MN disc), satellite 2.5e10 (`OWH6`: Andromeda, 15 %) | one halo | (a) `d_c > 0`; (b) `d_c ≤` the satellite's own scale + host scale is **not** required — the test is (c) below; (c) the energy that must be dissipated to reach `d_c` within the record's 2 Gyr is ≤ the meeting law's supply at the orbit's mean density |
| C3 | 26 small satellites | record's 26-row table, host 6.6e10 | keep their own | ≥ 25 of 26 have `E_core < Φ_s` **and** `r_H > re`; and no satellite is declared merged |
| C4 | a galaxy on GIC3's six orbits | 3e10 (R_e 3.0) and 1e11 (R_e 5.0) kpc; round 500, 1500→300, 1000→150 kpc; cluster 5e14 | keeps its own | for all six: the inner read (`4/3 R_e` = 4.0 / 6.67 kpc) lies inside `r_H` at **every** orbital phase, and `r_edge` lies outside it — i.e. the criterion predicts inner-kept / outer-lost, as `LTF1` measured (96–101 % inner, 57–84 % outer broken) |

**Robustness clause (FRAGILE, not PASS).** A case whose verdict changes under ±10 % in any
profile scale or ±0.05 dex in any mass is recorded **FRAGILE**, not PASS. A fragile pass does
not authorise the next case.

**Kill line, verbatim from `OPEN_DOORS` D01:** *drop at the first case it fails; if every
local-potential criterion fails either the merger or the visit, write the obstruction as a
theorem with named assumptions.* Two further pre-registered clauses:

- **K-LOC (locality).** The handoff allows a rule to use *"only what a bit sees at its own place:
  the two halos' heights there, its own speed, its partner's."* If the criterion needs the
  **global** neck saddle (a third place), the case verdict still counts, but the result must be
  reported as **NOT-LOCAL**, with the distance from the bit to the saddle. This is a cost, not a
  pass.
- **K-NOVISIT.** A visitor must not be joined: a galaxy with positive total energy in the
  cluster/pair frame must return "keeps its own leaf" for its own bits, and must not be counted
  as a merger. Tested explicitly in C4 with a 600 km/s passage.

## 3. Part (a): D02 invariant, pre-registered tests

The three collision invariants of `FTC2 §6` are
`C0 = ∫(F_c+F_f)`, `C1 = ∫v(F_c+F_f)`, `C2 = ∫[½v² + u − y·1_calm](F_c+F_f)`.
The **leaf charge** is `Q_ℓ = ∫_{ℓ(x,E)=ℓ}(F_c+F_f)`.

| test | PASS condition |
|---|---|
| T1 charge, momentum, energy under touches **and** breakings | relative drift ≤ 1e-11 over 200 collision steps, both signs of `q`, `w_b` both sides |
| T2 entropy direction | `d/dt ∫ F ln F ≤ 0` at every step (the touch operator is dissipative; no equilibrium Maxwellian is claimed) |
| T3 leaf conservation, static potential | **zero** label flips for every bit whose `E < Φ_s` throughout, over 1e5 bit-steps |
| T4 leaf conservation, moving potential | flips occur **only** for bits whose `E` crosses `Φ_s(t)`; the flip count must match the crossing count bit-for-bit (tolerance 0) |
| T5 flatness of the calm-charge potential | `|∇Φ| − a0 E(D) = 0` to ≤ 1e-10 relative at 400 radii inside `r_edge` for every mass and both footings |
| T6 push work vs label | in a static two-halo field the push does work on a calm bit; if a label flip occurs with **no** saddle crossing, the invariant is **INERT** for calm charge — reported as INERT, not PASS |

**Kill line, verbatim from `OPEN_DOORS` D02:** *if the collision operator mixes leaf labels
without a saddle crossing (or if the label cannot be defined locally from the fields), the
invariant does not exist.* T6 is the pre-registered way the invariant can survive the letter of
that line and still be useless; the word **INERT** is reserved for exactly that outcome and must
not be reported as a pass.

## 4. Energy booking (all cases)

Every case carries a ledger in `(km/s)²` per unit mass and in `M_sun (km/s)²` total, with rows:
orbital kinetic, mutual potential, self-energies (initial and final), warmth booked by touches
`Q = q × (relative KE removed)`, work done by the push (zero in the free-charge sector, computed
where calm charge moves), and a residual that must close to ≤ 2 % of the largest term.
**Critical dissipation threshold** for capture at the fold:

    f_req = (E_before − E_fold)/|E_before|,   N_touch = K·200·ρ·t,   f_avail = 1 − exp(−q N_touch),

with `K = 500 cm²/g = 1.04455e-7 kpc²/M_sun`, `q = 0.15`, `ρ` the cold-charge density at the
neck, `t` the crossing time `d/w`. `ρ_crit = −ln(1−f_req)/(q K 200 t)` is reported beside the
model's `ρ` at the neck. The ledger is a two-body + meeting-rate booking, **not** an N-body run;
it says whether the dissipation *can* be supplied, not that it is.

## 5. Known-answer checks (must pass before any graded number)

- **KA1.** Two Plummer spheres `M = 1e11`, `b = 10 kpc`: at `d = 20 kpc` the saddle is at
  `x = 10 kpc` with `Φ_s = −60824.0525 (km/s)²`; at `d = 10 kpc` there is no saddle. Reproduces
  `runs/door01_reeb_smoke.json` (stored smoke test).
- **KA2.** A single settled galaxy returns `|∇Φ| − a0E(D) = 0` (same as T5, used as the gate).
- **KA3.** The collision operator with `q = 0` and `w_b → ∞` leaves `F` unchanged.
- **KA4.** The 3-D grid component counter returns exactly one component for a single spherical
  profile and `N` for `N` disjoint spheres.
- **KA5.** All 26 satellites satisfy `|vesc/√(2 G Mc/re) − 1| < 0.05`.
- **KA6.** NFW `M(<r200) = M200` to 1e-12.

If any known answer fails, no graded word is written.

## 6. What a word may say

A pass says **only** that this geometric label returns the four handoff outcomes on the frozen
profiles; it adopts no rule, gives no force-sharing strength, moves no gate word, and says
nothing about `CLO1`'s two surviving alt sets, `HPS1`'s stripping, `GIC3`'s cluster excess, or
`EVP1`'s parts. A failure says the label route is closed *as frozen here* and names the case.
Neither word is a theory verdict.

Termination line: W1/D01+D02; information only; adopts nothing; moves no gate word;
κ = ½, 5.41 and L\* FITTED; footings never pooled; cold dark energy, never a particle.
