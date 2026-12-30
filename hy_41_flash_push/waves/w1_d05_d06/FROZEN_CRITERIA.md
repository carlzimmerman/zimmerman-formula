# FROZEN CRITERIA — wave 1, doors D05 + D06 (EVP1's p7-vs-p6 bottleneck)

Frozen 30 December 2026, before any graded number of this wave was computed.
`hy_41_flash_push/waves/w1_d05_d06/`.
**Information only; adopts nothing; moves no gate word; κ = ½, 5.41 and L\* FITTED;
footings canonical / alt graded apart, never pooled; cold dark energy is a gravitating
field component, never a particle.**

Everything below is a *decision rule fixed in advance*: what is measured, how it is
reduced to one number, and what number closes the door. No threshold in this file is
chosen after seeing the result.

---

## 0. What was already on record when this was frozen (disclosed in full)

* EVP1's own frozen page (`closure_2026_12_28/EVP1_every_part_at_once/FROZEN_CRITERIA.md`):
  a set's miss is its **largest excess over a line** (§ The search); 20,000 random sets per
  footing then a local search; the nine computed rows are p1, p2, p3, p4, p5, p6, p7, p8, p19.
* The saved 20,000-set matrices `_external_data/evp1/search_{canonical,alt}.npz` (U: unit-cube
  points, V: coarse grades) and the saved parameter sets in `evp1_search_*.json`,
  `evp1_second_look_*.json`.
* The 30 Dec audit (`astra_63_push/framework_audit_2026_12_30/README.md` §1): the restarted
  subset search discards feasible points already saved, and ranks by a capped sum instead of
  the frozen page's worst excess; the two saved sets regrade to p7 = 9.65168 / 9.49585
  (canonical) and 8.8233 / 8.5111 (alt) with every other computed row met.
* R1 (`hy_41_flash_push/NEW_RESULTS.md`): min max(p7, p_k) is 1.547 / 1.486 for p7 vs p6, and
  ≤ 1.221 for every other partner; 313 / 369 sets meet every part except p7; minimax worst
  1.5503 / 1.5193 in the coarse grades.
* ENV2 (`closure_2026_12_22/ENV2_are_the_gate_lenses_alone/COMPARISON.md`): 81–85 of 100
  "isolated" lenses have a neighbour ≥ 0.1 M\* within 3 Mpc and 500 km/s; the gate list
  0.81, matched galaxies 0.90, second program 0.811/0.845.
* WLS1 (`closure_2026_12_23/WLS1_where_light_stops/RESULT.md`): far/near = 0.37 ± 0.10
  (canonical) / 0.37 ± 0.10 (alt) for lone star-forming galaxies; with company left in,
  0.77 ± 0.07.
* EVP1 `RESULT.md` line 64: *"No forecast here, for any theory, has neighbours in it."*

**Diagnostic identity seen before freezing** (deterministic, no new measurement): `L.RESP[f]`
decomposes *exactly* into three blocks built from the record's own `response.npz`
— a lens block (`WL[k,b]·L15`), a neighbour block (`NBA`), and a host block (`HOST[b]` in
block b) — with `max|Σ − L.RESP| = 0.0`, and the rebuild reproduces `E.light` to 3e−14.
In that decomposition the neighbour block is a *small negative* correction at the outer
rings. This is a property of the record's stored matrix, not a graded result; it is named
here so the reader knows the model already carries a neighbour term of some sign and size.

---

## 1. D06 — corrected minimax / carry-forward search

### 1.1 Space and grader (unchanged from EVP1)
* The declared 10-parameter unit cube and `unpack()` of `evp1.py` (`X0, a, b, s0, k, p, w, q,
  reads, lim`), identical for both footings.
* Grader: `evp1_lib.grade(P, foot)` at **full resolution** (`sl=slice(None)`, `tab=None`,
  `sky=None`) — the record's grader, read only, no substitutions.
* Row vector **m** = (p1, p2, p3, p4, p5, p6, p7, p8, p19) / (their lines).
* **Miss** W(P) = max_k m_k (the frozen page's "largest excess over a line").
* **Feasible** = W ≤ 1 (all nine rows met). p1b is *not* one of the nine; it is reported
  beside them as in EVP1.

### 1.2 Carry-forward rule (the repair of the audit's defect)
The graded set S is the *union*, never a restart:
(i) all 20,000 saved random points per footing; (ii) every parameter set saved in
`evp1_search_{foot}.json` and `evp1_second_look_{foot}.json`; (iii) every point the new
minimax local searches keep. **Every element of S is regraded on the full nine-row grid**
and stays in S. No point that is feasible by the coarse grade is dropped for any reason.

### 1.3 Minimax local search (the repair of the ranking defect)
Pattern search on the unit cube with objective W(P) itself — never a capped sum, never a
count of misses, never a cost. Starts: the 12 lowest-W members of S plus every saved set.
Step schedule 0.18 halving to 0.005 after 8 consecutive failures, 10% of coordinates
perturbed per step, budget 4,000 full grades per start-block per footing, fixed RNG seeds
(20261230 + footing index). Two independent seeds are run; the better W is reported and both
are carried forward.

### 1.4 Pareto frontier
Over all of S: a point **dominates** another when it is ≤ on all nine m_k and < on at least
one. The **Pareto frontier** is the set of non-dominated points. Reported: its size, its
minima per row, and the **marginal two-row frontiers** min_P max(m_7, m_k) for every k ≠ 7,
and min_P max(m_6, m_k) for every k ≠ 6 (because p7–p6 is the record's tightest pair).

### 1.5 Kill / verdict lines (D06)
* If some member of S has W ≤ 1 → **a set passes all nine computed rows** (report it;
  EVP1's word would move only by adoption, which this wave does not do).
* If no member has W ≤ 1 → report the exact W_min and the exact words
  **"no solution found within this search"** — a search result, **not** a proof that the
  space is empty.
* D06's repair is judged by whether the corrected objective and full carry-forward change
  EVP1's conclusion. The comparison number is fixed in advance: the coarse minimax already
  on record, **1.5503 / 1.5193**. A full-grade W_min at or above that leaves the conclusion
  standing; below it, the search finds a better set but the door's word is decided by the
  feasibility test above.
* Then repeat the whole search with the D05 pair term switched on (§2.6) and report W_min
  again, same rule.

---

## 2. D05 — the environmental pair term

### 2.1 Target (fixed)
The two saved sets per footing that meet every computed row except p7, i.e. the audit's
numbers p7 = **9.6517** and **9.4958** (canonical), **8.8233** and **8.5111** (alt),
reproduced by our own regrade before any pair term is applied. Any pair term is judged on
its ability to remove *that* excess.

### 2.2 The excess, in one number
With r = (DK − m)[IX], χ²₀ = rᵀ·PK·r, and line L = 73.68:
* **PK-norm distance** D = √χ²; **required reduction** R_req = √χ²₀ − √L.
* For an added pair signal **δm** (a 60-vector of ΔΣ in M☉/pc², IX-restricted by PK):
  χ²(δ) = (r − δm)ᵀ·PK·(r − δm); **supplied reduction** S = √χ²₀ − √χ²(δ);
  **supplied fraction** φ = S / R_req.
* φ ≥ 1 means the pair term alone brings p7 to its line. Negative S is reported as negative.

### 2.3 The pair term, built only from data on record
Source: the ENV2 catalogue as stored on this machine,
`closure_2026_12_22/ENV3_the_list_played_in_a_made_sky/cache/env2/pool.npz`
(1,239,422 rows: `ra, dec, zp, zs, lm, lms, r, masked, V, G, patch, ok …`), which is the
catalogue ENV2's counts were made from. Lenses = the gate list exactly as `env2_count.py`
selects it; neighbours by ENV2's frozen cut: **Δv < 500 km/s**, **M\* ≥ 0.1 M\*_lens**,
**transverse separation < 3 Mpc at the lens redshift**. Control C1 below must reproduce
ENV2's 0.81 on the gate list before any pair term is used.

Geometry: each neighbour is a **point mass at its projected separation** (a delta in the
enclosed-mass array, carried through the record's own lens kernel `L15` inside `L.RESP[f]`,
i.e. "convolved with EVP1's response matrix"). No new shape parameter is introduced. The
point-mass approximation is disclosed as such; a δm that fails its 1/3 test at the
point-mass level cannot be rescued by a smoother neighbour profile at the same mass
(softening moves mass outward, lowering the ΔΣ inside R_p).

Neighbour mass, four variants; the **verdict uses the maximum over N1–N3** (the
self-consistent ones); N4 is quoted and is *not* used for the verdict:
* **N1 catalogue alone** — M_n = M\*_n (the only mass the catalogue stores). Hard floor.
* **N2 ordinary mass** — M_n = M\*_n / s(M_n) with EVP1's own `share()` (stars + gas).
* **N3 the same rule as the lens** — M_n(≤R_p) = M_ord,n + `extra`(M_ord,n, R_p, P), i.e.
  the graded set's own mass model for the neighbour at that separation. This is the largest
  pair term a self-consistent reading can produce: it introduces no number not already in P.
* **N4 unbounded law halo for neighbours** — N3 with X0 = ∞. Diagnostic only, because the
  same reading unbinds the *lens* too, and then the lens's own signal overshoots p7
  (EVP1's own law-alone p7 = 127.0 / 95.1 on record). Quoted so the reader can see the
  ceiling that even an inconsistent generosity would reach.

Averaging: per-lens average over the catalogue's lenses in the same four lens-mass bins as
the G11a stack (`LB = 8.5, 10.3, 10.6, 10.8, 11.0` on log M\*), added to the corresponding
15-ring block of the 60-ring vector. The kernel `L15` is common to all four blocks
(verified: the lens block summed over mass bins equals `L15` tiled to machine zero).

### 2.4 The p6 side (must not break)
p6 uses the *lone*-galaxy stack (`lone()`, the record's `RE` responses on the 23 `EDGE`
radii, 7 lens mass bins). The same catalogue pair term is carried through the same `RE`
matrices in the same mass-normalised units `δadd / NODE`, with the WLS1 isolation rule's
allowance applied (the rule excludes a bright neighbour only within **300 kpc**, so pair
members with R_p < 300 kpc are dropped for this stack; the 0.3–3 Mpc members are kept —
this is the worst case for p6, since the lone sample is *not* additionally protected beyond
300 kpc by anything on record).
* p6 is recomputed exactly as `evp1_lib.grade` does: Q from the new near/far heights,
  zs = (far_obs − Q·near_obs)/√(c11 − 2Q·c01 + Q²·c00 + SYS²), p6 = |zs|/2, line 2.
* Report: p6 before and after; the **largest multiplicative amplitude A_max** on the pair
  term that keeps p6 ≤ 1; and, for the amplitude that would be needed to reach φ = 1/3 on
  p7, whether A_needed > A_max.

### 2.5 Kill line (D05, as pre-registered in `OPEN_DOORS.md`)
**Neighbour term < 1/3 of the required p7 excess on both footings, or breaks p6 → door
closed.** Operationally: if max_{N1..N3} φ < 1/3 on **both** footings, or if the amplitude
needed for φ = 1/3 drives p6 > 1 on either footing, the door is closed and the far-light
failure is recorded as intrinsic to the law at these rules.

### 2.6 The joint search (D06's second half)
Repeat §1.2–1.4 with the nine-row vector recomputed with the N3 pair term applied to p5,
p6 and p7. Report W_min, the feasible count and the same Pareto frontier. The kill lines of
§1.5 apply unchanged.

---

## 3. Controls, all of which must pass before any number in §2 is used

* **C1** reproduce ENV2's gate-list neighbour share 0.81 (±0.01) with our own tree — else
  the catalogue handling is wrong and no pair term is reported.
* **C2** the decomposition Σ(lens + neighbour + host blocks) = `L.RESP[f]` to < 1e−12, and
  the rebuilt model = `E.light` to < 1e−10 for both saved sets on both footings.
* **C3** the point-mass kernel: a 1e10 M☉ delta at the first radial node must return
  M/(πR²) in M☉/pc² to 1e−6 relative at every ring (unit calibration of `L15`).
* **C4** the pair term must vanish when the neighbour list is emptied and must scale
  linearly in the neighbour masses (linearity of the convolution).
* **C5** regrade p7 for the four target sets to the recorded 9.6517 / 9.4958 / 8.8233 /
  8.5111 (±1e−3), and the law-alone p7 to EVP1's stored 127.0 / 95.1.
* **C6** the minimax regrade of the audit's two saved sets must reproduce their recorded
  per-row values (p4 = 0.9785/0.9680, p8 = 0.9367/0.9123, p1b = 1.0000).

**If a control fails, the affected number is not reported and the door reads
"not settled here".**

---

## 4. Missing data — stated in advance, so it cannot be used after the fact
The catalogue stores **stellar** masses only (`lm`, `lms`), magnitudes, photometric and
spectroscopic redshifts, flags. It does **not** store: total (lensing) masses; gas masses
separately; line-of-sight distances (only Δv); neighbour halo concentrations; source
redshift distributions per neighbour. Consequently every neighbour mass used here is either
the catalogue's own stellar mass (N1) or a theory substitute built from the graded set's own
rule (N2–N4). The bound this supports is stated as: *from the catalogue alone* (N1) and
*from the most generous self-consistent reading of the same rules* (N3), and the gap between
them is exactly the missing quantity, named.

Termination line: wave 1 D05+D06 criteria; information only; adopts nothing; moves no gate
word; κ = ½, 5.41 and L\* FITTED; footings never pooled.
