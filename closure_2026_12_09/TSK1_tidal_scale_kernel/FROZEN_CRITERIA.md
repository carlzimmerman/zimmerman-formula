# TSK1 — tidal-scale kernel search: FROZEN CRITERIA

**Frozen 2026-12-09, committed before any search reads a real target.** Lane asked for by Carl in
chat (verbatim answer: "Both"). Information only: adopts nothing, changes no gate word. A hit is a
description of data, not a theory. No network.

## 0. The object and why it is being read

HALI2's only 5/5 screen (`deepseek_push/AGENTS_2026_12_09/HALI2/REPORT.md` §4):

    S(T) = [1 - exp(-|log10(T/T0)/w|^m)] / [1 + (T2/T)^m],   T = 2GM/r^3 (s^-2)
    T0 = 1.9953e-25 s^-2, w = 2.78 dex, m = 15, T2 = 1.2023e-29 s^-2

It is a **4-parameter description adopted by no one** (it fails HALI2's own <= 2-parameter bar).
This lane asks only whether its two scales T0, T2 (and their ratio) are forced combinations of
constants the way a0 = cH0/Z turned out to be, using the original HaliFlow technique
(`project_atomos/notes/ENGINE_REVERSE_ENGINEERING.md`): exhaustive dimension-pruned enumeration over a
small curated alphabet of forced constants → look-elsewhere null → forced-kernel post-mortem
(atomos gates A, B, C).

## 1. Target widths (measured first, `tolerance_scan.py` → `tolerance_scan.json`)

The scan re-scores HALI2's closed form against the five ALT1 anchors (alt1.json bands, margins
0.98/0.02, 4001 points per band on re-verification) over (log10 T0, w, log10 T2) at fixed m.
The anchors are T-only, so both footings give the same ranges.

| m | 5/5 points | log10 T0 | log10 T2 | log10(T0/T2) |
|---|---|---|---|---|
| 15 | 1848 | −24.74 … −24.59 | −28.92 … −28.715 | 3.975 … 4.33 |
| 16 | 9196 | −24.76 … −24.42 | −28.925 … −28.71 | 3.95 … 4.505 |
| 17, 18 (sensitivity, fail HALI2's 0.2-dex floor) | | −24.79 … −24.26 | −28.94 … −28.70 | 3.89 … 4.68 |

**Frozen targets = the profiled 5/5 range over m ∈ {15, 16}** (the family that meets HALI2's
0.2-dex feature floor), w and the other scale free:

| target | log10 interval | width (dex) |
|---|---|---|
| T0 (s^-2) | [−24.76, −24.42] | 0.34 |
| T2 (s^-2) | [−28.925, −28.71] | 0.215 |
| R = T0/T2 (no units) | [3.95, 4.505] | 0.555 |

A value is a **hit** if its log10 lies inside the interval. (Conditional ranges, other numbers held
at the winner, are also written to `tolerance_scan.json` for information; they are not the target.)

## 2. Alphabet (leaves), two tiers, never pooled with each other or across footings

Dimensionful leaves (SI, the record's constant set): G = 6.674e-11, c = 2.998e8,
H0 = 67.4 km/s/Mpc, Ω_Λ = 0.685, ρ_c = 3H0²/(8πG), ρ_DE = Ω_Λ ρ_c, Λ = 8πGρ_DE/c²,
a0 per footing (canonical 9.3603e-11, alt 1.1312e-10 = cH0/Z).

* **Tier CORE**: {G, c, H0, ρ_DE, ρ_c, Λ, a0} — the a0 alphabet (gravity + cosmology only).
* **Tier EXTENDED**: CORE + {ħ, m_p, m_e} — galaxy-independent micro constants. No α, no M_sun,
  no galaxy, cluster or stellar quantity, no fitted number.

Pure-number decorations (geometry only): products of {2, 3, π, Z = √(32π/3)} with integer
exponents (4 = 2², 8π/3 = Z²/4, 4π = 2²π are aliases inside this set).

## 3. Grammar, depth and complexity cap

Product/quotient/power trees reduce exactly to monomials, so the enumeration is over monomials
(exhaustive, not sampled):

* skeleton = Π leaf^e, exponents in steps of **1/2** (covers sqrt and the a0 tree's
  `POW {±1/2, ±1, ±3/2, ±2}`), **Σ|e| ≤ 4** over the dimensionful leaves;
* **dimension filter first**: skeleton dimension must equal the target's
  (s^-2 for T0, T2; none for R) — the a0 engine's `is_acceleration()` step;
* decoration = Π {2, 3, π, Z}^k, integer k, **Σ|k| ≤ 4**;
* complexity C = Σ|e| + Σ|k| ≤ 8.

## 4. Look-elsewhere null (Gate A)

* 600 random target intervals of the **same width** as the real one, centres log-uniform over the
  same decade range: T0, T2 → log10 T ∈ [−33.0, −11.9] (the full ALT1 anchor span, SPARC bottom to
  Solar System top); R → log10 R ∈ [1, 7]. Per footing, per tier.
* For the real target, take the lowest complexity C* among its hits; p_null = fraction of null
  intervals holding ≥ 1 library value of complexity ≤ C*.
* **surplus bits = −log2(p_null × 6)**, multiplicity 6 = 3 targets × 2 tiers (per footing).
  p_null = 0 is floored at 1/600. **Capped** at log2(range / width), the most a value match of that
  width can carry (atomos `_bit_cap`).
* **Gate A passes at ≥ 10 bits** (atomos `PASS_BITS`).

**Pre-registered consequence (stated before the read):** the caps are log2(21.1/0.34) = 5.96,
log2(21.1/0.215) = 6.62 and log2(6/0.555) = 3.43 bits. **No value match at these widths can reach
10 bits, so Gate A cannot pass and CERTIFIED KERNEL is unreachable on this null whatever the search
returns.** The anchors do not pin T0 and T2 tightly enough for the a0 technique to certify a
kernel. The search is still run, because a hit's *structure* (Gates B, C) and the null counts are
information, and because a NO-HIT result is a stronger statement than a cap.

## 5. Gates B and C (atomos `forced_kernel.py`, `interlock.py`), applied to the lowest hits

* **Gate B (forced kernel):** every decoration factor carries a registry provenance (Z: Einstein 8π
  × Friedmann 3; π: measure; 3: Friedmann), leaving **at most one** free O(1) number (a bare power
  of 2 counts as that one free number). All leaves are forced constants by construction.
* **Gate C (interlock, ≥ 2 independent places, not a relabel):** after substituting the forced
  identities (ρ_c = 3H0²/8πG, ρ_DE = Ω_Λρ_c, Λ = 8πGρ_DE/c², the footing's a0), the **same
  skeleton** must hit both T0 and T2 with forced decorations, **or** an R hit must equal the
  quotient of a T0 hit and a T2 hit. A single hit on one scale is a re-description of one number.

## 6. Verdict words (per scale T0, T2, R; per footing; per tier)

* **CERTIFIED KERNEL** — Gates A + B + C all pass.
* **NUMEROLOGY-LEVEL** — ≥ 1 hit inside the interval within the cap, but A, B or C fails.
* **NO KERNEL IN THIS GRAMMAR** — no hit inside the interval within the cap.

Each verdict is reported with its surplus bits, C*, p_null and the lowest hits.

## 7. Controls, run before the real read (`tsk1_kernel.py controls` → `controls.json`)

* **P1 planted a0** (a0 leaf removed, ±5 %, atomos' a0 tolerance, target dimension L T^-2): the
  alt footing must return **cH0/Z** exactly (the √(8π/3) kernel) at C ≤ 4; the canonical footing
  must return **cH0√(ρ_DE/ρ_c)/Z** at C ≤ 5. Fail → the machine is not trusted.
* **P2 planted tidal scale** 4πGρ_DE (= Λc²/2, s^-2) with T0's frozen width: must be in the hit list.
* **S1 scrambled targets**: 20 intervals of T0's width with centres moved 0.5–6 dex from T0
  (seeded), both tiers: **none may reach 10 bits** (the machine must not certify noise).

## 8. Real read

Once, after the controls pass: T0, T2, R on canonical and alt footings, CORE and EXTENDED tiers
(`tsk1_kernel.py real` → `real_read.json`). Then `RESULT.md`. No change to these criteria after
this file is committed; any departure is written as a numbered departure with its reason.
