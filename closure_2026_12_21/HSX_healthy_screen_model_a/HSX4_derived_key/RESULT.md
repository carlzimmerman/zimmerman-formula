# HSX4 RESULT: can model A's external-field key be derived from fields already in the action?

**Lane word: CONDITIONAL. The key can be derived.** Read it off the clock's own acceleration, smoothed by the filter at its
long length (K-a2). That reproduces model A's static lines on both footings. It adds no field and no mode, and it uses one
fitted number fewer than model A (3 instead of 4). Its own variation stays small on every curved background computed.
**The condition** is the same one model A already has: some cure for SFR1's growth must exist. The only cure on record is
SHO30's lambda K^2 with the cold dark energy carried apart, and that cure fails G10a, G11a, G13a and G14. A derived key
changes none of those four failures, and it does not touch SFR1's growth.

Information only. No gate word moves and nothing is adopted. kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled
(canonical / alt). No dark-matter particle is used; the one candidate with quanta (K-c, propagating) is flagged and fails anyway.
Not blind: SHO25, SHO30 and SHO31 were known (CANDIDATES.md, committed alone as a41eae81bc).

## 1. The candidates and their words

| id | key | word (canonical / alt) | derived? | fitted or chosen numbers per footing |
|---|---|---|---|---|
| C0 (control) | Newtonian field, no smoothing | NO-GO / NO-GO | yes (drops 1 kpc) | 3, but no X_c works |
| K-a0 | clock acceleration \|A\|, no smoothing | NO-GO / NO-GO | yes | 3, but no X_c works |
| K-a1 | \|A\| smoothed by the filter's own length (self-consistent) | NOT EVALUABLE / NOT EVALUABLE | yes | 3 |
| **K-a2** | **\|A\| smoothed at the filter's long length l_hi** | **CONDITIONAL / CONDITIONAL** | **yes** | **3 (l_lo, l_hi, X_c; all FITTED)** |
| K-b | matter metric g + B u u | NO-GO / NO-GO | (no key results) | - |
| K-c | massive auxiliary psi (Yukawa), as a propagating field | NO-GO / NO-GO | no (adds m and eps) | 5 |
| K-c | the same psi with no time derivative | NOT EVALUABLE / NOT EVALUABLE | no | 5 |

Model A carries 4 (three FITTED, plus the 1 kpc CHOSEN). Form B carries 3 (kappa, 5.41, L*).

## 2. Why the raw keys fail (C0, K-a0)

- A key with no smoothing sees the Sun's own field. That field cancels the external one at a saddle 7.1 / 7.4 kAU from the
  Sun (Newtonian key), or 5.8 kAU (clock key). There the key is exactly 0, so the length jumps towards 30 pc.
- **No X_c works.** The frozen rule asks the Sun's length to move by less than 0.1 per cent and Pal 4's switch to be open. With
  the key reaching 0 near the Sun, the first part forces X_c = 0, which closes Pal 4.
- **Health fails.** The key's own second variation R reaches -4.0e6 / -2.8e6 (C0) and -4.0e5 / -2.7e5 (K-a0) around the saddle.
  For a key read off the khronon, any R < 0 gives a ghost at short waves, because the filter term falls as F^2 and R does not
  (Lean `raw_key_ghost`). For a key read off the lapse, 1 + R < 0 flips the acceleration sector.
- **The frozen control passes.** The unsmoothed key brings back A2's extra pull. In the first-order bracket: 620 / 1390 times
  Park's Q2 line, and 450 / 1000 times Saturn's line. **The size is not pinned down.** The length changes by up to 7.8e5 in its
  square inside the saddle region, so first order is not valid there. The saturated bracket gives only 0.025 / 0.051 of Park's
  line. Both brackets are printed; the four orders of magnitude between them are not resolved here.
- **Code control.** The integral of s l^2 matches SHO25's energy route for the Sun, 1.027 / 1.035. For Pal 4 (a Plummer
  sphere, against the same route) it is 1.035 / 1.035.

Class covered by the NO-GO: any key read locally, with no smoothing, off the Newtonian field or the clock's acceleration, with
model A's switch (l_hi / l_lo about 900).

## 3. K-a2, the derived key that works

**The key.** X = |grad K[l_hi] Phi| / a0. It is the total field (Newton plus phantom), because c^2 A = grad Phi in the static
limit. It is smoothed by the filter's own operator at 30 pc, so the 1 kpc of model A drops out.

| point | key, canonical | key, alt |
|---|---|---|
| Sun at 1.778e-10 | 1.900 | 1.572 |
| Sun at 2.32e-10 | 2.479 | 2.051 |
| binaries at 1.90e-10 (own field smoothed away) | 2.030 | 1.680 |
| Pal 4, P4R1's three fields, own field included | 0.075 to 0.154 | 0.068 to 0.135 |
| web | 0 (free-falling clock) or 0.010 (clock at rest) | 0 or 0.008 |

**X_c by the frozen rule.** The window is EMPTY on both footings: the Sun allows X_c up to 0.427 / 0.354, while Pal 4 asks for
at least 0.473 / 0.416. The key now reads the total field, and in Pal 4's weak field that is about 12 times the Newtonian one.
So the Sun's key is 12.4 / 11.7 times Pal 4's worst here, against about 80 for model A's Newtonian key (SHO25: 1.244 against 0.016). Following the rule,
X_c = 0.427 / 0.354 and l_hi is refitted to 32.0 / 32.3 pc. **Both are FITTED.**

**Static lines.**

| line | canonical | alt | model A (SHO25 / SHO31) |
|---|---|---|---|
| length at the Sun, kAU | 6.98594 | 7.24236 | 6.978 / 7.234 |
| G1 Q2 at 1.778e-10 (line 5.2e-27 s^-2) | 1.685e-27 | 1.770e-27 | 1.690e-27 / 1.775e-27 |
| G3 Saturn / Mars, part of the line | 0.898 / 0.704 | 0.985 / 0.772 | 0.902 / 0.988 (Saturn) |
| G2 boost shift per pair at 1.90e-10 | 2.2e-5 | 2.8e-5 | (line 1e-3; SHO31's values carry: 1.1631 / 1.1672, 1.2194 / 1.1975) |
| G6 central, both brackets | Delta +1.27 to +1.31, p 0.100 to 0.102 | +1.41 to +1.46, p 0.090 to 0.093 | +1.42, 0.092 / +1.59, 0.082 |
| G6 corner; cells rejecting | Delta -0.34; 0 / 14 | -0.38 to -0.39; 0 / 14 | -0.36 / -0.41; 0 / 14 |
| G6 length in Pal 4 | 28.3 to 31.5 pc | 28.1 to 31.7 pc | 29.7 to 30.0 |
| G10a | carried: every length lies at or below 33 pc, and SHO25 passes up to 100 pc | carried | 0.0567 / 0.0563 |
| A2's extra pull at the Sun | Q2 at most 1e-13 of Park's line | 1.2e-13 | 1e-16 (1 kpc) |

SHO31's caveats on G2 carry unchanged: the fields 1.778 / 1.90 / 2.32e-10 and the narrow strip of near lengths.

**Health at linear order.**
- **No new field, no new mode.** A = grad ln N and the filter act on the clock's leaves, and neither has a time derivative
  (SFR1 D3 carries). H3 carries (criterion B).
- **The key's own variation (SHO30's open item):**
  - On a uniform field s = 0, and only a cross term is left. It is never negative (Lean `cross_nonneg`), at most 6e-3.
  - On curved backgrounds R lies between -0.088 and +0.088 at the Sun (1.778, 1.90, 2.32e-10; this is a local bound that the
    30 pc smoothing only lowers). At Pal 4 it lies between -7.6e-5 and +3.8e-3.
  - The acceleration sector stays positive, 1 + R > 0 (Lean `lapse_key_ok`).
- **The same item for model A itself:** its 1 kpc key gives |R| <= 6e-6 at Pal 4 and <= 1e-19 at the Sun. It is negligible.
- **Moving bodies** (SHO30's response, its lambda): the key shifts by 9 per cent at 600 km/s and by 7 per cent at 3000 km/s.
  The length squared moves by at most 1.2 per cent, which is invisible on G10a.
- **What it does not change:**
  - SFR1's growth. The clock's charge under the filter is untouched by where the key comes from.
  - SHO30's four failures. On the web the length is l_hi with either key (A = 0 or the web's field, both far below X_c), so
    G14 is as SHO30 found it. G10a, G11a and G13a come from the double count of the cold component, which the key does not see.

## 4. The other candidates

- **K-a1** (smoothed by its own length, self-consistently):
  - No saddle near the Sun: the key runs from 1.62 to 2.18 / 1.36 to 1.79.
  - G1 is 1.685e-27 / 1.769e-27; Saturn is 0.898 / 0.984; G6 passes in both brackets; R >= -1e-4.
  - **Not decided:**
    - Near a 2.5 Msun binary the key dips to 1.33 / 1.14, and the length there rises to 11.0 / 9.6 kAU. With that length used
      everywhere, the boost would shift by 0.15 / 0.12. A solver with a length that varies in space was not written, so G2 is open.
    - The fixed point is not unique for NGC 2419 at P4R1's E_lo field: 13.9 pc or 5.1 pc on canonical (2 of 366 cases).
- **K-b** (matter metric g + B u u): it cannot make a length switch. On the clock's leaves u.v = 0, so g~ equals g there
  (sympy; Lean `leaf_metric`). The leaf metric, the leaf Laplacian and the filter are unchanged whatever B is. Its only static
  effect is an extra potential c^2 B / 2, which is a different screen, not model A. GW170817 also limits |B| to about 1.4e-15
  along the path. Class: any B times u u, with u the unit clock.
- **K-c** (psi with (lap - m^2) psi = -m^2 phi_N, coupled with strength eps^2):
  - Its static numbers equal model A's for 1/m from 0.1 to 3 kpc. The Sun's own psi-field is 7e-10 a0 at 1 kpc.
  - It adds two numbers (m, eps), so it is NOT DERIVED.
  - Inside psi's own sector the key is local. Its R (-5.3e-3 to +8.4e-2 at Pal 4) competes with psi's stiffness eps^2.
  - Above 1/m, Newton's constant moves by the fraction eps^2. The 2 per cent growth line allows eps^2 <= 5.7e-3
    (a matter-era estimate).
  - Propagating psi (standard signs): it needs eps^2 >= 0.084 / 0.063. The window is closed: **NO-GO**. Its quanta would have
    6.4e-27 eV (at 1/m = 1 kpc), which is flagged for Carl's ruling, but that ruling is moot here.
  - psi as a constraint: it needs eps^2 >= 5.2e-3 / 4.0e-3, against 5.7e-3. The window is open by a factor of 1.09 / 1.44, with
    Pal 4 the only system computed: **NOT EVALUABLE**.

## 5. Not computed

- The static law of the raw keys with the length jumping in the saddle region (only A2's source term was bracketed).
- G2 for K-a1 with a length that varies in space.
- The pooled G2 estimator for any key. It was carried through the boost shift (< 1e-3), as SHO25 did.
- K-c's eps^2 need beyond Pal 4, and a real growth calculation for its upper bound.
- The other weak-field clusters and the smallest dwarfs under the new key (HSX5's ground).
- Non-linear stability, strong coupling, the CMB and binary pulsars.
- SFR1's negative charge recomputed with the new key (carried; the key does not enter it).

s(x) uses the uniform length each system has in model A (first order). The saturated bracket is a heuristic, fixed in
CANDIDATES before any number.

## 6. Files, checks, Lean

| file | what it holds |
|---|---|
| `CANDIDATES.md` | candidates and rules, committed alone (a41eae81bc) |
| `hsx4_field.py`, `hsx4_field.out`, `hsx4_field.json` | s(x) on 3D FFT grids (Sun at three fields, Pal 4), A2 brackets, R tables. 5 PASS, 0 FAIL, 2.8 GB, 69 s |
| `hsx4.py`, `hsx4.out` | keys, X_c rule, G1 / G2 / G3 / G6 / G10a, A2 summary, health, K-b, K-c, moving bodies, words. 0 FAIL, exit 0 |
| `hsx4_MUTATE.out` | `MUTATE=1`: K-a2's smoothing removed. Its word turns NO-GO (R -4e5), 3 FAIL, exit 1 |
| `HSX4.lean`, `compile.txt` | 11 theorems, exit 0, axioms propext / Classical.choice / Quot.sound only |
| `HSX4_MUTATE.lean`, `compile_MUTATE.txt` | 11 altered copies, all 11 fail, exit 1 |
| `DEPARTURES.md` | departures from CANDIDATES and the frozen file |
