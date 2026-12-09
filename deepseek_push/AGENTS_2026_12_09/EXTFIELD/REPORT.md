# EXTFIELD: the charge delivered to the third caustic in the actual field, with the host tide

2026-12-09. One run of `extfield.py` (3 s, one thread), plus its MUTATE. Every input is read from a committed
file; nothing was fetched; nothing was downloaded. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m s^-2,
**never pooled**. kappa = 1/2 and 5.41 are FITTED. **Information only. Adopts nothing. Changes no gate word.
G0b stays FAILS.**

This lane takes SWE1's route C2 machinery (`closure_2026_12_08/SWE1_supply_wall_external_field/swe1.py`, sha256
d849e1411c564080…, imported unmodified) and points it at the *third caustic* instead of turnaround. SWE1 showed the
supply wall is a function of the ambient field: gone in 12 of 12 cells at 0.02 a0, still standing at the Milky Way's
field. The brief asks whether the same lever moves the **delivery** shortfall, 0.9-6.8 % (CSD1) of rule 6's charge,
to 100 %.

## 1. The words (as the numbers give them, per footing)

| | canonical | alt |
|---|---|---|
| **W1, at the Milky Way's field** | **DELIVERY NOT MOVED AT THE MILKY WAY'S FIELD** | **DELIVERY NOT MOVED AT THE MILKY WAY'S FIELD** |
| **W2, the field that would be needed** | **100 % NEEDS A FIELD ABOVE EVERY FIELD ON RECORD FOR A HOSTED SYSTEM** | the same word |
| **W3, Pal 4's own caustic** | **100 PER CENT REACHED ONLY AT THE TOP OF BOTH RANGES** (at E_mid it needs R_3 >= 874 pc against the fit's 730) | **100 PER CENT REACHED ONLY AT THE TOP OF BOTH RANGES** (878 pc against 730) |

The one-line answer to the brief's target: **No.** At the Milky Way's own field the delivered fraction is
unchanged to two decimal places (F = 0.99952-0.99999, so 0.90-6.80 % stays 0.90-6.80 %). At Pal 4's field it rises
by at most 1.9× for the record's 12 cells (0.92-12.74 % canonical; 0.92-12.71 % alt) and by 12× for a Pal-4-mass
system (11.0-83.4 % canonical). A field of 0.697-1.913 a0 (canonical) / 0.634-1.739 a0 (alt) is needed to make the
*top* of the CSD1 range 100 %, and 4.767-13.240 / 4.346-12.003 a0 to make the *bottom* of it 100 %. No field on
record for any of these systems is that large: field galaxies are assigned 0.01-0.02 a0 (EFR1) and the largest
hosted field on record is Pal 14's 0.2078 / 0.1811 a0 (PAL1). The only fields on record at or above the
requirement are the Milky Way's disc at 8 kpc (2.20 / 1.82 a0) and Pal 14's pericentre (7.63 / 6.50 a0); in both
the host tide puts the Jacobi radius 12-50 times *inside* R_3, so the third caustic does not exist there.

## 2. What is computed

**The demand.** Rule 6 as adopted (`closure_2026_11_29/OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md`): inside
R_3 the cold component is *the law's own halo, unscaled*. In an ambient field the law's own halo is the QUMOND
enclosed charge of the actual-field reading (decision 2026-11-12, e_N = e²/(1+e)), exactly SWE1's eq. (2):

  Q(<x; e) = (x²/2) ∫_{-1}^{1} [nu(s) − 1] (1/x² − e_N mu) dmu,   s = sqrt(1/x⁴ + e_N² − 2 e_N mu / x²),

in units of M_b, with x = r/r_M, r_M = sqrt(G M_b/a0). This is the flux of (nu−1)g_N through the sphere, i.e. the
law's phantom charge inside x. GAUSS's law makes it exact for the spherical average; it is not an approximation.

**The cells.** HRE1's committed cells (`hre1_numbers.json`), the six k = 3 rows per footing:
x_3 = 6.258-18.881, R_3 = 26.9-167.4 kpc, X_iso(R_3) = 5.778-18.387 M_b. `Q_gauss(x_3, 0)` reproduces HRE1's stored
`Q_k` in all 12 rows to 2.2e-16 (K0b).

**The delivery.** CSD1's measured flow delivers 0.9-6.8 % of the isolated demand (1.7-12 % with a cosmologically
seeded patch; XJ1's dated note of 2026-11-14, 15:31 EST, and the brief's own "1-7 %, 2-12 % seeded"). I hold the
**delivered absolute mass fixed** at f × X_iso(R_3),
f ∈ [0.009, 0.068], and compare it with the in-field demand. The delivered fraction in field e is then

  f_del(e) = f / F(x_3, e),    F(x, e) := Q(<x; e) / X_iso(x)  ≤ 1.

This is the reading **most favourable to the field**: a smaller in-field demand does not shrink the flow. If the
flow itself scaled with the local demand the fraction would be f at every field and the answer would be strictly
negative (limit 2).

**Three delivery readings are carried**: CSD1 0.9-6.8 % (primary), CSD1 seeded 1.7-12 %, TFD3's N-body 15.1-16.5 %
(`direct_summary.json`, a different measurement of the same ratio, the most favourable on record).

**The fields.** The Milky Way's own: G_MW = 1.191e-12 m s^-2 (SWE1, hunt item 81) = 0.012724 / 0.010529 a0. Pal 4's:
PAL1's Hernquist Milky Way (baryons, a_H = 3 kpc, M_b = 4.0 / 6.0 / E_hi × 1e10 Msun) evaluated at R_GC = 104.05 kpc
with the record's own kernel — `pal1.out` prints 0.0747 / 0.0923 / 0.1346 (canonical), 0.0678 / 0.0836 / 0.1178
(alt). This lane reproduces those to 5.0e-4 (K4), 0.092286 against 0.0923.

## 3. Result 1: the 12 cells, at the Milky Way's field and at Pal 4's

Canonical rows; the alt footing's six rows are summarised in the last line (the full 24 rows are in `numbers.json`):

| log M_b | z | x_3 | R_3 [kpc] | X_iso [M_b] | Q(<R_3; e_MW) | F(e_MW) | Q(<R_3; e_P4) | F(e_P4) | delivered at e_MW | delivered at e_P4 |
|---|---|---|---|---|---|---|---|---|---|---|
| 9.40 | 0.0 | 17.178 | 33.2 | 16.685 | 16.677 | 0.999523 | 8.903 | 0.5336 | 0.90-6.80 % | 1.69-12.74 % |
| 10.45 | 0.0 | 11.506 | 74.6 | 11.017 | 11.016 | 0.999903 | 8.687 | 0.7885 | 0.90-6.80 % | 1.14-8.62 % |
| 11.50 | 0.0 | 7.712 | 167.4 | 7.229 | 7.228 | 0.999980 | 6.889 | 0.9530 | 0.90-6.80 % | 0.94-7.14 % |
| 9.40 | 0.3 | 13.924 | 26.9 | 13.433 | 13.430 | 0.999793 | 8.839 | 0.6580 | 0.90-6.80 % | 1.37-10.33 % |
| 10.45 | 0.3 | 9.336 | 60.5 | 8.849 | 8.849 | 0.999957 | 7.980 | 0.9018 | 0.90-6.80 % | 1.00-7.54 % |
| 11.50 | 0.3 | 6.258 | 135.8 | 5.778 | 5.778 | 0.999991 | 5.658 | 0.9792 | 0.90-6.80 % | 0.92-6.94 % |
| **alt** | | 18.881-6.874 | 26.9-167.3 | 6.392-18.387 | 6.392-18.381 | 0.999673-0.999994 | 6.260-9.838 | 0.5350-0.9794 | 0.90-6.80 % | 0.92-12.71 % |

- **At the Milky Way's field the external field does essentially nothing at R_3**: F ≥ 0.99952 on canonical,
  ≥ 0.99967 on alt, in every cell. The in-field demand is 5.778-16.677 / 6.392-18.381 M_b against 5.778-16.685 /
  6.392-18.387 isolated.
- **At Pal 4's field it moves by at most a factor 1.9** in the worst cell (log M_b 9.4, z 0) and by 2 % in the best
  (log M_b 11.5, z 0.3). The delivered 0.90-6.80 % becomes 0.92-12.74 %. Not one cell reaches 100 %.
- **At 0.02 a0, SWE1's field, nothing moves either**: F = 0.9971-0.9999 and the delivered range is 0.90-6.82 %.
- **In M_b, the delivered charge** is f × X_iso(R_3) = 0.052-1.135 M_b over the six cells (canonical: 0.9-6.8 % of
  5.778-16.685) and 0.058-1.250 M_b (alt), against the in-field demand at R_3 of 5.778-16.677 / 6.392-18.381.
- Even at 0.05 a0 — above everything on record for a field galaxy — F is 0.898-0.998 in these cells.
- The supply is not the binding constraint at R_3: the in-field demand is 5.8-16.7 M_b against 59.49 / 59.50.

## 4. Result 2: what field would be needed

e_need(x, f) solves Q(<x; e) = f X_iso(x). Canonical / alt:

| target | e_need over the six k = 3 cells | highest field on record for that class |
|---|---|---|
| f = 16.5 % (TFD3's top) | 0.295-0.823 / 0.268-0.747 a0 | 0.020 (field galaxy) |
| f = 6.8 % (CSD1's top) | 0.697-1.913 / 0.634-1.739 a0 | 0.2078 / 0.1811 (Pal 14, hosted) |
| f = 0.9 % (CSD1's bottom) | 4.767-13.240 / 4.346-12.003 a0 | 0.2078 / 0.1811 |

Even at the most favourable delivery reading on record (TFD3's 16.5 %), **every** cell needs more than the largest
field the record assigns to any hosted system. At CSD1's own top the requirement is 3-9 times Pal 14's E_hi.
**The field needed is not on record for the systems that need the charge.**

The requirement has a closed form. For x_3 ≫ 1/e the whole saturated halo is enclosed, so the condition is
X_tot(e) = f X_iso(x_3), with X_tot(e) = (1+e)(5+3e)/(3e(2+e)) − 1 → 5/(6e) at small e; hence
**e_need ≈ 5/(6 f x_3)**. Checked in the run: e_need·x_3 = 11.92-11.97 against 5/(6×0.068) = 12.25 at f = 6.8 %,
and 81.6-82.9 against 92.6 at f = 0.9 % (the 10 % offset at the bottom is the next term of X_tot). The physical
content: the external *Newtonian* field at R_3 must exceed the galaxy's own by τ = e_N x_3² = 49-88 (f = 6.8 %) or
482-1259 (f = 0.9 %). At the Milky Way's field τ is 0.005-0.047, which is why F = 1 there.

## 5. Result 3: Pal 4's own third caustic

A Pal-4-mass system sits far outside the takeover radius: with R_3 from JDB1's committed fit
(`R_3 = 23 pc (M/1 Msun)^0.336`, reproduced against HRE1's z = 0 cells to 0.54 %, K3), M_b = 1.6 × 1.8382e4 =
2.94e4 Msun gives **R_3 = 730 pc = 110.3 r_M (canonical) / 121.2 r_M (alt)**, against a takeover radius of
1/e = 10.8 r_M at Pal 4's field. There the entire saturated halo is enclosed and F = X_tot(e)/X_iso(R_3):

| field (canonical) | F | delivered, CSD1 | seeded | TFD3 |
|---|---|---|---|---|
| 0.0747 (E_lo) | 0.1009 | 8.9-67.4 % | 16.8-118.9 % | 149.6-163.5 % |
| 0.0923 (E_mid) | 0.0815 | 11.0-83.4 % | 20.8-147.2 % | 185.2-202.4 % |
| 0.1346 (E_hi) | 0.0557 | 16.2-122.1 % | 30.5-215.4 % | 271.1-296.2 % |

Alt: F = 0.1012 / 0.0819 / 0.0580 and delivered 8.9-67.2 / 11.0-83.0 / 15.5-117.3 %.

- So **at Pal 4's own field the 1-7 % does not become 100 % either**: at E_mid it becomes 11.0-83.4 %. 100 % is
  reached only at the top of the CSD1 range *and* at the top of the field bracket (E_hi: 122 %), or, at E_mid, only
  if R_3 is at least 874 / 878 pc instead of 730.
- **R_3(Pal 4) is an extrapolation.** JDB1's fit is anchored on RGK1's grid at log M_b 7-13 and applied here 2.5 dex
  below it. The run carries the sensitivity: R_3 = 100 / 300 / 500 / 730 / 1000 / 1500 pc gives F = 0.607 / 0.200 /
  0.119 / 0.082 / 0.059 / 0.040 and delivered 1.5-11.2 / 4.5-34.1 / 7.5-57.0 / 11.0-83.4 / 15.1-114.4 /
  22.7-171.8 %. At R_3 ≤ 500 pc nothing reaches 100 % at any field in the bracket.
- Fields needed at Pal 4's own caustic: 0.1105 (6.8 %), 0.0629 (12 %), 0.4308 (1.7 %), 0.7956 (0.9 %) — canonical;
  0.1006 / 0.0572 / 0.3928 / 0.7262 alt. Pal 4's own field bracket is 0.0678-0.1346, so it covers the 12 % reading
  and half of the 6.8 % one, and none of the 1.7 % or 0.9 % ones.

## 6. The host tide

r_J is PAL1's own formula, r_J = [G M /(Omega² − dg/dR)]^{1/3} with Omega² = g/R, host = the same Hernquist Milky
Way at the distance that produces the stated field. The reproduction check is exact: Pal 4's r_J comes out
290.48 pc against PAL1's stored 290.48 (2.0e-6), and Pal 14's pericentric r_J 12.076 against 12.076 (8.6e-6).

| system, at its own field (canonical) | r_J | r_J/R_3, baryons | with the law halo | with the in-field halo | field variation across R_3 |
|---|---|---|---|---|---|
| Pal 4 at 0.0923, R_3 730 pc | 290.5 pc | 0.398 | 1.906 | **0.826** | 0.71 % |
| the six cells at 0.0923 | 12.8 / 28.6 / 64.1 kpc | 0.383-0.475 | 0.741-1.133 | **0.729-0.986** | — |

- **The tide is a negligible correction to the field itself**: the ambient field varies by 0.71 % across R_3 at
  Pal 4, so the uniform-field kernel of §2 is safe to far better than the effects computed here. That is the
  quantitative answer to "with the host tide" for the charge integral.
- **But the tide is decisive for the caustic's existence.** At Pal 4's own field the third caustic sits at 2.5×
  the baryonic Jacobi radius; it survives only if the halo's own mass is counted (r_J/R_3 = 1.91 isolated, 0.83
  in-field). This is exactly HSG1 D1's bistability and FCG1's r_own = min(R_3, r_J), and the in-field reading falls
  on the *below-one* side.
- **At the field the delivery would need, the tide is fatal.** e_need(6.8 %) = 0.697-1.913 places the host at
  5.4-14.7 kpc and gives r_J/R_3 = 0.058-0.110 — the galaxy is truncated 9-17 times inside R_3. The Milky Way's
  disc at 8 kpc (2.20 / 1.82 a0, the only field on record above e_need) gives F = 0.020-0.059 / 0.023-0.065, i.e.
  100 % would be reached, with r_J/R_3 = 0.068-0.084. Pal 14 at pericentre reaches 7.63 / 6.50 a0 with
  r_J/R_3 = 0.0193 / 0.0190.

So there is a squeeze, and it is quantitative: **the field that suppresses the demand also truncates the system
below the caustic.** The one system that escapes the squeeze is Pal 4 itself, at the cost of a 2.5-dex
extrapolation of R_3 and a marginal tide.

## 7. Why: the turnaround is 13.4 R_3, and the EFE is an outer-halo effect

In HRE1's cells x_ta / x_3 = 13.4-13.5 in every one of the twelve. The external field switches the law off at the
takeover radius 1/e (in r_M): 78.6 at the Milky Way's field, 10.8 at Pal 4's. So

- at the Milky Way's field the EFE radius sits **4.6-12.6 times outside R_3**, and the charge inside R_3 is
  untouched (F ≥ 0.9995) while the charge at turnaround is cut by 24-72 % (SWE1: 83.6-231.8 → 63.9-65.4 M_b) —
  which is precisely SWE1's result;
- at Pal 4's field the EFE radius is comparable to R_3, so the cut reaches into the caustic but removes at most
  47 % of it for a log M_b 9.4 cell and 2 % for a log M_b 11.5 cell;
- for a Pal-4-mass system R_3 is 10× outside the EFE radius, so the whole halo is capped and 92 % of the demand
  disappears.

The same lever that removes the supply wall (SWE1: W1 depends on the field, all 12 cells MET at 0.02 a0) therefore
cannot remove the delivery shortfall: the supply leg is a statement about the outer halo at x ~ 84-255, the
delivery leg about the inner halo at x = 6.3-18.9, and the EFE only acts outside 1/e = 79 (Milky Way) or 11
(Pal 4). **A field strong enough to matter at R_3 is strong enough to matter at turnaround, where SWE1 already
showed the supply is comfortable — so the shortfall moves from supply to delivery and back, never away.**

## 8. Verdict against named lines

- **G0b (rule 6's charge), route C3, the deciding row.** Its line is delivery: with the law on, a seeded patch turns
  around 2.0 M_b against 5.78-21.41 / 6.39-23.58 M_b needed inside R_k (CSD1, via XJ1's note). This lane computes
  the same demand at R_3 in the actual field: 5.778-16.677 / 6.392-18.381 M_b at the Milky Way's field, i.e. a
  change of ≤0.05 %. **G0b is not moved by the external field; it stays FAILS.** What would move it is a field of
  0.697-1.913 a0 (canonical) for the top of the delivery range, at R_3 *with* a caustic that survives the tide; no
  such system is on record.
- **SWE1's W1/W2 are untouched.** This lane uses SWE1's kernel and its e_MW, and confirms its mechanism at a
  different radius; it changes no word there.
- **EFG1's known answer reproduced independently.** EFG1 (`closure_2026_12_08/EFG1_external_field_on_g11a`) reports
  that at R_set = 51-105 kpc (x_set 7.2-11.3) the law's field is 0.09-0.14 a0, 2-28× g_ext, and the EFE keeps
  98.0-100 % of the phantom for g_ext ≤ 0.05. This lane's cells span x_3 = 6.26-18.88 and give F = 0.9995-0.99999
  at the Milky Way's field and 0.9971-0.9999 at 0.02 — the same statement from the same kernel. The turn-on here is
  the sharper form of it: τ = e_N x_3² ≲ 0.05 at those fields.
- **The Pal 4 row (G6 in RGT1/TWR1) is not touched.** This lane says nothing about Pal 4's dispersion; it says that
  Pal 4's *field* does not deliver rule 6's charge either, and that its caustic is at 0.83 r_J in-field.
- **JCL1's closure statement stands unchanged.** The joint is CLOSED in the member sense: rule 6 is not constructible
  in form B's action family. Nothing here supplies a term; it only measures how far the *environment* moves the
  delivery number, and the answer is: not at any field these systems are on record in.
- **No gate word changes.** W1/W2/W3 above are this lane's readings, not the scorecard's.

## 9. Proven, assumed, and what is not computed

**Proven by computation here** (controls in §10): the enclosed-charge values and F at every field and cell; the
e_need values and the closed form's accuracy; the r_J reproductions of PAL1 (2e-6 and 9e-6); the R_3 fit's
agreement with HRE1 at z = 0 (0.54 %); the PAL1 field reproduction (5.0e-4).

**Assumed, and stated as such:**
1. The demand at R_3 is the law's own halo *with the external field* (the actual-field reading of 2026-11-12), i.e.
   P4R1's unscreened column, not a screened one. Under the other reading — rule 6's "law's own halo" taken as the
   *isolated* law at every field — F ≡ 1, the delivered fraction is f at every field, and the answer to the brief is
   negative a fortiori.
2. The delivered absolute mass is f × X_iso(R_3) and does not change with the field. This is the reading most
   favourable to the field.
3. One uniform field per system; point-mass baryons; QUMOND's field equation as EFG1 graded it (form B's six rules
   state none). The tide enters only through the field's variation across R_3 (0.71 % at Pal 4 — negligible) and
   through r_J.
4. R_3(Pal 4) = 730 pc is JDB1's fit extrapolated 2.5 dex below its grid. The sensitivity in §5 is the honest
   statement.
5. x_3 is HRE1's, computed with no ambient field (SWE1's limit 3 carries over: the caustic radius is not re-solved
   in the field).

**Not computed:** the flow's own rate in the field (route C3's real content); the key (C5) and the switch's cost
(CKC1 U1); a screened law inside R_3 (this lane is the unscreened reading only); any relativistic completion; a
non-spherical or multi-stream caustic; the gas or the stellar response of a hosted system.

## 10. Controls (all PASS; `extfield.out`)

| id | result |
|---|---|
| K0a | PASS: Q(<x_k, 0) against X_iso(x_k) = (sqrt(1+4x²)−1)/2 in all 24 cells, worst 2.2e-16 |
| K0b | PASS: Q(<x_3, 0) against HRE1's stored Q_k in all 12 k=3 cells, worst 2.2e-16 |
| K1 | PASS: the two independent quadratures (Q_gauss and SWE1's literal graded-panel Q_mu) agree at 60 (cell, field) points spanning x 6.26-18.88 and e 0.02-0.5, worst 9.9e-15 |
| K2 | PASS: far field Q(<1e4/e; e) against X_tot(e) at e = 0.05-1.0, worst 4.7e-15 |
| K3 | PASS: JDB1's R_3 fit against HRE1's z = 0 cells, worst 0.54 % (the z = 0.3 cells are 22-24 % below it because the fit is a z = 0 fit; HRE1's stored x_3 is used for the cells, the fit only for Pal 4) |
| K4 | PASS: PAL1's printed x_e reproduced from the Hernquist + record kernel, worst 5.0e-4 (0.092286 against 0.0923) |
| K5 | PASS: a planted field 0.0314 is recovered to 1e-9 |
| K6 | PASS: F nonincreasing in e at every cell over e = 0-3 (needed for the bisections) |
| MUTATE | BITES: with the Newtonian-source reading e_N := e (the reading the 2026-11-12 decision replaced), F(e_MW) falls to 0.413-0.945 and W1 flips to DELIVERY MOVED. The word rests on the actual-field reading |

## 11. Files

`extfield.py`, `extfield.out`, `numbers.json`, `extfield_MUTATE.out`, `numbers_MUTATE.json`, `run_main.log`,
`run_mutate.log`, this file.

Adopts nothing. kappa = 1/2 FITTED. G0b stays FAILS. Footings never pooled.
