# G10C_KEY (2026-12-09): no <= 2-parameter key reconciles the 105 with SPARC

**Lane word: NO-GO (canonical), NO-GO (alt).** No key built from gas fraction, specific angular
momentum, baryonic surface density, or a dimensionless combination of them both suppresses the
law's boost in the 105 HUDs and leaves SPARC where the record has it.

The qualifier the word carries, stated up front: **one** member of the scan (the dimensionless
`f_gas/Sigma_b`) does reach the line while keeping all four graded SPARC medians, but only as a
step of width 0.0229 dex - 6 % of its own measurement error, i.e. not a measurement of that
quantity - and it displaces 19 of 153 SPARC rows by more than 0.10 dex and injects 0.21 dex of
rms into a sample graded at 0.0563. On the record's median statistics alone that is a near-miss;
on the distribution, on measurability and on G10a it is a fail. Both readings are given with
their numbers, and the word is the second.

TEST lane, candidate only. **G10c's word is untouched: it remains FAILS / FAILS.** No gate word
changes here. Adopts nothing. kappa = 1/2 and 5.41 FITTED; not theory closed. Footings canonical /
alt, never pooled. No download; every input is a committed lane read-only.

Run: `python3 -B g10c_key.py` (about 11 s) and `python3 -B g10c_key.py --mutate`.
Outputs: `g10c_key.out`, `g10c_key_MUTATE.out`, `numbers.json`.
Files: `g10c_key.py` (the lane), `keydata.py` (UDP1's HUD and SPARC loaders, copied row for row).

---

## 0. The question, and the answer in one table

The 105 HUDs read **-0.647 / -0.686** dex against a -0.10 line. G10C_BIAS closed the inclination
channel (+0.030 dex at most). This lane asks whether a **key** can do the work:

  g_obs = g_bar [ 1 + S(key) ( nu(g_bar/a0) - 1 ) ],   S in [0,1].

| test | result | reading |
|---|---|---|
| are the 105 distinguishable from SPARC in any candidate key? | AUC 0.52-0.74 against the **binding** subsample (i60 & faintest quartile, n 17); 0.74-0.93 against SPARC as a whole | the 105 separate from SPARC *on average*, but not from the faint gas-rich quartile that carries the -0.068 |
| what does a monotone key owe, by construction? | to move 53 of the 105 it must also suppress **2-5 of the 17** faint-quartile rows and **2-12 of the 31** gas-rich rows; to move all 105 it suppresses 12-15 of 17 and 22-27 of 31 | the collateral is a property of the samples, not of the function |
| the ceiling of the whole family under the record's own four SPARC medians | 5 of 7 keys buy **at most 0.023 dex of the 0.547** (-0.62 to -0.65, i.e. the baseline). `f_gas` buys 0.46 and still misses (-0.19). One key reaches the line | only `f_gas/Sigma_b` reaches -0.10 |
| what does that one cost? | it keeps all four SPARC medians only as a step of width **0.0229 dex**, 6 % of its own measurement error, and then displaces **19 of 153** SPARC rows by >0.10 dex (**8 of 17** in the faint quartile, max 0.77), rms **0.208-0.218** dex | the SPARC *median* survives; the SPARC *sample* does not |
| the same key at the sharpest transition the data resolve (0.36 dex) | 105 -> **-0.0996**; faint quartile -0.068 -> **+0.0323** against a CI bound of **+0.0320** (over by 3e-4); gas-rich +0.017 -> **+0.056**; 19/153 rows displaced, rms 0.168 | it reaches the line and lands exactly on the faint quartile's CI edge; what it cannot do is leave SPARC a sample (G10a) |
| the 105's own edge-on fifth | -0.664 -> **-0.040** | a key has no trouble here: it is object-keyed, not inclination-keyed. The edge-on test is not the obstacle to a key; SPARC is |

**Answer to the brief's two questions.** (i) The 105 needs **0.547 / 0.586 dex**. (ii) At the only
sharpness where a key reaches the line, the faint quartile's *median* survives (to +0.0323 against
a CI bound of +0.0320 - it is 0.0003 dex outside) but **8 of its 17 rows are displaced by more than
0.10 dex** and the sample takes **0.168-0.208 dex** of injected rms against a graded rms of 0.0563
(line 0.0660). The keys that are smooth enough to be a measurement do not reach the line at all:
their SPARC faint quartile moves to **+0.19 to +0.68**.

---

## 1. The form tested, and why the family covers every 2-parameter key

S(u) = 1 / (1 + exp(p (u - u0))),  u = log10(key),  p >= 0,  two parameters (u0, p).

* It is in [0,1] and monotone, so it satisfies the brief's form.
* p -> infinity is a **hard threshold**. The family therefore *contains every step function* that
  any other two-parameter key could draw, as its boundary. A key with a transition wider than
  4.394/p is a member at smaller p; one narrower is a member at larger p. Nothing is excluded by
  the choice of functional form.
* **A uniform rescaling of the key is absorbed by u0.** Only the *ordering* of the two samples
  matters, which is why the radius convention (r_half vs 3 r_half) is exactly invariant in
  section 4b. Any criticism of the normalisation of Sigma_b or j_b is therefore empty; the lane's
  conclusion can only be moved by reordering the samples.

Three ways to read "a key works" are declared before the numbers:

* **W1** the 105 median reaches the -0.10 line;
* **W2** SPARC's four graded medians (all, i >= 60, i >= 60 & faint quartile, i >= 60 & gas-rich)
  stay inside their record CIs;
* **W3** the induced displacement's rms over SPARC is <= **0.034 dex** = sqrt(0.0660^2 - 0.0563^2),
  i.e. the key can be added in quadrature to the record's G10a rms and stay inside the G10a line.
  This is an estimate, not a re-grade: the chain's own outer-three-radius rms is 0.1399, a
  different statistic. W3 is reported separately from W1+W2 so a reader can reject it and still
  see the answer.

---

## 2. Baselines on the committed chains, before any key

| chain | canonical | alt | record |
|---|---|---|---|
| 105 HUDs (HIW1 central, row by row) | **-0.6466** | **-0.6862** | -0.647 / -0.686 |
| 105, b/a < 0.5 fifth (Durbala chain, n 23, median i 78.1) | **-0.6640** | -0.7030 | -0.664, n 23 |
| SPARC all Q<3 i>=30 (n 153) | **-0.0031** | -0.0404 | -0.003 |
| SPARC i >= 60 (n 87) | **+0.0171** | -0.0183 | +0.017 |
| SPARC i >= 60 & faint quartile (n 17) | **-0.0685** | -0.1057 | -0.068 |
| SPARC i >= 60 & gas-rich (n 31) | **+0.0171** | -0.0192 | +0.017 |
| SPARC i >= 60 & gas-rich & faint (n 23) | **-0.0131** | -0.0504 | -0.013 |

The HUD rows are HIW1's own committed per-row D_B and D_N; the row's boost is read off its own
chain as nu = 10^(D_N - D_B), so the key is applied to exactly the chain the record graded. The
alt footing differs only by a0 (hiw1.py line 25) and reproduces the record -0.686.

**The lever arm, nu = gl(y)/y (5/25/50/75/95 pct):**

| sample | nu |
|---|---|
| 105 HUDs | 4.24 / 5.62 / **6.73** / 8.75 / 10.19 |
| SPARC faint quartile | 3.69 / 4.87 / **5.60** / 5.93 / 8.26 |
| SPARC gas-rich i60 | 4.06 / 4.92 / 5.54 / 6.40 / 8.85 |
| SPARC all | 1.95 / 3.30 / 4.30 / 5.30 / 6.99 |

**This table is the lane in one line.** The 105 and SPARC's binding subsample sit at the *same*
point of the law's own lever arm. Suppression at fixed S moves a row by
Delta = log10(nu/(1 + S(nu-1))), a function of nu alone. At the medians (6.73 against 5.60) the
transmission ratio is **0.92** (0.595 dex against 0.644): whatever the 105 needs, the faint quartile inherits 92 % of it
unless the key separates them. And the required separation is not small: the per-object demand
S_need = (10^D nu - 1)/(nu - 1) has median **0.092** in the 105 against **0.989** in SPARC, a
**factor 11**.

---

## 3. Where the 105 sit and where SPARC sits

log10(key), 5/25/50/75/95 pct:

| key | HUD 105 | SPARC all | SPARC faint q. | SPARC gas-rich i60 |
|---|---|---|---|---|
| f_gas | 0.71 0.79 **0.84** 0.89 0.93 | 0.07 0.19 0.44 0.68 0.85 | 0.24 0.70 **0.77** 0.84 0.93 | 0.60 0.67 0.74 0.83 0.93 |
| Sigma_b [Msun/kpc2] | 7.01 7.15 **7.40** 7.57 7.84 | 7.33 7.64 8.06 8.59 9.10 | 7.10 7.34 **7.58** 7.89 8.82 | 7.28 7.41 7.67 7.92 8.49 |
| j_b [kpc km/s] | 1.50 1.74 **1.98** 2.17 2.41 | 1.41 2.13 2.48 2.89 3.34 | 1.16 1.46 **1.98** 2.32 2.60 | 1.19 1.73 2.04 2.37 2.52 |
| f_gas x Sigma_b | 6.83 7.06 7.33 7.52 7.81 | 7.08 7.34 7.61 7.91 8.41 | 6.90 7.20 7.38 7.72 8.17 | 7.10 7.31 7.57 7.79 8.37 |
| f_gas / Sigma_b | -0.88 -0.64 **-0.48** -0.28 -0.09 | -3.06 -2.30 -1.38 -0.86 -0.44 | -2.56 -0.98 -0.65 -0.48 -0.29 | -1.58 -1.07 -0.79 -0.56 -0.41 |
| j_b x Sigma_b | 1.73 2.05 2.33 2.60 2.90 | 2.05 2.94 3.37 4.51 4.99 | 1.30 2.14 2.59 2.79 4.24 | 1.78 2.37 2.68 3.08 3.43 |
| V_rot [km/s] | 1.18 1.32 **1.48** 1.62 1.80 | 1.50 1.86 2.02 2.25 2.42 | 1.16 1.58 **1.74** 1.82 2.19 | 1.41 1.72 1.79 1.91 2.02 |

**AUC of "this object is a 105 HUD" from the key alone** (0.5 = none, 1.0 = perfect; folded):

| key | vs SPARC all | vs faint q. (n 17) | vs gas-rich (n 31) | KS p (all) |
|---|---|---|---|---|
| f_gas | 0.908 | **0.713** | 0.735 | 3e-33 |
| Sigma_b | 0.870 | **0.672** | 0.764 | 2e-21 |
| j_b | 0.796 | **0.519** | 0.549 | 1e-18 |
| f_gas x Sigma_b | 0.738 | 0.601 | 0.712 | 2e-07 |
| f_gas / Sigma_b | 0.915 | **0.715** | 0.806 | 3e-31 |
| j_b x Sigma_b | 0.879 | 0.593 | 0.733 | 3e-31 |
| V_rot (beyond the brief) | 0.930 | **0.738** | 0.856 | 1e-35 |

**j_b is a coin flip against the binding subsample (0.519).** Sigma_b is 0.672. No composite
improves on its best ingredient by more than 0.002. The best available variable is V_rot at 0.738,
still far from the separation the factor-11 demand requires - and V_rot is not on the brief's list;
it is kept only as a diagnostic to show that even the most favourable single variable does not do
it.

---

## 4. The necessary condition, with no functional form assumed

For any S monotone in the key, the set A = {S <= 0.10} is an **interval of the key**. The 105 median
must rise 0.547 dex, so at least **53 of the 105** must lie in A with S <= 0.10. Exhaustive search
over every interval of every key gives the minimum collateral:

| key | >= 53/105 suppressed | >= 84/105 | all 105/105 |
|---|---|---|---|
| f_gas | **3/17** faint, 6/31 gas | 7/17, 11/31 | 14/17, 26/31 |
| Sigma_b | **5/17**, 8/31 | 9/17, 15/31 | 14/17, 25/31 |
| j_b | **2/17**, 7/31 | 5/17, 14/31 | 12/17, 26/31 |
| f_gas x Sigma_b | **5/17**, 12/31 | 11/17, 17/31 | 14/17, 27/31 |
| f_gas / Sigma_b | **5/17**, 5/31 | 9/17, 11/31 | 14/17, 22/31 |
| j_b x Sigma_b | **4/17**, 6/31 | 9/17, 14/31 | 14/17, 26/31 |
| V_rot | **2/17**, 2/31 | 4/17, 5/31 | 15/17, 31/31 |

This is assumption-free: it is a statement about the *samples*, not about S. A key that fixes the
105's median cheaply in the tail still has to take 2-5 of the 17 faint-quartile rows with it, and
2-12 of the 31 gas-rich rows. If the key is meant to fix the whole 105 rather than just its median,
it takes 12-15 of 17 and 22-27 of 31.

---

## 5. The sharpness the key would need

A key is a function of a **measured** quantity, so its transition cannot be sharper than the
measurement error in that quantity. Median sigma(log key) over the pooled 153 + 105 rows, from
Mstar x2 (0.30 dex), r_h 25 % (0.20), the W50 error:

| key | sigma(log key), 105 | sigma, SPARC | used |
|---|---|---|---|
| f_gas | 0.047 | 0.167 | 0.167 |
| Sigma_b | 0.361 | 0.361 | 0.361 |
| j_b | 0.162 | 0.180 | 0.180 |

**At the floor (width = sigma), reaching the line costs SPARC the following:**

| key | foot | width | 105 after | faint after | gas-rich after | rms add | W2 | W3 |
|---|---|---|---|---|---|---|---|---|
| f_gas | can | 0.167 | -0.096 | **+0.186** | +0.186 | 0.236 | all, faint, gas-rich | FAIL |
| f_gas | alt | 0.167 | -0.096 | +0.173 | +0.158 | 0.250 | all, faint, gas-rich | FAIL |
| Sigma_b | can | 0.361 | -0.097 | **+0.502** | +0.682 | 0.610 | all four | FAIL |
| j_b | can | 0.180 | -0.104 | **+0.203** | +0.610 | 0.554 | all four | FAIL |
| f_gas x Sigma_b | can | 0.361 | -0.103 | +0.482 | +0.678 | 0.590 | all four | FAIL |
| f_gas / Sigma_b | can | 0.361 | -0.0996 | **+0.0323** | +0.0564 | 0.168 | **faint only, by 3e-4** | FAIL |
| j_b x Sigma_b | can | 0.361 | -0.102 | +0.524 | +0.686 | 0.597 | all four | FAIL |
| V_rot | can | 0.050 | -0.084 | +0.643 | +0.748 | 0.620 | all four | FAIL |

**The ceiling of the whole family under the record's own median constraints (W1+W2).** For every
(p, u0) on the grid, the largest 105 median that keeps all four SPARC medians inside their bands:

| key | foot | p | width (dex) | 105 | faint | gas-rich | rms add | verdict |
|---|---|---|---|---|---|---|---|---|
| f_gas | can | 1024 | 0.004 | **-0.189** | -0.013 | +0.083 | 0.213 | does not reach |
| f_gas | alt | 1024 | 0.004 | -0.216 | -0.050 | +0.045 | 0.223 | does not reach |
| Sigma_b | can | 2 | 2.197 | **-0.638** | -0.059 | +0.033 | 0.052 | **no repair** |
| j_b | can | 2 | 2.197 | **-0.629** | -0.043 | +0.030 | 0.043 | **no repair** |
| f_gas x Sigma_b | can | 2 | 2.197 | -0.624 | -0.048 | +0.046 | 0.047 | **no repair** |
| f_gas / Sigma_b | can | 192 | **0.023** | **+0.012** | +0.000 | +0.057 | 0.208 | reaches |
| f_gas / Sigma_b | alt | 192 | **0.023** | **+0.012** | -0.038 | +0.023 | 0.218 | reaches |
| j_b x Sigma_b | can | 6 | 0.732 | -0.647 | -0.068 | +0.017 | 0.122 | does not reach |
| V_rot | can | 2 | 2.197 | -0.634 | -0.044 | +0.038 | 0.031 | **no repair** |

Read the `med105` column: **five of the seven keys buy at most 0.023 dex of the 0.547** without
moving a graded SPARC median (Sigma_b -0.638, j_b -0.629, f_gas x Sigma_b -0.624, j_b x Sigma_b
-0.647, V_rot -0.634, against a baseline of -0.647). `f_gas` buys 0.46 and still falls 0.09 short
(-0.189) even as a step of width 0.004 dex. **One key reaches the line**: `f_gas/Sigma_b`, on both
footings, and only at a transition width of **0.0229 dex = 6 % of its own measurement error** - a
threshold drawn through the residual, not a measurement of the key - with **0.208-0.218 dex** of rms
injected into SPARC, six times the W3 bound. At the sharpest width the data actually resolve
(0.361 dex) the same key reaches -0.0996 and lands **0.0003 dex outside** the faint quartile's CI
bound; formally it then fails W2 on that one subset.

### 5b. The conventions do not rescue it

| variant | key | AUC faint | ceiling (canonical) | rms add |
|---|---|---|---|---|
| base | f_gas | 0.713 | -0.189 | 0.213 |
| Mstar x0.5 both sides | f_gas | 0.713 | -0.228 | 0.195 |
| Mstar x2 both sides | f_gas | 0.713 | -0.189 | 0.219 |
| base | Sigma_b | 0.672 | -0.638 | 0.052 |
| Mstar x0.5 / x2 | Sigma_b | 0.653 / 0.691 | -0.632 / -0.646 | 0.049 / 0.078 |
| Sigma_b from **stars only** | Sigma_b | **0.877** | **no repair** | 0.000 |
| base | j_b | 0.519 | -0.629 | 0.043 |
| j_b at R_out both sides | j_b | 0.531 | -0.631 | 0.054 |
| radius convention x3 | all | unchanged | unchanged | unchanged |

The best classifier in the whole scan is **stellar-only surface density at 0.877**, and it is also
the one that can buy **no repair at all**: its ordering is such that every threshold that catches
half the 105 also catches half of SPARC. A better classifier is not a better key.

---

## 6. The only candidate that reaches the line, in detail

`f_gas/Sigma_b` = the gas fraction measured against the baryonic surface density, a dimensionless
combination (equivalently f_gas x Sigma_MOND/Sigma_b with Sigma_MOND = a0/G = 670 Msun/pc2).
p = 12.2, width **0.361 dex** (= the measurement floor), u0 = -0.550, i.e. the threshold is
**f_gas = 0.282 (Sigma_b/1e7 Msun kpc-2)**. Physical content: *the boost is suppressed in
gas-rich, low-surface-density systems*.

| sample | n | before | after | record | rows moved > 0.10 dex | S med |
|---|---|---|---|---|---|---|
| 105 HUDs | 105 | **-0.647** | **-0.100** | -0.10 line | - | 0.306 |
| SPARC all | 153 | -0.003 | +0.0247 | -0.003 | **19** | 1.000 |
| SPARC i >= 60 | 87 | +0.017 | +0.032 | +0.017 | 12 | 1.000 |
| SPARC i >= 60 & faint q. | 17 | -0.068 | **+0.0323** | -0.068 | **8** | 0.765 |
| SPARC i >= 60 & gas-rich | 31 | +0.017 | +0.056 | +0.017 | 10 | 0.952 |
| SPARC i >= 60 & gas-rich & faint | 23 | -0.013 | +0.032 | -0.013 | 9 | 0.869 |
| HUD b/a < 0.5 fifth | 23 | **-0.664** | **-0.040** | -0.664 | 18 | 0.173 |

Displacement over the 153 SPARC rows: median |d| **0.000**, 90th pct **0.173**, max **0.774**,
rms **0.168** dex; **12 of 153** rows move by more than 0.25 dex and **7** by more than 0.50.
Alt footing: 105 -0.099, faint +0.002, gas-rich +0.027, 20/153 displaced, 14 rows > 0.25, rms 0.180
(S med 0.279).

**So this key comes as close as anything in the scan.** At the floor it reaches the line
(105 -0.0996), keeps the SPARC all median (+0.0247), i60 (+0.0323) and gas-rich (+0.0564) inside
their CIs, and puts the faint quartile at +0.0323 against a bound of +0.0320 - **0.0003 dex
outside**, so formally W2 fails on that one subset. Sharpened to 0.0229 dex (6 % of the
measurement error) it does satisfy W1+W2 and overshoots to +0.0125. What it cannot do at any width
is leave SPARC a sample: **8 of the 17 faint-quartile rows are displaced by more than 0.10 dex**
(up to 0.77), and **12 of 153** SPARC rows by more than a quarter (7 by more than 0.50). A 0.10 dex
error in g is 26 % in g and 12 % in V. G10a's rms is 0.0563 against a 0.0660 line; adding 0.168 in
quadrature gives 0.177, 2.7x the line. **The key buys the 105's median by spending G10a.**

---

## 7. The sign of the key in the 105 against SPARC

Spearman rho of the per-object residual D against the key:

| key | 105 HUDs | SPARC all | SPARC faint |
|---|---|---|---|
| f_gas | **+0.236** (p 0.015) | **-0.196** (p 0.015) | +0.159 (p 0.54) |
| Sigma_b | **+0.233** (p 0.017) | **+0.253** (p 0.0016) | +0.414 (p 0.10) |
| j_b | **+0.675** (p 3e-15) | +0.114 (p 0.16) | +0.350 (p 0.17) |
| f_gas x Sigma_b | +0.235 (p 0.016) | +0.156 (p 0.054) | +0.346 (p 0.17) |
| f_gas / Sigma_b | -0.221 (p 0.023) | -0.263 (p 0.0010) | -0.422 (p 0.09) |
| j_b x Sigma_b | +0.648 (p 8e-14) | +0.223 (p 0.0056) | +0.478 (p 0.052) |
| V_rot | **+0.903** (p 1e-39) | +0.312 (p 9e-05) | **+0.581** (p 0.014) |

Three readings, all against the key:

* **f_gas has the wrong sign inside the 105.** The residual *rises* with gas fraction there
  (+0.236): the most negative rows are the least gas-rich of the 105. A key that turns off at high
  f_gas therefore misses exactly the rows that need it and suppresses the wrong end of the sample.
  And in SPARC the sign is the opposite (-0.196), so the same function cannot be right in both.
* **Sigma_b has the same sign in both** (+0.233 and +0.253, both significant): the residual rises
  with surface density everywhere, so a Sigma_b key corrects the two samples in the same direction,
  which is exactly what it must not do.
* **j_b and V_rot have the right *shape*** (steep in the 105, flat in SPARC) **but the faint
  quartile repeats the 105's trend at the same values** (+0.350 at the shared median
  log j_b = 1.98, +0.581 at V = 55 km/s). The faint quartile is not flat, and that is what kills V_rot: its AUC against the
  faint quartile is 0.738, not 1.

---

## 8. The edge-on fifth

-0.664 (n 23, median i 78.1) -> **-0.040** under the section-6 key; 18 of the 23 rows move by more
than 0.10 dex. The edge-on fifth is no obstacle to a key at all, and this lane says so plainly:
a key is object-keyed, not inclination-keyed, so it fixes the edge-on rows for free. **The
obstacle to a key is SPARC, not the tilts** - the mirror image of G10C_BIAS, where the tilts were
the obstacle and SPARC was the control.

---

## 9. The other gates

All four pass because form B's deviation is far inside its line, and the key multiplies the boost
by S <= 1, so it can only **shrink** a deviation. None can be pushed toward FAILS:

| gate | line | form B | under any S in [0,1] |
|---|---|---|---|
| G1 Cassini quadrupole | 5.2e-27 s^-2 | 1.9e-34 (7 orders) | at the Sun g_law/g_bar = 2.46; S=0 changes the galactic field, and Q2, by at most 146 %, still >= 5 orders under the line. **PASSES on any S** |
| G3 PPN gamma/beta, planets | gamma-1 <= 9.8e-14 / 1.3e-13; Mars 0.173 of bound | as graded | the graded quantity *is* the MOND deviation; S scales it down. **PASSES on any S** |
| G5 lensing slip | 5.9e-15 | as graded | the key as posed adds no slip term. Under the minimal reading, untouched. An **action-level implementation is not specified here and is not graded**; promoting the key to a theory would require G5 (and G8) re-graded on its action |
| G2 wide binaries | Arm A's band | gamma_v - 1 = 8.1e-6 at 20 kAU, already FAILS | a key drives 8.1e-6 further toward 0: no word moves, and no help either - it suppresses exactly where G2 needs the boost |

The gate a key actually costs is **G10a** (SPARC rms 0.0563 against 0.0660), and the cost is in
section 6: 0.168-0.208 dex of injected scatter.

---

## 10. Why it fails: the 105 are the tail of the same population

The numbers above are one fact seen from four sides.

1. **The lever arm is shared.** nu medians 6.73 (105) against 5.60 (faint quartile) give a
   suppression-transmission ratio of 0.92. The same S moves both by nearly the same dex.
2. **The key distributions coincide where it matters.** The faint quartile's log Sigma_b is
   7.10 / 7.34 / 7.58 (5/25/50) against the 105's 7.01 / 7.15 / 7.40; its log j_b is
   1.16 / 1.46 / 1.98 against 1.50 / 1.74 / 1.98; its f_gas is 0.24 / 0.70 / 0.77 against
   0.71 / 0.79 / 0.84. The quartiles coincide; the HUDs are the gas-rich, low-Sigma end of the
   same cloud, not a separate one.
3. **The required split is a factor 11 in S** (0.092 against 0.989) between two samples whose best
   available classifier scores 0.52-0.74. No threshold in any of them can do that, which is what
   the exhaustive frontier in section 4 shows without assuming a form.
4. **What is left of a "working" key is a step drawn through the residual.** The one member that
   reaches the line has width 0.023 dex on a quantity measured to 0.36 dex. It is not a function of
   the data; it is a function of the answer.

This is the same structural fact G10C_BIAS found from the other side: the HUD low is present at
i >= 60, where the inclination lever is shortest, and the SPARC control at i >= 60 reads 0.00 -
the same baryonic variables at the same values, in a sample where the law is exact. The 105 are not
a separate class in any measured baryonic variable; they are the faint, gas-rich, low-V tail of the
population SPARC already contains, and the law sits on it in SPARC's faint quartile (-0.068) and is
0.65 dex high in the HUDs.

---

## 11. What would have to be true for a key to work

Falsifiable, for any future proposal:

1. Its AUC against the i >= 60 faint quartile (n 17) must be of order **0.95**, not 0.74:
   essentially all 17 on the S = 1 side while >= 53 of the 105 sit at S <= 0.10.
2. Its transition width must exceed its own measurement error; a width below 0.1 dex on a quantity
   measured to 0.2-0.4 dex is not a candidate.
3. It must satisfy W3: rms displacement over SPARC <= **0.034 dex** (for scale: 30 rows at 0.08 dex
   already give 0.036).
4. Its sign inside the 105 must be the one the residual demands. On the record's own numbers,
   f_gas fails this already (+0.236 in the 105, and the residual rises with f_gas where the key
   would have to fall).

Anything that meets 1-4 would be a different theory from form B, not a correction to it, and it
would have to be graded as such - including G5 and G8 on its action.

---

## 12. Checks

| check | result |
|---|---|
| K1 | S=1 is the identity: max abs(D_new - D) = 0.0e+00 over 153 SPARC rows |
| K2 | S=0 on the 105 gives +0.1902, the committed Newton median +0.1902 |
| K3 | planted key (S=0.05 above the median f_gas) moves the 105 median -0.6466 -> -0.2622 |
| K4 | a key equal to S_need recovers the 105 median to 0.0e+00 |
| K5 | SPARC control under S=1: -0.0031 against the record -0.003 |
| K6 | the Durbala-chain b/a < 0.5 fifth reproduces the record: -0.6640 (n 23, median i 78.1) against -0.664 |
| M1 | `--mutate` overrides the key to S=1; K2 and K4 fail as required (`g10c_key_MUTATE.out`) |
| M2 | the monotone frontier is an exhaustive interval search, not a sample: every (lo, hi) pair of the pooled key values is tested |
| M3 | the ceiling search is over 20 values of p and 401-601 values of u0 per key and footing; the reported optima are interior except where stated (p = 192, 1024) |

---

## 13. Limits

* The 105's keys are point values at 3 r_h: the baryonic mass is Mstar + 1.33 MHI with Leisman's
  g-band M/L 0.77, and there is no resolved curve, so V is W50/(2 sin 60) and j_b is V r_half.
  SPARC's are at r_half with 3.6 um M/L 0.5. Section 5b moves both mass scales by x0.5 and x2 and
  both radius conventions, and nothing moves.
* The key is applied multiplicatively to the boost, exactly as the brief specifies. An
  action-level implementation, which is what G5/G8 would need, is not specified and not graded.
* The lane is not blind: G10C_BIAS, HCR1, UDP1 and FRD1's numbers were known. The criteria W1-W3
  and the key list were fixed before the ceiling was computed, but the choice to include
  `f_gas/Sigma_b` (the only key that reaches the line) was made after seeing that the three
  primary keys do not. It is reported with its full cost for that reason.
* W3's 0.034 dex is a quadrature estimate against a different chain's rms, not a re-grade of G10a.
  The raw numbers (19/153 displaced > 0.10 dex, rms 0.168-0.208) stand on their own if a reader
  rejects W3.
* Footings never pooled. The alt SPARC CIs are not on record; the canonical bands are carried to
  the alt footing by the baseline offset, which is the only footing-consistent reading available.

G10c remains **FAILS / FAILS**. This lane adds a candidate, not a word. kappa = 1/2 and 5.41
FITTED. Adopts nothing.
