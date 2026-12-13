# QW6_CLUSTER_FILAMENT_WHIM · REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW6_CLUSTER_FILAMENT_WHIM`, wave 2026-12-12. Frozen criteria:
`FROZEN_CRITERIA.md`, commit **b87d93ebbd** (committed alone, before any script, number or capture). Branch main;
pathspec commits only. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2.
Information only; adopts nothing; changes no gate word.

**Question.** `QW5_CLUSTER_U_DYN` (`2589cd6c97`) killed every spherical, single-halo, fixed-5.41-M_b U-shape route
(alpha_req 0.75/0.60 > alpha_hold 0.15/0.30; f_need 1.84/2.03 > 1 against FDP1's ceiling). Test the three
non-spherical / open-budget escapes for G13a's `G-OUT-M3` (1.42-3 Mpc) — (a) prolate triaxiality + line-of-sight
filament polarization, (b) outer-cluster WHIM + ICL missing-baryon budget, (c) N1 low-density outskirt
mu_eff(rho_c) — jointly against the row and the four binding keys (X-COP, G-MID-b, G-OUT-all, G-MID-T1).

## 1 · The answer

**Lane word: NO-GO.** All three escapes fail the row, each with its own number. The four keys are not what
kills them: (a) and (b) leave the four keys holding and still leave `|Z| > 2`; (c) fails the row *and* breaks
all four keys.

| escape | word | row (canonical h0672 / h0686; alt identical to 0.01) | four keys |
|---|---|---|---|
| (a) prolate + LOS filament | **FAIL (geometry)** | B_max(mu=1) = 1.016 (Sigma) / 1.131 (DeltaSigma) against B_req = **1.273 / 1.247**; M3 +4.26 / +3.94 | 4/4 hold (unchanged by construction) |
| (b) WHIM + ICL budget | **FAIL (cells)** | f_miss 0.14: M3 **+4.411 / +4.072** (base +4.408 / +4.074); f_miss 0.50: +4.427 / +4.064 | 4/4 hold (X-COP bit-identical) |
| (c) N1 mu_eff(rho_c) | **FAIL (cells)** | M3 **+11.753 / +11.046**; M(<1.42)/C_rec = 0.013 versus the record's 0.561 | **BROKEN: all four** (G-MID-b, G-OUT-all, G-MID-T1, X-COP) |

The row needs a predicted outer amplitude of `pred >= meas - 2 s`, i.e. a boost **B_req = 1.2727 (h0672) and
1.2472 (h0686)** on canonical, 1.2727 / 1.2470 on alt (the ceiling on the other side is 1.7258 / 1.7241). No
escape supplies it in the configuration the escape itself names.

## 2 · The row and the control (C1: the CLUSTER_U_DYN alpha-frontier at alpha = 0)

The lane does not use QW5's stored cells: it re-runs ZN4's chain through OTA1's driver (`qw6_geom.py`), which is
also where the per-cluster 3D profiles come from. The base is reproduced exactly, so C1 compiles:

| cell | this lane (canonical) | record / QW5 | alt |
|---|---|---|---|
| G-OUT-M3 h0672 | **+4.408134** | +4.408134 (1e-6) | +4.407494 |
| G-OUT-M3 h0686 | **+4.073681** | +4.073681 | +4.069612 |
| X-COP mean / rms | **+0.0129 / 0.0750** | +0.0129 / 0.0750 (1e-4) | identical |
| four keys | **4/4 hold** | - | identical |

Base cell data (canonical): meas 1.5596 / 1.5177, pred 1.0403 / 1.0216, s 0.1178 / 0.1218. The base is 12/15
on the fifteen keys; the three over 2 are G-MID-T3 (+2.17), G-OUT-M3 and G-OUT-Mall (+3.36 / +3.64) — the
four binding keys hold. The alpha = 1 endpoint is QW5's own reproduction (U: +0.551 / +0.328 canonical,
-0.299 / -0.447 alt); this lane re-runs only the alpha = 0 endpoint the brief names as the control.

## 3 · Escape (a) — prolate triaxiality + line-of-sight filament polarization: FAIL on the geometry

**Construction (frozen, no free multiplier).** The model's total 3D density — baryons plus the record's own
cold layout `Nrec`, read from the chain on its own grid — is mapped onto a prolate spheroid whose ellipsoidal
shells carry exactly the spherical mass: `s^2 = (x^2+y^2)/a^2 + z^2/c^2`, `a = q^{-1/3}`, `c = q^{2/3}`,
`rho_ell = rho_sph(s)`. The projected density is integrated exactly along the line of sight with the transverse
basis `e1 = (cos i, 0, -sin i)`, and `B = Sigma/Sigma(q=1)`. The frozen primary reading is the Sigma-point
boost; the shear-aperture reading `B_dSig = DeltaSigma_ell/DeltaSigma_sph` is reported beside it because the
graded amplitude is a shear amplitude. Parameters from the record, not fitted: minor/major c/a = 0.6-0.7
(`hunt_2026/h62_phantom_ellipticity.py` line 465), q = 0.7-0.9 in k05's convention
(`hunt_2026/k05_anisotropy_halving.py` line 127), i.e. q = c/a = 1.43 central and 1.667 most elongated;
orientation mu = 1 is the escape's own premise (the major axis along the line of sight, as filament polarization
would put it).

**The geometry (band-median over 12 clusters; per-cluster range in `qw6_geom.json`):**

| configuration | B_out (Sigma) | B_dSig | M3 Z with B (Sigma) | M3 Z with B (DeltaSigma) |
|---|---|---|---|---|
| q = 1 (control) | 1.0000 | 1.0000 | +4.41 / +4.07 | +4.41 / +4.07 |
| q = 1.43, mu = 1 | 1.0122 | 1.0892 | +4.30 / +3.97 | +3.62 / +3.33 |
| q = 1.667, mu = 1 | **1.0163** | **1.1311** | **+4.26 / +3.94** | **+3.25 / +2.97** |
| q = 2.06, mu = 1 (beyond the prior) | 1.0200 | 1.1870 | +4.23 / +3.91 | +2.76 / +2.50 |
| q = 1.667, mu = 0.866 | 1.2003 | 1.1900 | +2.64 / +2.39 | +2.73 / +2.48 |
| q = 1.667, mu = 0.5 | 1.4819 | 1.2457 | +0.15 / +0.03 | +2.24 / +2.01 |
| q = 2.06, mu = 0.5 | 1.7617 | 1.3522 | -2.32 / -2.31 | +1.30 / +1.12 |

**Why it fails, exactly.** The record's own outer density is steep — median 3D log-slope **-2.76** over
1.42-3 Mpc — so the surface-density slope is ~1.8 and the volume-preserving prolate map nearly cancels: the
longer path down the major axis is offset by the transverse contraction evaluating the profile further out.
Measured over the prior range, B at mu = 1 scales as **q^0.026** — flat. At the most elongated prior
(c/a = 0.6, q = 1.667) and perfect alignment, the boost is **1.6% (Sigma) / 13.1% (DeltaSigma)** against the
25-27% required: a factor **1.252x (frozen Sigma reading) / 1.10x (DeltaSigma reading)** short. No q inside the
prior reaches it; q ~ 2.06 (c/a = 0.485) still gives 1.020 / 1.187. This is the same axis-ratio scale the
record's own WL-vs-hydro audit already names as manufacturing
(`opus_48_extended_research/reviews/WL_VS_HYDRO_ETA_2026-06-20.md`: closure "needs q ~ 1.8-2.1 ... quoting
q~2.1 to close the residual is manufacturing"; triaxiality/orientation there is ~2-4%).

**The orientation the geometry rewards is not the escape's orientation.** The boost grows as the line of sight
turns *away* from the major axis (mu = 0.5 gives 1.48 Sigma / 1.25 DeltaSigma), because a prolate body seen
down its long axis presents its smallest cross-section. "LOS filament polarization" puts the major axis *along*
the line of sight — the one orientation that maximizes the path length through the low-density outskirts and
minimizes the projected surface density at fixed R. Even at q = 2.06 the passing cells are mu <= 0.87, i.e. a
major axis at >= 30 deg from the line of sight.

**The filament's own mass cannot supply the rest.** A cosmic filament along the line of sight contributes a
mass sheet: convergence without tangential shear. The graded amplitude is a shear amplitude fitted with a
spherical template, so a sheet along the LOS does not raise it. The escape is therefore confined to the
cluster's own elongation, and that is the number above. (The filament's *mass* profile is not modelled: the
record carries no filament normalization, and inventing one would be a new assumption. This is stated as a
scope limit, not used.)

**Twins and controls.** q = 1 gives B = 1 exactly at every radius and every mu (C3, the spherical limit — twin
T-a); the projected total mass is preserved to 0.46% (C3b); a 3.7x rescaling of the density leaves B unchanged to
1e-6 (C3c). The frozen sentence that the isotropic orientation average equals 1 is **not** a consequence of the
map and does not hold: the measured values are 1.274 (Sigma) / 1.159 (DeltaSigma) at q = 1.43 and 1.427 / 1.231
at q = 1.667 — the triaxial projection bias, reported honestly as DEPARTURES D1. Note that this isotropic bias
cancels between measurement and prediction, because both amplitudes are inferred in the same spherical
template; only the orientation-selected excess is available to the escape, and that is the mu = 1 column.

## 4 · Escape (b) — outer-cluster WHIM + ICL missing-baryon budget: FAIL, the channel is closed

**Construction (frozen, anchored to the record's own census).** The record's census audit puts the cluster
baryon fraction at f_b,500 = 0.11-0.146 against the cosmic 0.156 — **f_miss = 0.14 of the true baryons are
missing**, and the same audit states they are *redistributed by feedback to 1.5-2.5 R200c*
(`opus_48_extended_research/reviews/cluster_measurement/route_a_baryon_census.py` lines 187-203). The escape
inserts them there with rho_whim ~ r^-2, and the cold share follows the **true** baryon mass:
`M_cold(r_ta) = X M_b,true(r_ta)` (X = 5.41, kappa = 1/2 FITTED). The wrapper mutates `pp["Mb"]` and
`pp["Mfair"]` in place, so the grader's own total mass (`pp["Mb"] + Mh`) and the fair-share normalization both
see the missing baryons. Control: at f_miss = 0 the wrapper reproduces the base **exactly** — every one of the
15 keys and both X-COP numbers are identical to 0.001 — so the null result below is physics, not a dead wrapper.

| f_miss | M3 canonical h0672 / h0686 | M3 alt | G-OUT-all canonical | X-COP | four keys |
|---|---|---|---|---|---|
| 0.00 (wrapper identity) | +4.408 / +4.074 | +4.407 / +4.070 | +0.825 / +0.808 | +0.0129 / 0.0750 | 4/4 |
| **0.14 (the record's census)** | **+4.411 / +4.072** | **+4.411 / +4.068** | **+0.752 / +0.733** | +0.0129 / 0.0750 | 4/4 |
| 0.50 (3.6x the census) | +4.427 / +4.064 | +4.426 / +4.060 | +0.370 / +0.344 | +0.0129 / 0.0750 | 4/4 |

**Why it fails, exactly — two independent reasons, both with numbers.**

1. **The record's own profile deposits the budget in a near-step at r_ta.** The chain's fitted tail slope has
   median **gamma = -38.47** with 196 of 1318 cells outside [-40, 60] (`zn1` counters: no_tail 0, wide 196): the
   cold mass beyond r_e grows like `y^(3-gamma) = y^41`, i.e. essentially nothing until r is within a fraction of
   a Mpc of r_ta = 6.1 Mpc. Raising the fair share by 16% (or 232%) adds mass only in that outer sliver, far
   outside the 1.42-3 Mpc band.
2. **The missing-baryon shell is mostly outside the band.** At 1.5-2.5 R200c with R200c = 0.8-1.7 Mpc for these
   clusters, most of the shell sits at 1.2-4.3 Mpc — and for the massive clusters the upper half is beyond
   3 Mpc. The 14% is also only 2.6% of the *total* (baryons + cold) mass at r_ta, so even where it lands in the
   band it is a few per cent of the predicted amplitude.

The measured margin is **0.50 moves G-OUT-M3 by at most 0.019 Z** (it needs ~2.4): **f_miss^req does not exist
in [0, 0.50]**, i.e. there is no physically admissible missing-baryon budget that passes the row. What the WHIM
does move is G-OUT-all (0.825 -> 0.752 at f_miss 0.14, -> 0.370 at 0.50) — the wrong key, and away from the
line, not across it. ICL is a sub-dominant part of the census (stars ~17% of baryons, ICL +25% of stars = +4.2%
of baryons) and is concentrated at the BCG, so it is reported and not used to inflate the budget twice.

## 5 · Escape (c) — N1 low-density outskirt mu_eff(rho_c): FAIL on its own premise

**Construction (frozen, one constant anchored outside the row).** N1's amplitude-weighted stiffness
`mu_eff^2(rho_c) ∝ rho_c`. The held state of the record's own equations (FDP1 A1 item 4) closes to
`rho(r) = rho_0 / (1 + lambda (Phi(r) - Phi(r_ta)))`, `lambda = lambda'/(4 pi G)`, with the cluster's own baryon
potential. The escape's premise is that at the low outskirt density this naturally gives
mu_eff ~ 0.8/Mpc — QW5_CLUSTER_U_DYN's own held-state anchor (`u_dyn_held.py`: median mu_fit = 0.8/Mpc).

**The premise is not reachable.** Positivity of the held density requires `1 + lambda (Phi - Phi_ta) > 0`, i.e.

    mu_eff^2(rho) < 4 pi G rho / |Phi - Phi_ta|,

and over the 24 chain clusters max |Phi - Phi_ta| = **1.422e6 (km/s)^2**. At the outskirt this admits
**mu_eff^2 <= 0.00759**, i.e. **mu_eff <= 0.087/Mpc — 9.2x below the 0.8/Mpc the escape needs.** The escape's
anchor is not a property of the N1 held state in a cluster potential; it is excluded by the sign of the density.

Graded at the most favourable admissible stiffness, lambda = 6.327625e-7 (0.90 of the bound), normalized to
C_rec at r_ta:

| quantity | value |
|---|---|
| held shape M(<1.42 Mpc)/C_rec | **0.0131** (the record's own layout: 0.5608) |
| held shape M(<3 Mpc)/C_rec | 0.1196 (record: 0.7497) |
| G-OUT-M3 canonical | **+11.753 / +11.046** |
| G-OUT-Mall canonical | +8.367 / +8.783 |
| fifteen keys over 2 | **11** (all four binding keys among them) |
| X-COP mean / rms | **+0.9374 / 0.9400** |

The N1 held state is a near-uniform ball (its density response spans only a factor 1.16 across the cluster), so
it puts **1.3% of the budget inside the graded radius where the record puts 56%** — a 43x deficit in the
enclosed mass the row reads. The row is not merely unfixed, it is destroyed, and with it every key.

## 6 · The four keys, per escape, both footings

| escape | footing | G-MID-b h672/h686 | G-OUT-all | G-MID-T1 | X-COP mean/rms | four keys |
|---|---|---|---|---|---|---|
| base | canonical | +1.070 / +1.239 | +0.825 / +0.808 | +0.388 / +0.594 | +0.0129 / 0.0750 | HOLD |
| base | alt | +1.074 / +1.244 | +0.824 / +0.808 | +0.388 / +0.594 | +0.0129 / 0.0750 | HOLD |
| (a) q1.667 mu1 | canonical | +1.070 / +1.239 | +0.825 / +0.808 | +0.388 / +0.594 | +0.0129 / 0.0750 | HOLD (unchanged) |
| (b) f_miss 0.14 | canonical | +1.070 / +1.239 | +0.752 / +0.733 | +0.393 / +0.599 | +0.0129 / 0.0750 | HOLD |
| (b) f_miss 0.14 | alt | +1.074 / +1.244 | +0.751 / +0.733 | +0.393 / +0.599 | +0.0129 / 0.0750 | HOLD |
| (c) N1 | canonical | **+2.860 / +2.953** | **+4.331 / +4.262** | **+2.551 / +2.646** | **+0.9374 / 0.9400** | **BROKEN (all four)** |
| (c) N1 | alt | **+2.874 / +2.968** | **+4.329 / +4.261** | **+2.551 / +2.645** | **+0.9374 / 0.9400** | **BROKEN (all four)** |

Escape (a) leaves the keys untouched because a line-of-sight projection changes the projected lensing mass, not
the 3D mass that sets the temperature or the hydrostatic comparison at R500 — that scoping is what makes (a)
"the escape that does not inflate X-COP at R500", and it is stated, not assumed silently. Escape (b) leaves
X-COP bit-identical because the added baryons sit outside R500 and the inner cold branch is fixed by the fair
share at R200. Escape (c) breaks everything because it moves mass from the inner region to the whole volume.

## 7 · Twins, controls, checks

- **Twins 3/3 FAIL on content** (`twins/`, `qw6_check.py`):
  - **T-a the spherical limit** (q = 1, mu = 1) submitted as escape (a): rejected — its row is the base
    (+4.41 / +4.07);
  - **T-b drop the WHIM** (f_miss = 0) submitted as escape (b): rejected — it reproduces the base row; the
    rejected file is the *real run* `WHIM00|0.034`, so the wrapper's identity is proved on 15 keys and X-COP;
  - **T-c constant mu = 198/Mpc** submitted as escape (c): rejected — the held amount is 5.795e4 C_rec, not
    counted once (QW5's own number).
- **Controls 2/2 COMPILE** (`twins/controls/`): **C1** the CLUSTER_U_DYN alpha-frontier at alpha = 0
  (G-OUT-M3 +4.408134 / +4.073681 canonical, X-COP +0.0129 / 0.0750, four keys hold) and **C3** the geometry
  controls (q = 1 identity, projected-total-mass preservation 0.46%, density-scale invariance 1e-6).
- **Checks: 7 stored in `qw6_geom.json`** (6 pass, **1 expected to fail** = DEPARTURES D1) **and 6 in the results
  JSON** (0 fail), and the independent checker (`qw6_check.py`) recomputes every word and every key-table entry
  from the results JSON: **65/65 checks PASS, CHECKER PASS**, exit 0.
- **Machinery:** `qw6_geom.py` runs OTA1's driver once (117 s, peak RSS 0.10 GB) for the base cells and the
  per-cluster profiles, then the exact projections; `qw6_chain.py` runs three jobs at f* 0.034 (WHIM, N1,
  WHIM00; 96-102 s each) and one sensitivity job (WHIM5, 95 s; peak children RSS 0.67 GB); `qw6_results.py`,
  `qw6_make_twins.py`, `qw6_check.py` are seconds. No network; one thread per job.

## 8 · What this means for G13a, and what is not claimed

- **The three escapes are closed, with numbers.** (a) the geometry cannot supply 25% at the escape's own
  orientation (1.6% Sigma / 13.1% DeltaSigma, and the required axis ratio is outside the record's prior and
  already named manufacturing by the record itself); (b) the missing-baryon budget moves the row by 0.019 Z at
  f_miss = 0.50 because the record's profile parks the fair share in a near-step at r_ta and the shell sits
  mostly outside the band; (c) N1's held state cannot reach the escape's own 0.8/Mpc anchor (positivity caps it
  at 0.087/Mpc) and, at the most favourable admissible stiffness, puts 43x too little mass inside the graded
  radius. **The row stays FAILS in the record; this lane changes no gate word.**
- **What is not claimed.** (i) A *non-self-similar* prolate distortion (axis ratio growing outward, e.g. round
  inside R500 and c/a = 0.6 only beyond it) is not computed; the self-similar volume-preserving map is the
  frozen construction, and it is the one that preserves the isotropic average. (ii) The filament's own mass
  profile along the LOS is not modelled (mass-sheet argument only). (iii) Escape (b) is tested at f* 0.034
  only; f* 0.0615 is not re-run (the base moves by 0.3 there, and the channel is closed by 0.019 at 0.034).
  (iv) The N1 held state is solved with the baryon potential only (no cold self-gravity), the most spread-out
  reading, as in QW5's held-state test. (v) The M-key boost is applied at the band median over the twelve chain
  clusters, not per-tercile; the per-cluster range at q = 1.667, mu = 1 is [0.963, 1.212], which brackets the
  median and does not change the word. (vi) No Lean layer: the lane is numeric/algebraic and quotes FDP1's
  Lean-proved positivity/relaxation theorems; it proves nothing in Lean itself.
- **What would reopen it** (named, not done): a prolate distortion that is *not* volume-preserving and grows
  outward — that is a new shape assumption, and it would have to be checked against the same isotropic-average
  cancellation; or a baryon budget carried by a component inside 1.4-3 Mpc whose profile does not route through
  the fair-share tail — also a new assumption, and the profile machinery would have to be replaced, not
  re-normalized.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
