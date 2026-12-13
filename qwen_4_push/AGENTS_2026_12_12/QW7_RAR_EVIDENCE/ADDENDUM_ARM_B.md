# QW7_RAR_EVIDENCE — ADDENDUM: arm B, the record's own SPARC convention (post-freeze)

Written and run **after** DEPARTURES D1 exposed the estimator split. The frozen criteria are
unchanged; this arm is reported as **D5** and it corrects one sentence of the earlier
reading. Script: `scripts/rar_qx8_convention.py`; capture: `rar_qx8_convention.out` / `.json`.

## Convention (QX8 / P4 / EM1, verbatim)

One U_d per galaxy on {0.30..1.20 step 0.01}; **U_b = 1.4 U_d** (the SPARC mass model, not
0.70 fixed); mask GB > 0, GO > 0, Vobs > 0; weights W = 1/(eV/Vobs)^2; pooled weighted
rms = sqrt(sum W r^2 / sum W). Law as frozen; 175 galaxies.

## Results

| arm | a0* | Smin | S(canonical) | S(alt) | can - alt |
|---|---|---|---|---|---|
| weighted (QX8 convention) | **1.0475e-10** | 0.053464 | **0.0540879** | **0.0537180** | **+0.000370** |
| unweighted (U_b = 0.70, frozen arm) | 6.975e-11 | 0.148310 | 0.151412 | 0.156644 | -0.005231 |

## Reproduction of the record

QX8's committed **law** arm prints rms **0.05408747413646312** (canonical, U 0.52) and
**0.05371797229149055** (alt, U 0.44). This independent implementation gives **0.0540879**
and **0.0537180** — agreement to **4e-7** and **3e-8**. The record's flagship SPARC number is
reproduced exactly from scratch.

Two consequences the record did not have before:

1. **The exact field is not better than the algebraic law on SPARC.** QX8's exact-field arm
   prints 0.05604651300949609 (can) / 0.05582588353469019 (alt) — *worse* than the algebraic
   law's 0.0540875 / 0.0537180. The nonlocal field does not improve the SPARC fit; the
   algebraic law is the equal-or-better description of these 3391 rows.
2. **The footing ordering flips with the weighting.** Unweighted (U_b = 0.70) the canonical
   footing is better by 0.005231 dex; in the record's weighted convention the alt is better
   by 0.000370 dex, and a0* = 1.0475e-10 sits nearer the alt value. **SPARC does not
   discriminate the footings.** The earlier sentence "the canonical footing beats the alt in
   all four U_d conventions" is true only of the unweighted U_b = 0.70 family and is corrected
   here; the a0* range across all conventions is 0.70-1.05e-10.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
