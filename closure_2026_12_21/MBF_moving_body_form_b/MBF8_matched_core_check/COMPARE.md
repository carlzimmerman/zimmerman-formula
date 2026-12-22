# MBF8 matched-core check: comparison (written by compare_matched_core.py)

POST HOC (FROZEN_LINES.md). Wide binary, circular orbit, multi-stream, MBF8's solver with MBF7's 0.3 r_M held core. Information only; adopts nothing; no gate word moves; footings never pooled.

| footing | radius (kAU) | MBF8, core 0.3: f_EFE end | its core's own share | MBF7 f_EFE end | difference | line 0.05 | MBF8, core 0.25 (graded) | settled | word MBF8 0.3 / MBF7 |
|---|---|---|---|---|---|---|---|---|---|
| canonical | 5.0 | 0.3908 | 0.3908 | 0.4104 | -0.0196 | within (information) | 0.3014 | True |  |
| canonical | 10.0 (graded) | 0.2184 | 0.2184 | 0.2370 | -0.0186 | within | 0.1685 | True | CIRCULAR-STRIPPED / CIRCULAR-STRIPPED |
| canonical | 20.0 | 0.2110 | 0.2110 | 0.2354 | -0.0244 | within (information) | 0.1627 | True |  |
| alt | 5.0 | 0.3325 | 0.3325 | 0.3619 | -0.0295 | within (information) | 0.2562 | True |  |
| alt | 10.0 (graded) | 0.1813 | 0.1813 | 0.2019 | -0.0206 | within | 0.1397 | True | CIRCULAR-STRIPPED / CIRCULAR-STRIPPED |
| alt | 20.0 | 0.1739 | 0.1739 | 0.1949 | -0.0210 | within (information) | 0.1340 | True |  |

| footing | L1 (10 kAU within 0.05 of MBF7) | L2 (same word) | run end (t_est) | hold unsolvable steps | r_s / core | circular minus plunge, end (5 / 10 / 20 kAU) | largest abs, same times | plunge word |
|---|---|---|---|---|---|---|---|---|
| canonical | MET | MET | 6.50 | 0 | 1.48 | +0.0000 / -0.0000 / -0.0061 | 0.0072 / 0.0040 / 0.0041 | plunge STRIPPED |
| alt | MET | MET | 6.50 | 0 | 1.48 | +0.0000 / -0.0001 / -0.0028 | 0.0059 / 0.0033 / 0.0031 | plunge STRIPPED |
