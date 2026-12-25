# Page for the writer of the second program (OPD1)

## 0. What you may not open
In the folder above only `../FROZEN_CRITERIA.md`. No program or output there. No other `closure_*` folder but your own `second_program/` folders of SND2, RFS1, ALS1 (in `closure_2026_12_23/`) and SUR1 (in `closure_2026_12_24/`). No RESULT.md, no memory folder, no git command. Write only in this folder. If you meet a number for this reading by accident, say it on the first line.

## 1. Question
Does a disc turn slower when its surroundings pull on it as a whole? The criteria hold the pull, the rules, the lines, the errors, the words and the rows.

## 2. Formulas
Own ordinary pull z = g_bar / a0 with a0 = 1.2e-10 m/s^2 (their scale). nu0(z) = 1/2 + sqrt(1/4 + 1/z). With an actual outside pull e: nu(z, e) = h + sqrt(h^2 + (1 + e) / z), h = 1/2 - A / z, A = e (1 + e/2) / (1 + e). Speed changes by the factor sqrt(nu / nu0). Checks: e = 0 gives 1; at tiny z, nu tends to (1 + e) / e / (1 + 1/(1 + e)).
M21: e_N = 0.157 x (our pull / a0), then e = e_N / 2 + sqrt(e_N^2 / 4 + e_N). A20: e = our pull / a0.

## 3. Do
1. **Pull at each disc, your own way:** from your map's galaxies (light x the weight for unseen galaxies), arrows added, even background taken off, the outside flow's pull added (pull = 87.3 km/s per Mpc/h x flow velocity, by the straight rule), the disc's own entry left out. Full: softened at 0.7 Mpc/h. Far: softened at 4 Mpc/h. Check against your map's streams.
2. **Your own made-up disc:** stars (exponential), hydrogen (edge from the usual size at that hydrogen mass), curve under nu0 and under nu(z, e), line with 9 km/s of gas motion, width as your program uses it, your own rule from width to speed. Column = change at the disc's pull less change at the middle pull.
3. **Before any real reading:** misses dealt out again give 0; M21 planted in the raw widths comes back; say what share.
4. Strength A by one joint robust fit: crowding held; alone; fingerprint. Four errors, total error, both words, both footings, rows.
5. The lines 0.56 and 0.68 come from the first program's made-up skies. Say if you find a reason to doubt them.
6. Attack it: what could hide an outside pull of the claimed size? What could fake one?

## 4. Report
`REPORT.md`, at most 45 lines, plain English, answer first; programs `s_*.py` with outputs; slow steps about a minute, at most 3 processes side by side; no home paths, names or e-mail addresses; files over 1 MB to `_external_data/opd1b/`.
