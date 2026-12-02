#!/usr/bin/env python3
"""Writes RESULT.md from an1_dr4.json / an1_dr3.json (no number typed by hand)."""
import json, os
L = os.path.dirname(os.path.abspath(__file__))
D = {r: json.load(open(os.path.join(L, f'an1_{r}.json'))) for r in ('dr4', 'dr3')}
F = ('canonical', 'alt footing')
o = []
w = o.append

w("# DR4AN1 result -- is the orientation split tied to the external-field direction?\n")
w("**POST HOC, INFORMATION ONLY.** A diagnostic of the measurement; no weight for or against any theory; "
  "no registered label changes. Criteria: `FROZEN_CRITERIA.md` (written before any run). Footings and "
  "releases are never pooled. DR3 is an earlier release, shown for comparison, not a result. **The fit errors "
  "are statistical only; the registered systematic error for the main wide-binary fit does not exist yet.**\n")
w("## Words (pipeline's classing convention, as registered)\n")
w("| release | footing | true split | N1 rank (of 200) | N1 p_hi | N3 rank (of 200) | N3 p_hi | word |")
w("|---|---|---|---|---|---|---|---|")
for r in ('dr4', 'dr3'):
    d = D[r]
    for fn in F:
        t = d['true'][fn]; s1 = d['N1']['stats'][fn]['split']; s3 = d['N3']['stats'][fn]['split']
        w(f"| {r.upper()}{' (earlier release)' if r == 'dr3' else ''} | {fn} | {t['split']:+.4f} +- {t['err']:.4f} | "
          f"{s1['rank_from_top']} | {s1['p_hi']:.3f} | {s3['rank_from_top']} | {s3['p_hi']:.3f} | **{d['words'][fn]}** |")
c1 = D['dr4']['N1']['stats']['canonical']['split']; c3 = D['dr4']['N3']['stats']['canonical']['split']
w(f"\nRead with care: on DR4 canonical the true split sits at the edge of the central 95 % "
  f"(N1 p_hi = {c1['p_hi']:.3f}, N3 p_hi = {c3['p_hi']:.3f}; the word needs p_hi > 0.025 in one of the two). "
  f"The word is reached by the margin of about one draw in 200. Under the frozen rule it is still the word.\n")

w("## K0 reproduction (gate)\n")
w("The pipeline's own `main()` was run inside the harness (argv `--catalog <csv>`, default seed 20261216) with "
  "`anisotropy_split` wrapped to record the generator state and inputs; nothing else was changed. Because "
  "`run_fit` bootstraps from the shared generator after the master MC, gate, spread check, eccentricity "
  "bracket and main fit, reproducing that full call order was required; every re-classed split starts from "
  "the generator state recorded at the footing's original `anisotropy_split` call.\n")
w("| release | committed lines found verbatim | generic bearing = pipeline classes | re-classing harness = committed numbers | K0 |")
w("|---|---|---|---|---|")
for r in ('dr4', 'dr3'):
    k = D[r]['K0']
    w(f"| {r.upper()} | {k['lines']} | {k['classes']} | {k['numbers']} | {'PASS' if k['pass_'] else 'FAIL'} |")
w("")
w("| release | footing | gamma_par | gamma_perp | n_par / n_perp |")
w("|---|---|---|---|---|")
for r in ('dr4', 'dr3'):
    for fn in F:
        t = D[r]['true'][fn]
        w(f"| {r.upper()} | {fn} | {t['g_par']:.4f} +- {t['s_par']:.4f} | {t['g_perp']:.4f} +- {t['s_perp']:.4f} | {t['n_par']} / {t['n_perp']} |")

w("\n## N1 -- 200 random directions (uniform on the sphere, seed 20261202)\n")
w("| release | footing | true | rank | p_hi | p_lo | p_abs | 2.5 / 50 / 97.5 % of draws | sd of draws | median quoted error of draws |")
w("|---|---|---|---|---|---|---|---|---|---|")
for r in ('dr4', 'dr3'):
    for fn in F:
        s = D[r]['N1']['stats'][fn]; x = s['split']
        w(f"| {r.upper()} | {fn} | {D[r]['true'][fn]['split']:+.4f} | {x['rank_from_top']} | {x['p_hi']:.3f} | {x['p_lo']:.3f} | "
          f"{x['p_abs']:.3f} | {x['q025']:+.4f} / {x['q50']:+.4f} / {x['q975']:+.4f} | {x['sd']:.4f} | {s['err_median']:.4f} |")
w("\n`p_abs` is the fraction of draws with |split| >= |true split|. The 200 directions include some close to "
  "the Galactic-centre axis, whose classes overlap the true classes; how the split varies with angle from that axis:\n")
w("| release | footing | draws within 30 deg of the GC axis: n, mean split | draws more than 60 deg away: n, mean split |")
w("|---|---|---|---|")
import numpy as np
for r in ('dr4', 'dr3'):
    ang = np.array(D[r]['N1']['axis_angle_from_gc_deg'])
    for fn in F:
        sp = np.array([x['split'] for x in D[r]['N1']['draws'][fn]])
        w(f"| {r.upper()} | {fn} | {int((ang < 30).sum())}, {sp[ang < 30].mean():+.4f} | {int((ang > 60).sum())}, {sp[ang > 60].mean():+.4f} |")

w("\n## N2 -- rotation about the Galactic pole (b0 = 0) and the pole\n")
w("Axes 180 deg apart give identical classes (the fold is axial), so the 12 rows are 6 distinct axes, listed in full.\n")
w("| l0 | b0 | DR4 canonical | DR4 alt | DR3 canonical | DR3 alt |")
w("|---|---|---|---|---|---|")
for i, row in enumerate(D['dr4']['N2']['canonical']):
    cells = []
    for r in ('dr4', 'dr3'):
        for fn in F:
            x = D[r]['N2'][fn][i]
            cells.append(f"{x['split']:+.4f} +- {x['err']:.4f}")
    w(f"| {row['l0']:.0f} | {row['b0']:.0f} | " + " | ".join(cells) + " |")

w("\n## N3 -- 200 permutations of `pa_deg` among pairs (seed 20261203), true direction\n")
w("| release | footing | true | rank | p_hi | p_lo | p_abs | 2.5 / 50 / 97.5 % of draws | mean | sd of draws | median quoted error |")
w("|---|---|---|---|---|---|---|---|---|---|---|")
for r in ('dr4', 'dr3'):
    for fn in F:
        s = D[r]['N3']['stats'][fn]; x = s['split']
        w(f"| {r.upper()} | {fn} | {D[r]['true'][fn]['split']:+.4f} | {x['rank_from_top']} | {x['p_hi']:.3f} | {x['p_lo']:.3f} | "
          f"{x['p_abs']:.3f} | {x['q025']:+.4f} / {x['q50']:+.4f} / {x['q975']:+.4f} | {x['mean']:+.4f} | {x['sd']:.4f} | {s['err_median']:.4f} |")
w("\nThe scatter of the null splits (sd of draws) is larger than the median quoted split error in every row: "
  "the hypot of the two per-half fit errors understates the split's spread under both nulls.")
for r in ('dr4', 'dr3'):
    for fn in F:
        sd1 = D[r]['N1']['stats'][fn]['split']['sd']; sd3 = D[r]['N3']['stats'][fn]['split']['sd']
        e1 = D[r]['N1']['stats'][fn]['err_median']; e3 = D[r]['N3']['stats'][fn]['err_median']
        t = D[r]['true'][fn]['split']
        w(f"- {r.upper()} {fn}: sd/quoted = {sd1/e1:.2f} (N1), {sd3/e3:.2f} (N3); true split / N3 sd = {t/sd3:+.2f}.")

w("\n## N4 -- sample geometry at the true direction (median [16 %, 84 %])\n")
keys = ('sep_kAU', 'd_pc', 'abs_b', 'b_gal', 'M_tot', 'v_perp_kms', 'log10y_canonical', 'log10y_alt footing')
for r in ('dr4', 'dr3'):
    n4 = D[r]['N4']
    w(f"**{r.upper()}**\n")
    w("| class | n | " + " | ".join(keys) + " | deep (log10 y < 0.5) can / alt |")
    w("|---|---|" + "---|"*len(keys) + "---|")
    for cl in ('PARALLEL', 'PERPENDICULAR'):
        dd = n4[cl]
        w(f"| {cl} | {dd['n']} | " + " | ".join(f"{dd[k][0]:.3g} [{dd[k][1]:.3g}, {dd[k][2]:.3g}]" for k in keys)
          + f" | {dd['n_deep_canonical']} / {dd['n_deep_alt footing']} |")
    w("\nTwo-sample KS D between classes (D sqrt(n_eff); 1.36 is the 5 % critical value): " +
      "; ".join(f"{k} {v['D']:.4f} ({v['D_x_sqrt_neff']:.2f})" for k, v in n4['ks_D'].items()) + "\n")

w("## N5 (added, information only, no word) -- the frame of the classing\n")
w("`pa_deg` in both catalogues is measured east of CELESTIAL north (`catalog_builder/build_catalog.py`; "
  "`load_elbadry` in the pipeline does the same). `anisotropy_split` compares it with the bearing of the "
  "Galactic centre measured from GALACTIC north. The two norths differ by a position-dependent angle, so the "
  "pipeline's classes are not the sky-projected angle to the Galactic centre. (The harness's equatorial "
  "bearing was checked against astropy `position_angle` on six random positions: identical to 0.001 deg.) "
  "Taking the Galactic-centre bearing in the frame of `pa_deg`:\n")
w("| release | pairs whose class changes | absolute north offset 16/50/84 % (deg) | footing | split (frame-consistent) | rank among the 200 N1 directions in the same frame | p_hi | p_lo |")
w("|---|---|---|---|---|---|---|---|")
for r in ('dr4', 'dr3'):
    n5 = D[r]['N5']
    for fn in F:
        t = n5['true'][fn]; s = n5['N1'][fn]['stats']
        w(f"| {r.upper()} | {n5['n_class_changed']} ({n5['frac_class_changed']:.3f}) | "
          + "/".join(f"{x:.1f}" for x in n5['north_offset_deg_q'])
          + f" | {fn} | {t['split']:+.4f} +- {t['err']:.4f} | {s['rank_from_top']} | {s['p_hi']:.3f} | {s['p_lo']:.3f} |")
w("\nNothing in the frozen pipeline or the registered reading is changed by this lane; the frame point is "
  "passed to the lead as a finding about the classing rule.\n")

w("## Twins (DR4 copies, in the git-ignored scratch folder)\n")
t1 = D['dr4']['T1']; t2 = D['dr4']['T2']
w("T1 planted axis (l, b) = (90, 0). T1a (literal: v_perp x 1.05 on every pair perpendicular to it) is "
  "nearly degenerate with each half's anchored nuisance kappa, as noted in the criteria before running; "
  "it is reported with no weight. T1b plants only below the canonical anchor bins.\n")
w("| twin | footing | planted pairs | change of split at the planted axis | largest change in the N2 scan at | pass |")
w("|---|---|---|---|---|---|")
for form in ('T1a_literal', 'T1b_deep'):
    for fn in F:
        x = t1[form][fn]
        w(f"| {form} | {fn} | {t1[form]['n_planted']} | {x['delta_at_axis']:+.4f} | {tuple(x['argmax_scan'])} | "
          f"{'-' if x['pass_'] is None else ('PASS' if x['pass_'] else 'FAIL')} |")
for fn in F:
    x = t2[fn]
    w(f"| T2 random pa_deg | {fn} | all | split {x['split']:+.4f} +- {x['err']:.4f} | - | {'PASS' if x['pass_'] else 'FAIL'} |")
w(f"\nHarness {'VALIDATED' if (t1['pass_'] and t2['pass_']) else 'NOT VALIDATED'} (T1b and T2 both as stated). "
  "In the T1b scan the planted axis ties with its antipode (270, 0), which is the same axis.\n")

w("## What could not be checked\n")
w("- A systematic error for the split or for the main fit: none is registered; every error here is statistical.\n"
  "- Whether the per-half fits sit on the edge of the fit grid matters on DR3: both DR3 PARALLEL fits read "
  "gamma = 0.9000, the lowest grid value (GRID 0.90-1.50), so their quoted errors are truncated and the DR3 "
  "true-direction split error is smaller than the typical null-draw error. DR4's four projected fits are off the edge.\n"
  "- The N1 null keeps the pipeline's mixed-frame bearing for every direction, so it asks whether the GC "
  "direction is special under the rule as written; N5 is the only frame-consistent look, with no word.\n"
  "- The twins use the DR4 footing's recorded generator state, not a fresh `main()` run on the planted copy.\n"
  "- Correlations between draws (nearby directions share classes) are not modelled; the fractions are empirical ranks.\n")
w(f"Runtime: DR4 {D['dr4']['wall_s']:.0f} s, DR3 {D['dr3']['wall_s']:.0f} s (one `main()` each, peak RSS about 4 GB per process, read from /usr/bin/time -l in the scratch folder, "
  "two processes at nice 15). N1 and N3 at the full 200 draws.\n")
w("Files: `an1_harness.py`, `make_result.py`, `an1_dr4.out`, `an1_dr3.out`, `an1_dr4.json`, `an1_dr3.json` "
  "(every draw, the twins in `an1_dr4.json` keys T1 / T2 and in `an1_dr4.out`).")
open(os.path.join(L, 'RESULT.md'), 'w').write('\n'.join(o) + '\n')
print('\n'.join(o))
