"""Post hoc recovery of the July velocity prescriptions by the canonical DR4 estimator."""
import contextlib
import io
import json
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
import july_curve as archive

HERE = Path(__file__).resolve().parent
PIPE = archive.ROOT / 'prep_2026/gaia_dr4_prep/wide_binary_pipeline.py'
MASTER_SEED = 20261216  # Native pipeline main() default.
MASTER_SIZE = 3_000_000
N_DATA = 7416
N_REPEATS = 32
POP_SEED = 20264100
BOOT_SEED = 19620500


def draw(pipe, seed, n):
    rng = np.random.default_rng(seed)
    raw = pipe.make_population(int(n * 2.7), rng, dr4=True)
    assert len(raw['s_obs']) >= n
    index = rng.permutation(len(raw['s_obs']))[:n]
    return {k: v[index] for k, v in raw.items()}


def describe(values):
    values = np.asarray(values)
    return {'mean': float(values.mean()), 'sd': float(values.std(ddof=1)),
            'se_of_mean_given_master': float(values.std(ddof=1)/np.sqrt(len(values))),
            'q16_q50_q84': np.percentile(values, [16, 50, 84]).tolist()}


def grid_for_seed(pipe, seed):
    rng = np.random.default_rng(seed)
    master = pipe.make_population(MASTER_SIZE, rng, dr4=True)
    return pipe.model_medians(master, pipe.A0_CAN, pipe.GRID, rng), len(master['s_obs'])


def main():
    july = archive.load_module(archive.JULY)
    pipe = archive.load_module(PIPE)
    assert archive.sha(archive.JULY) == '6b8fad626067e076219f56309144b7d56c1050f129601b2d73f3286911ac3798'
    assert july.A0_FW == pipe.A0_CAN and july.GEXT_OBS_PHYS == pipe.GEXT_PHYS
    model, n_master_selected = grid_for_seed(pipe, MASTER_SEED)
    model2, n_master2_selected = grid_for_seed(pipe, MASTER_SEED+1)

    sizes = [N_DATA] * N_REPEATS + [N_DATA * 10]
    draws = [draw(pipe, POP_SEED+i, n) for i, n in enumerate(sizes)]
    y = np.concatenate([p['g_true'] / july.A0_FW for p in draws])
    e = pipe.y_extN(pipe.A0_CAN)
    levels = {'newton': 1.0, 'declared_1.137': 1.137, 'july_MG': july.fw['asy_MG'],
              'july_MI': july.fw['asy_MI'], 'july_MI_half': 1 + (july.fw['asy_MI']-1)/2}
    factors = {'newton': np.ones_like(y), 'declared_1.137': pipe.gamma_of_y(y, 1.137, e)}
    spot = np.random.default_rng(1501).choice(len(y), 256, replace=False)
    interp_checks = {}
    for label, func, cusp in [('july_MG', july.boost_MG, e), ('july_MI', july.boost_MI_perstar, 2*e)]:
        factors[label] = archive.archived_boost(func, y, e, cusp, 7001)
        direct = np.sqrt([func(v, e) for v in y[spot]])
        interp_checks[label] = float(np.max(abs(direct-factors[label][spot])))
        assert interp_checks[label] < 2e-6
    factors['july_MI_half'] = 1 + (factors['july_MI']-1)/2

    rows = []
    start = 0
    for i, (size, pop) in enumerate(zip(sizes, draws)):
        logy = np.log10(pop['g_proj'] / pipe.A0_CAN)
        result = {}
        second = {}
        for label, factor in factors.items():
            vt = archive.velocities(pop, factor[start:start+size])
            if label in ('newton', 'declared_1.137'):
                assert np.allclose(vt, pipe.vtilde_of(pop, levels[label], pipe.A0_CAN), rtol=2e-15)
            with contextlib.redirect_stdout(io.StringIO()):
                gamma, sigma, med, sig, counts = pipe.run_fit(
                    logy, vt, model, np.random.default_rng(BOOT_SEED+i), label)
            _, _, chi2, bins, kappa = pipe.fit_gamma(med, sig, model, pipe.GRID)
            result[label] = {'gamma': float(gamma), 'fit_sigma': float(sigma),
                             'kappa': float(kappa), 'n_bins': int(bins), 'chi2': float(chi2)}
            g2, s2, _, _, _ = pipe.fit_gamma(med, sig, model2, pipe.GRID)
            second[label] = {'gamma': float(g2), 'fit_sigma': float(s2)}
        rows.append({'n': size, 'population_seed': POP_SEED+i,
                     'bootstrap_seed': BOOT_SEED+i, 'fit': result, 'second_grid_fit': second})
        start += size

    summaries = {}
    for label in factors:
        fits = [row['fit'][label] for row in rows[:N_REPEATS]]
        values = np.array([f['gamma'] for f in fits])
        matched = np.array([r['fit']['declared_1.137']['gamma'] for r in rows[:N_REPEATS]])
        n0 = np.array([r['fit']['newton']['gamma'] for r in rows[:N_REPEATS]])
        large = rows[-1]['fit'][label]
        summaries[label] = {'physical_deep_limit': float(levels[label]), **describe(values),
            'mean_fit_sigma': float(np.mean([f['fit_sigma'] for f in fits])),
            'mean_minus_physical_limit': float(np.mean(values)-levels[label]),
            'paired_minus_declared': describe(values-matched), 'paired_minus_newton': describe(values-n0),
            'lower_upper_grid_hits': [int(np.sum(values==e)) for e in (pipe.GRID[0], pipe.GRID[-1])],
            'large_independent': large}
    controls = {}
    for name in ('newton', 'declared_1.137'):
        s = summaries[name]
        mismatches = [r['population_seed'] for r in rows if abs(r['fit'][name]['gamma']-levels[name]) >= max(2*r['fit'][name]['fit_sigma'],0.02)]
        controls[name] = {'mean_within_two_mc_se_or_one_grid_step':
            abs(s['mean_minus_physical_limit']) <= max(2*s['se_of_mean_given_master'],0.0025),
            'native_gate_failed_population_seeds_including_large': mismatches}

    secondary = {}
    for name in factors:
        g2 = np.array([row['second_grid_fit'][name]['gamma'] for row in rows[:-1]])
        g1 = np.array([row['fit'][name]['gamma'] for row in rows[:-1]])
        gtemplate = np.array([row['second_grid_fit']['declared_1.137']['gamma'] for row in rows[:-1]])
        secondary[name] = {**describe(g2), 'change_from_native_grid': describe(g2-g1),
                           'paired_minus_declared': describe(g2-gtemplate),
                           'large_independent': rows[-1]['second_grid_fit'][name]}
        if name in controls:
            failed = [row['population_seed'] for row in rows
                      if abs(row['second_grid_fit'][name]['gamma']-levels[name]) >=
                      max(2*row['second_grid_fit'][name]['fit_sigma'], 0.02)]
            secondary[name]['native_gate_failed_population_seeds_including_large'] = failed
    output = {'status': 'post hoc canonical synthetic population; no release label',
        'a0': pipe.A0_CAN, 'external_physical': july.GEXT_OBS_PHYS,
        'master_seed': MASTER_SEED, 'master_generated': MASTER_SIZE,
        'master_selected': n_master_selected, 'number_of_data_sized_draws': N_REPEATS,
        'data_sized_draw': N_DATA, 'independent_large_draw': sizes[-1],
        'method': 'Native model_medians, run_fit and 200 bootstraps. Independent draws; matched stars/noise and bootstrap seeds across laws. One common finite master for the primary result. The alternate grid checks master dependence using the same mock data and medians. Equal-mass July response applied to the total true internal acceleration of each mock pair before adding the native noise.',
        'interpolation_max_absolute_velocity_factor_error_256_independent_points': interp_checks,
        'inputs_sha256': {str(p.relative_to(archive.ROOT)):archive.sha(p) for p in
                          (archive.JULY,PIPE,Path(archive.__file__), Path(__file__).resolve())},
        'summaries': summaries, 'controls': controls, 'rows': rows,
        'master_sensitivity': {'seed': MASTER_SEED+1, 'n_selected': n_master2_selected,
                               'summaries': secondary}}
    (HERE/'july_recovery.json').write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
    for name,s in summaries.items():
        print(name, 'mean, sd, se, 10x check:', *(round(s[k],5) for k in ('mean','sd','se_of_mean_given_master')), round(s['large_independent']['gamma'],5))
    print('controls:', controls)


if __name__ == '__main__':
    main()
