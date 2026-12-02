"""Forward the original July force prescriptions through the existing DR4 separation statistic."""
import contextlib
import hashlib
import importlib.util
import io
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
JULY = ROOT / 'real_research/reviews/wb_dr4_prereg_framework_curve.py'
DP8 = ROOT / 'dr4_push_2026_11_05/DP8_release_path_wiring/dp8_sepbins.py'
RELEASE = ROOT / 'dr4_push_2026_11_05/DP3_release_day/release_2026_12_02'
DATA = RELEASE / 'wide_binaries_dr4.csv'
BINS = RELEASE / 'sepbins_dr4.json'


def load_module(path):
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    with contextlib.redirect_stdout(io.StringIO()):
        spec.loader.exec_module(module)
    return module


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def archived_boost(fn, y, y_ext, cusp, n):
    # Near cancellation the historical 4,001-point angular average can vary
    # sharply. Evaluate the original function directly in that neighborhood.
    logy = np.log(y)
    grid = np.linspace(logy.min(), logy.max(), n)
    table = np.array([fn(v, y_ext) for v in np.exp(grid)])
    force = np.interp(logy, grid, table)
    near = abs(y/cusp - 1) < .0075
    force[near] = [fn(v, y_ext) for v in y[near]]
    return np.sqrt(force)


def velocities(pop, factor):
    x = pop['pmx'] * factor + pop['npmx']
    y = pop['pmy'] * factor + pop['npmy']
    return np.hypot(x, y) * 4.74e3 * (pop['d_obs'] / 1000.) / pop['vc_obs']


def analyze(seed, dp8, july, registered):
    pipe = dp8.wbp
    if seed == dp8.POPSEED:
        pop, sk, v0 = dp8.model_population()
    else:
        pop = pipe.make_population(dp8.NPOP, np.random.default_rng(seed), dr4=True)
        sk = pop['s_obs'] / pipe.KAU
        v0 = velocities(pop, 1.)
    data_sep, data_v = dp8.read_catalogue(DATA)
    obs = dp8.sepbins_data(data_sep, data_v, sk, v0)
    measured = np.array([r['ratio'] for r in obs]); errors = np.array([r['sig_med'] for r in obs])
    if seed == dp8.POPSEED:
        for row, orig in zip(obs, registered['rows']):
            assert all(row[k] == orig[k] for k in ('n', 'n_model'))
            assert all(abs(row[k] - orig[k]) < 2e-14 for k in ('ratio', 'sig_med'))
    masks = [(sk >= lo) & (sk < hi) for lo, hi in zip(dp8.EDGES[:-1], dp8.EDGES[1:])]
    med0 = np.array([np.median(v0[m & (v0 < pipe.VTCAP)]) for m in masks])

    def score(factor):
        v = velocities(pop, factor)
        pred = np.array([np.median(v[m & (v < pipe.VTCAP)]) for m in masks])/med0 - 1
        pull = (measured - pred)/errors
        return dict(predicted=pred.tolist(), pull=pull.tolist(), chi2_diagonal=float(pull @ pull))

    y = pop['g_true']/july.A0_FW
    e = july.y_newt_from_obs(july.GEXT_OBS_PHYS/july.A0_FW)
    template = pipe.gamma_of_y(y, 1.137, e)
    assert np.allclose(velocities(pop,1.),v0,rtol=3e-15)
    result = {'newton': score(1.), 'declared_1.137': score(template)}
    level_change = {}
    for name, fn, cusp in [('july_MG',july.boost_MG,e), ('july_MI',july.boost_MI_perstar,2*e)]:
        coarse = archived_boost(fn,y,e,cusp,3501)
        fine = archived_boost(fn,y,e,cusp,7001)
        a, b = score(coarse), score(fine)
        delta = max(abs(np.array(a['predicted']) - b['predicted']))
        assert delta < 2e-5
        level_change[name] = delta
        result[name] = b
        if name == 'july_MI':
            result['july_MI_half_dilution'] = score(1. + .5 * (fine-1.))
    assert max(abs(np.array(result['newton']['predicted']))) < 2e-14
    return dict(seed=seed,selected=len(sk),observed=measured.tolist(),errors=errors.tolist(),
                rows=result,max_bin_change_double_table=level_change)


def main():
    assert sha(JULY) == '6b8fad626067e076219f56309144b7d56c1050f129601b2d73f3286911ac3798'
    registered=json.loads(BINS.read_text()); assert sha(DATA)==registered['catalogue_sha256']
    dp8, july = load_module(DP8), load_module(JULY)
    results = [analyze(seed,dp8,july,registered) for seed in [dp8.POPSEED, dp8.POPSEED+1]]
    paths=[JULY, DP8, DATA, BINS, Path(dp8.wbp.__file__),Path(__file__).resolve()]
    result=dict(n_pairs=registered['n_catalogue'],comparisons=results,edges=dp8.EDGES,
                inputs={str(p.relative_to(ROOT)):sha(p) for p in paths})
    (HERE/'july_curve.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for r in results:
        print(r['seed'],{k:round(v['chi2_diagonal'],3) for k,v in r['rows'].items()})


if __name__ == '__main__':
    main()
