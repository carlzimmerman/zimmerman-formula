"""Mass-matched comparison of a saved exchange snapshot suite to SPARC."""
import argparse
import gzip
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[2] / 'reviews/ugc08286_profile_2026_10_20/data'
G = 4.30091e-6  # kpc (km/s)^2 / Msun


def data_rows(path):
    return [line.split() for line in path.read_text().splitlines()
            if line.strip() and not line.startswith('#')]


def load_sparc():
    sample = {row[0]: row for row in data_rows(DATA / 'SPARC_Lelli2016c.mrt')[-175:]}
    bulges = {name: float(lum) for name, lum in data_rows(HERE / 'Bulges.mrt')}
    assert sample.keys() == bulges.keys() and len(sample) == 175
    models = data_rows(DATA / 'MassModels_Lelli2016c.mrt')
    models = [row for row in models if row[0] in sample]
    assert len(models) == 3391 and {row[0] for row in models} == set(sample)

    points = []
    for name, *row in models:
        dist, r, obs, err, gas, disk, bul, _, _ = map(float, row)
        gal = sample[name]
        assert dist == float(gal[2])
        if int(gal[17]) > 2 or float(gal[5]) < 30 or not 10 <= r <= 30:
            continue
        if obs <= 0 or err > .1 * obs:
            continue
        assert 0 <= bulges[name] <= float(gal[7])
        stars = (.5 * (float(gal[7]) - bulges[name]) + .7 * bulges[name]) * 1e9
        neutral = 1.33e9 * float(gal[13])
        stellar_v2 = .5 * disk * abs(disk) + .7 * bul * abs(bul)
        points.append((name, r, obs, stars, neutral, stellar_v2, gas * abs(gas)))
    names, *values = zip(*points)
    assert (len(points), len(set(names))) == (748, 90)
    return np.array(names), np.array(values)


def stats(names, delta):
    """Equal galaxy weights. Scatter includes the within-galaxy variation."""
    galaxies, indices, counts = np.unique(names, return_inverse=True, return_counts=True)
    if not len(galaxies):
        return dict(n=0, points=0)
    means = np.bincount(indices, weights=delta) / counts
    weights = 1 / counts[indices] / len(galaxies)
    mean = means.mean()
    assert np.isclose(mean, weights @ delta, atol=1e-13)
    return dict(n=len(galaxies), points=len(names), mean_dex=mean,
                sd_dex=np.sqrt(weights @ (delta - mean)**2),
                galaxy_sd_dex=means.std(), rms_dex=np.sqrt(weights @ delta**2),
                galaxy_means=dict(zip(galaxies, means)))


def invert_radius(x, y, targets):
    """All arguments in log10. Return a radius only for a unique crossing."""
    ans = np.full(len(targets), np.nan)
    ambiguous = 0
    for i, target in enumerate(targets):
        if np.any((y[:-1] == target) & (y[1:] == target)):
            ambiguous += 1
            continue
        knots = np.flatnonzero(y == target)
        j = np.flatnonzero((y[:-1] - target) * (y[1:] - target) < 0)
        if len(j) + len(knots) == 1:
            if len(knots):
                ans[i] = x[knots[0]]
            else:
                k = j[0]
                ans[i] = x[k] + (target-y[k]) * (x[k+1]-x[k]) / (y[k+1]-y[k])
        elif len(j) + len(knots) > 1:
            ambiguous += 1
    use = np.isfinite(ans)
    assert np.allclose(np.interp(ans[use], x, y), targets[use], atol=1e-12, rtol=0)
    return ans, ambiguous


def compare(sample, mass, x, bar, total, width=.05, stars=1.):
    names, (r, obs, mstars, mhi, vstars2, vgas2) = sample
    delta_m = np.log10((stars*mstars + mhi)/mass)
    gbar = (stars*vstars2 + vgas2)/r
    selected = (abs(delta_m) <= width) & (gbar > 0)
    ids = names[selected]
    lr = np.log10(r[selected])
    lb = np.log10(gbar[selected])
    observed = np.log10(obs[selected]**2/r[selected])
    delta = np.interp(lr, x, total) - observed
    delta_b = np.interp(lr, x, bar) - lb
    close = abs(delta_b) <= .05
    matched, ambiguous = invert_radius(x, bar, lb)
    valid = np.isfinite(matched)
    delta_acc = np.interp(matched[valid], x, total) - observed[valid]
    inner = lr < np.log10(20)
    slope_error = []
    slope_ids = []
    for name in np.unique(ids):
        ix = np.flatnonzero(ids == name)
        i, j = ix[np.argmin(lr[ix])], ix[np.argmax(lr[ix])]
        if lr[j]-lr[i] >= np.log10(1.5):
            slope_ids.append(name)
            slope_error.append((delta[j]-delta[i]) / (2*(lr[j]-lr[i])))
    return dict(speed=stats(ids, delta/2),
                speed_inner=stats(ids[inner], delta[inner]/2),
                speed_outer=stats(ids[~inner], delta[~inner]/2),
                slope_error=dict(zip(slope_ids, slope_error)),
                baryon_force=stats(ids, delta_b),
                simultaneous_acceleration=stats(ids[close], delta[close]),
                matched_acceleration=stats(ids[valid], delta_acc),
                radial_displacement=stats(ids[valid], matched[valid]-lr[valid]),
                ambiguous=ambiguous)


def controls():
    x = np.log10([10., 20., 30.])
    # Point mass with a factor-two gravity enhancement.
    bar = np.log10(G*5e10) - 2*x
    radii = np.array([11., 18., 27.])
    expected = np.sqrt(2*G*5e10/radii)
    sample = (np.array(['a','a','b']), (radii, expected, 5e10, 0, G*5e10/radii, 0))
    case = compare(sample, 5e10, x, bar, bar + np.log10(2))
    assert case['speed']['rms_dex'] < 1e-14
    assert case['matched_acceleration']['points'] == 3
    assert case['matched_acceleration']['rms_dex'] < 1e-14
    assert stats(sample[0], np.array([1., 1., -1.]))['mean_dex'] == 0
    inv, ambiguity = invert_radius(x, np.array([0., 1., 0.]), np.array([.5,1.,2.]))
    assert ambiguity == 1 and np.isfinite(inv).tolist() == [False, True, False]


def suite(snapshot):
    controls()
    sample = load_sparc()
    with np.load(snapshot) as loaded:
        data = dict(loaded)
    radius = data['r']
    assert np.all(np.diff(radius)>0) and 10 in radius and 30 in radius
    use = (radius>=10) & (radius<=30)
    r = radius[use]
    x = np.log10(r)
    out = []
    for i, name in enumerate(data['name']):
        compact = data['compact'][i]
        row = dict(name=str(name), z=data['z'][i], compact=compact)
        out.append(row)
        if compact <= 0:
            row['skipped'] = 'No compact mass for matching'
            continue
        mb = data['mb'][i,use]
        mass = mb + data['md'][i,use] + data['mfield'][i,use]
        assert np.all(mb>=compact*(1-1e-9)) and np.all(mass>0)
        bar = np.log10(G*mb/r**2)
        total = np.log10(G*mass/r**2)
        row['enclosed_to_compact'] = (mb[[0,-1]] / compact).tolist()
        row['speed_10_20_30'] = (10**(.5*np.interp(np.log10([10.,20.,30.]),x,x+total))).tolist()
        row['background_fraction_max'] = float(np.max(abs(
            mass - data['mex'][i,use] - data['mfield'][i,use])/mass))
        row['primary'] = compare(sample, compact, x, bar, total)
        row['wide'] = compare(sample, compact, x, bar, total, width=.10)
        row['low_ml'] = compare(sample, compact, x, bar, total, stars=.8)
        row['high_ml'] = compare(sample, compact, x, bar, total, stars=1.2)
        row['mass30'] = compare(sample, mb[-1], x, bar, total)
        thin = np.unique(np.r_[np.arange(0, len(r), 2), len(r)-1])
        row['thin'] = compare(sample, compact, x[thin], bar[thin], total[thin])
        v = row['primary']['speed']
        a = row['primary']['matched_acceleration']
        print(name, round(compact/1e10,3), v['n'], round(v.get('mean_dex',np.nan),4),
              a['n'], round(a.get('mean_dex',np.nan),4))
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('snapshots', type=Path, nargs='+')
    parser.add_argument('result', type=Path)
    args = parser.parse_args()
    results = [row for source in args.snapshots for row in suite(source)]
    assert len({(row['name'],row['z']) for row in results}) == len(results)
    data = json.dumps(results, allow_nan=False).encode('utf8')
    args.result.write_bytes(gzip.compress(data, mtime=0))
