"""Post hoc shape diagnostic plus primary comparisons for new snapshot suites."""
import argparse
import gzip
import json
from pathlib import Path
import numpy as np

from compare import G, suite, invert_radius, load_sparc


def shape(sample, snap, i, ref):
    radius = snap['r']
    shell = (radius >= 10) & (radius <= 30)
    x = np.log10(radius[shell])
    mb, md, field = (snap[k][i, shell] for k in ('mb','md','mfield'))
    names, (r, obs, mstars, mhi, vstars2, vgas2) = sample
    use = ((abs(np.log10((mstars + mhi)/ref['compact'])) <= .05)
           & (vstars2 + vgas2 > 0))
    logr = np.log10(r[use])
    logv = np.log10(obs[use])
    disk2 = vstars2[use] + vgas2[use]
    enclosed = 10**np.interp(logr, x, np.log10(mb + md + field))
    baryon = 10**np.interp(logr, x, np.log10(mb))
    sim = np.log10(G*enclosed/r[use])/2
    swapped = np.log10(disk2 + G*(enclosed-baryon)/r[use])/2
    matched, _ = invert_radius(x, np.log10(G*mb)-2*x, np.log10(disk2)-logr)
    equiv = (np.interp(matched, x, np.log10(G*(mb+md+field))-2*x)+logr)/2

    slopes = {}
    for galaxy, target in ref['primary']['slope_error'].items():
        points = np.flatnonzero(names[use] == galaxy)
        lo, hi = points[np.argmin(logr[points])], points[np.argmax(logr[points])]
        assert logr[hi]-logr[lo] >= np.log10(1.5)
        def slope(y):
            return (y[hi]-y[lo])/(logr[hi]-logr[lo])
        centered = logr[points] - logr[points].mean()
        def fit(y):
            return (centered @ y[points]) / (centered @ centered)
        assert abs(slope(sim)-slope(logv)-target)<1e-11
        vals = dict(n=len(points), start=r[use][lo], end=r[use][hi],
                    slope_obs=slope(logv), slope_host=slope(sim),
                    residual_host=target, residual_disk=slope(swapped-logv),
                    ols_host=fit(sim-logv), ols_disk=fit(swapped-logv))
        if np.isfinite(matched[[lo,hi]]).all():
            vals['residual_forcematch'] = slope(equiv-logv)
        slopes[galaxy] = vals
    return slopes


def run(sources):
    sample = load_sparc()
    results = []
    for path in sources:
        summary = suite(path)
        with np.load(path) as loaded:
            data = dict(loaded)
        for i, row in enumerate(summary):
            row['suite'] = path.parent.name
            if 'primary' in row:
                row['shape'] = shape(sample, data, i, row)
            results.append(row)
    assert len({(x['name'], x['z']) for x in results}) == len(results)
    return results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('snapshots', type=Path, nargs='+')
    parser.add_argument('result', type=Path)
    args = parser.parse_args()
    data = json.dumps(run(args.snapshots), allow_nan=False).encode('utf8')
    args.result.write_bytes(gzip.compress(data, mtime=0))
