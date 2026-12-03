"""Treat uncaptured baryons as unobserved in the SPARC baryon proxy."""
import gzip
import json
import sys

import numpy as np

from compare import G, compare, load_sparc


def run(sources):
    sample = load_sparc()
    results = {}
    for source in sources:
        with np.load(source) as data:
            use = (data['r'] >= 10) & (data['r'] <= 30)
            r = data['r'][use]
            for i, name in enumerate(data['name']):
                compact = data['compact'][i]
                if compact <= 0:
                    continue
                mass = sum(data[k][i, use] for k in ('mb', 'md', 'mfield'))
                assert np.all(mass > 0) and name not in results
                visible = np.log10(G * compact / r**2)
                total = np.log10(G * mass / r**2)
                results[str(name)] = compare(sample, compact, np.log10(r), visible, total)
    return results


if __name__ == '__main__':
    data = json.dumps(run(sys.argv[1:-1]), allow_nan=False).encode('utf8')
    with open(sys.argv[-1], 'wb') as out:
        out.write(gzip.compress(data, mtime=0))
