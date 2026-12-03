"""Robustness checks and empirical extended-source fit to bound.py vectors."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq, nnls, minimize_scalar
from scipy.stats import chi2
from scipy.integrate import quad


folder = Path(__file__).resolve().parent
old = json.loads((folder / "run/result.json").read_text())
data = np.array(old["data"])
r = np.tile(old["radius_mpc"], 4)
path = Path("real_research/data/lensing_rar/brouwer2021_rar")
cv = np.loadtxt(path / "Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt")
# Independently reconstruct covariance by row labels.
labels = sorted(set((mass, rad) for mass, rad in cv[:, (0, 2)] if rad >= .08))
lookup = {p: j for j, p in enumerate(labels)}
C = np.zeros((len(labels), len(labels)))
for m, n, x, y, c, _, bias in cv:
    if x >= .08 and y >= .08:
        C[lookup[m, x], lookup[n, y]] = c / bias
sigma = np.sqrt(C.diagonal())
Q = C / sigma[:, None] / sigma
L = np.linalg.cholesky(Q)
evals = np.linalg.eigvalsh(Q)
result = {"correlation_eigen_range": evals[[0, -1]].tolist(), "cases": {}}
edges = np.geomspace(.03, 3, 16)
left = np.tile(edges[3:-1], 4)
right = np.tile(edges[4:], 4)
assert np.allclose(r, (left+right)/2, rtol=5e-5)
area = 2*r**2*np.log(right/left)/(right**2-left**2)
mean = r**2 * ((right-r)/left**2 + (r-left)/right**2)/(right-left)
inner_edge = (r/left)**2
groups = np.tile([0,0,1,1,2,2,3,3,3,4,4,4], 4)


def fit(base, exponent):
    precision = np.linalg.inv(C)
    def trial(scale, full=False):
        profile = (mass / 1e12)**exponent * r**2/(np.pi*(r**2+scale**2)**2)
        amplitude = max(0., profile @ precision @ (data-base) / (profile @ precision @ profile))
        model = base + amplitude*profile
        delta = data-model
        score = delta @ precision @ delta
        if not full:
            return score
        z = []
        for j in range(5):
            sel = groups == j
            vec = np.linalg.solve(C[np.ix_(sel, sel)], model[sel])
            z.append(delta[sel] @ vec / np.sqrt(model[sel] @ vec))
        return dict(core_mpc=scale, mass_1e12=amplitude, chi2=score, group_z=z)
    grid = np.geomspace(.05, 5, 151)
    i = np.argmin([trial(x) for x in grid])
    opt = minimize_scalar(trial, method="bounded",
                          bounds=(grid[max(i-1, 0)], grid[min(i+1, len(grid)-1)]))
    assert opt.success
    return trial(opt.x, True)


for key, row in old["cases"].items():
    extra = np.array(row["environment"])
    base = np.array(row["baseline_host"]) + extra
    mass = np.repeat(row["mass_msun"], len(r)//4)
    cap = mass/(1e12*np.pi*r**2)
    def floor(factor, diagonal=False):
        short = (data - extra - factor*cap) / sigma
        if diagonal:
            return np.sum(np.maximum(0., short)**2)
        w = nnls(L.T, np.linalg.solve(L, short))[0]
        # Direct dual value valid even if optimum not attained.
        return 2 * (w @ short) - w @ Q @ w
    assert np.isclose(floor(1), row["bound"], rtol=1e-9)
    minimum = brentq(lambda x: floor(x) - old["threshold"], 1, 100)
    result["cases"][key] = dict(minimum=minimum, area=floor(area),
        conditional_mean=floor(mean), arbitrary_radii=floor(inner_edge),
        independent=floor(1, diagonal=True),
        weighted_sigma_inflation=np.sqrt(row["bound"]/old["threshold"]),
        fit_equal=fit(base, 0), fit_proportional=fit(base, 1))

# Cross-check the Plummer column by independent line-of-sight quadrature.
for rad in old["radius_mpc"]:
    a = .6
    surface = lambda x: quad(lambda z: 3*a*a / (2*np.pi*(x*x+z*z+a*a)**2.5), 0, np.inf)[0]
    esd = 2*quad(lambda x: x*surface(x), 0, rad)[0]/rad**2 - surface(rad)
    assert np.isclose(esd, rad**2 / (np.pi*(rad**2+a*a)**2), rtol=1e-7)

report = json.dumps(result, indent=2)
if len(sys.argv) == 1:
    print(report)
else:
    with open(sys.argv[1], "x") as output:
        print(report, file=output)
