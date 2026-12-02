"""Exact certificates for simultaneous 1/3/5/7 streams with identical focal histories."""
import json
from pathlib import Path
import sys

import sympy as sp

Q = sp.Rational
q, u, t = sp.symbols("q u t", real=True)
x_num = q * sp.prod(q**2-j**2 for j in (1, 2, 3))
x_den = sp.prod(q**2+j**2 for j in (1, 2, 3))
x = x_num / x_den
j_num = sp.Poly(sp.factor(x.diff(q)*x_den**2), q)
critical_in_u = sp.Poly(sum(coef*u**(power[0]//2) for power, coef in j_num.terms()), u)
tolerance = Q(1, 10**12)


def times(a, b):
    endpoints = [v*w for v in a for w in b]
    return min(endpoints), max(endpoints)


def value_enclosure(interval):
    """Rational interval image; encloses the interior extremum too."""
    lo, hi = interval
    assert lo > 0
    squared = (lo**2, hi**2)
    result = interval
    for j in (1, 2, 3):
        # (u-j^2)/(u+j^2) is strictly increasing on u>=0.
        factor = tuple((s-j**2)/(s+j**2) for s in squared)
        result = times(result, factor)
    return result


def string_interval(interval):
    return list(map(str, interval))


def check():
    critical = []
    assert sp.gcd(j_num, j_num.diff()).degree() == 0
    assert critical_in_u.count_roots(0, sp.oo) == 3
    for interval, mult in j_num.intervals(eps=tolerance):
        if interval[0] <= 0:
            continue
        assert mult == 1 and j_num.count_roots(*interval) == 1
        low, high = value_enclosure(interval)
        assert low*high > 0
        absolute = tuple(sorted((abs(low), abs(high))))
        assert absolute[1]-absolute[0] < Q(1, 10**10)
        critical.append(dict(positive_q=string_interval(interval),
                             signed_X=string_interval((low, high)),
                             positive_fold_value=string_interval(absolute),
                             approximate_positive_value=float(sum(absolute)/2)))
    bands = [tuple(map(Q, row["positive_fold_value"])) for row in critical]
    assert bands[0][0] > bands[1][1] and bands[1][0] > bands[2][1]
    probes = []
    for level, n in zip(map(Q, ("0.30", "0.15", "0.085", "0.05")), (1, 3, 5, 7)):
        polynomial = sp.Poly(x_num-level*x_den, q)
        assert sp.gcd(polynomial, polynomial.diff()).degree() == 0
        assert polynomial.count_roots(-sp.oo, sp.oo) == n
        signs = []
        for interval, mult in polynomial.intervals(eps=tolerance):
            assert mult == 1 and j_num.count_roots(*interval) == 0
            sign = int(sp.sign(j_num.eval(sum(interval)/2)))
            signs.append(sign)
        assert len(signs) == n and sum(signs) == 1
        probes.append(dict(x=str(level), streams=n, orientations=signs, signed_degree=sum(signs)))
    # In the active interval p'=X'-1. Reduce the ray Jacobian at all critical labels.
    jp = j_num.as_expr()/x_den**2-1
    residual = sp.factor((1+t*jp-(1-t))*x_den**2)
    assert sp.rem(residual, j_num.as_expr(),q) == 0
    assert x.subs(q,4) > Q(3,10) and j_num.count_roots(4, sp.oo) == 0
    return dict(derivative_numerator=str(j_num.as_expr()), positive_critical=critical,
                probes=probes, radial_tangent_at_all_three=["1-t","-1"],
                residual_mod_critical_polynomial="0", cutoff_X4=str(x.subs(q,4)),
                sympy=sp.__version__)


if __name__ == "__main__":
    output = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_suffix(".json")
    output.write_text(json.dumps(check(), indent=2)+"\n")
