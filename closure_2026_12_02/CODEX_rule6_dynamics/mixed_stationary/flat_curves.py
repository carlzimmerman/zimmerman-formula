"""Reproduce FLAT_CURVES.md's sufficient exclusions. Run with Python 3."""
from decimal import Decimal, ROUND_CEILING, localcontext


D = Decimal


def log_width(m, M, h):
    """Upper bound from the pair a, a exp(h) and the positive outer face."""
    numerator = (1 + 2*M)/(1 + 2*m) - (-2*(1+M)*h).exp()
    denominator = 1 - (-2*h).exp()
    return h + (numerator / denominator).ln()/(2*m)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 65
        nominal = D("0.001")**2
        exact = (1+nominal).ln()/(2*nominal)
        for s in (nominal, D("0.1"), D("0.9")):
            limit = (1+s).ln()/(2*s)
            assert 0 < log_width(s,s,D("1e-15")) - limit < D("1e-14")
        print("Constant-speed radius ceiling:", exact.exp())
        print("speed tolerance | h | log-width upper bound | radius upper bound | rounded up")
        for tolerance, witness in (("0.01","0.192"),("0.02","0.271"),("0.05","0.431"),("0.10","0.628")):
            d, h = D(tolerance), D(witness)
            m, M = nominal*(1-d)**2, nominal*(1+d)**2
            width = log_width(m,M,h)
            radius = width.exp()
            upper = radius.quantize(D(".001"), rounding=ROUND_CEILING)
            # At the displayed exclusion, even the most favorable band
            # envelope fails the original three-radius necessary condition.
            a_over_y_sq = (-2*h).exp()
            lhs = (1+2*m)*(1-a_over_y_sq)*(2*m*(upper.ln()-h)).exp()
            rhs = 1+2*M-a_over_y_sq*(1+2*m)*(-2*M*h).exp()
            assert upper.ln() > h and lhs > rhs
            print(f"{d:.0%} | {h} | {width:.10f} | {radius:.10f} | {upper}")
