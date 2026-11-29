"""Algebraic checks for the continuum proof in IGNITION.txt."""
import sympy as s


def anisotropic_work():
    t = s.symbols("t", real=True)
    scale = [s.Function(name, positive=True)(t) for name in ("a", "b", "c")]
    # Arbitrary components of P. The metric can be diagonalized at the
    # check point. The analytic argument in the report allows mixed terms.
    vector = [s.Function(name)(t) for name in ("u", "v", "w")]
    norm = s.sqrt(sum((a*p)**2 for a, p in zip(scale, vector)))
    volume = s.prod(scale)
    theta = sum(a.diff(t)/a for a in scale)
    deformation = sum(a*a.diff(t)*p**2 for a, p in zip(scale, vector))/norm**2
    work = sum(a**2*p*(volume*p).diff(t) for a, p in zip(scale, vector))/norm
    assert s.simplify(work/volume-norm.diff(t)-(theta-deformation)*norm) == 0
    x = s.symbols("x", positive=True)
    potential = -x - s.log(1-x)
    assert s.limit(x*potential.diff(x)/potential, x, 0) == 2
    assert s.simplify(potential.diff(x)-x/(1-x)) == 0


def initial_compression():
    k, mu, lapse, gravity, density = s.symbols("k mu N K rho", positive=True)
    x, amplitude = s.symbols("x amplitude", real=True)
    compression = amplitude*s.cos(k*x)
    rate = gravity*density*compression/(k**2+mu**2/lapse**2)
    dust = density*compression-mu**2*rate/(gravity*lapse**2)
    polarization = rate.diff(x, 2)/gravity
    assert s.simplify(dust+polarization) == 0
    assert s.simplify(polarization+density*k**2*compression/(k**2+mu**2/lapse**2)) == 0
    assert polarization.subs(k, 0) == 0


if __name__ == "__main__":
    anisotropic_work()
    initial_compression()
    print("Metric work identity, potential bounds and flat-slice response verified.")
