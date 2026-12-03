"""Test the variational conditions for the July equal-mass relative acceleration."""
import json
from mpmath import iv, mp


class Jet:
    """Coefficients through t squared, enclosed by interval arithmetic."""

    def __init__(self, a, b=0, c=0):
        self.a, self.b, self.c = map(iv.mpf, (a, b, c))

    def __add__(self, other):
        return Jet(self.a + other.a, self.b + other.b, self.c + other.c)

    def __neg__(self):
        return Jet(-self.a, -self.b, -self.c)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        return Jet(self.a * other.a,
                   self.a * other.b + self.b * other.a,
                   self.a * other.c + self.b * other.b + self.c * other.a)

    def inverse(self):
        first = 1 / self.a
        second = -self.b * first / self.a
        return Jet(first, second, -(self.c * first + self.b * second) / self.a)

    def sqrt(self):
        first = iv.sqrt(self.a)
        second = self.b / (2 * first)
        return Jet(first, second, (self.c - second * second) / (2 * first))


def determinant(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a * (e*i - f*h) + b * (f*g - d*i) + c * (d*h - e*g)


def interval_test(external, newton):
    one, zero = Jet(1), Jet(0)
    identity = [[one, zero], [zero, one]]
    r0 = iv.mpf(3)/2
    b0 = 1/(r0*r0)
    magnitude = iv.sqrt(external*external + b0*b0)
    factor = 1 if newton else iv.sqrt(1 + 1/magnitude)
    # q(0)=(3/2,0), q'(0)=(-1/2,1), q''(0)=(-2 b0 nu,0).
    q = [Jet(r0, -iv.mpf(1)/2, -b0*factor), Jet(0, 1)]
    radius = (q[0]*q[0] + q[1]*q[1]).sqrt()
    inv_r = radius.inverse()
    inv_r3 = inv_r * inv_r * inv_r
    n = [component * inv_r for component in q]
    b = [component * inv_r3 for component in q]
    direction = [[(identity[i][j] - Jet(3)*n[i]*n[j])*inv_r3
                  for j in range(2)] for i in range(2)]

    def response_jacobian(u):
        if newton:
            return identity
        s = (u[0]*u[0] + u[1]*u[1]).sqrt()
        nu = (one + s.inverse()).sqrt()
        # d(nu)/ds divided by s = -1/(2 s^3 nu).
        slope = -(Jet(2) * s*s*s * nu).inverse()
        return [[nu*identity[i][j] + slope*u[i]*u[j] for j in range(2)]
                for i in range(2)]

    plus = response_jacobian([b[0], Jet(external) + b[1]])
    minus = response_jacobian([-b[0], Jet(external) - b[1]])
    jac = [[-sum(((plus[i][k] + minus[i][k])*direction[k][j] for k in range(2)),
                 zero) for j in range(2)] for i in range(2)]
    entries = [jac[0][1], jac[1][1] - jac[0][0], -jac[1][0]]
    rows = [[getattr(entry, coefficient) for entry in entries]
            for coefficient in ('a', 'b', 'c')]
    return determinant(rows), rows


def numerical_check(external):
    # Independently differentiate the force itself with mpmath, then differentiate
    # the resulting Jacobian along the orbit to obtain the three conditions.
    def force(x, z):
        r = mp.sqrt(x*x + z*z)
        p, q = x/r**3, z/r**3
        def response(i, j):
            return mp.sqrt(1+1/mp.sqrt(i*i+j*j))*mp.matrix([i, j])
        return response(-p, external-q) - response(p, external+q)

    x0 = mp.mpf(3)/2
    initial_acceleration = force(x0, 0)
    # Cauchy coefficients on two small complex circles differentiate the force
    # without using the jet algebra or the explicit analytic input Jacobian.
    h = mp.mpf('0.0001')
    roots = [mp.expjpi(2*mp.mpf(i)/16) for i in range(16)]
    def entries(t):
        x = x0-t/2+t*t*initial_acceleration[0]/2
        z = t+t*t*initial_acceleration[1]/2
        j = mp.matrix(2, 2)
        for direction in range(2):
            column = sum((force(x+(direction==0)*h*w,z+(direction==1)*h*w)/w
                          for w in roots), mp.matrix(2,1))/(h*len(roots))
            for i in range(2):
                j[i,direction] = column[i]
        return (j[0,1], j[1,1]-j[0,0], -j[1,0])
    samples = [entries(h*w) for w in roots]
    return mp.re(mp.det(mp.matrix([[sum(row[k]/w**order for row,w in zip(samples,roots))
                                    /(h**order*len(roots)) for k in range(3)]
                                  for order in range(3)])))


def interval_string(value):
    return str(value)


def run():
    iv.dps, mp.dps = 45, 65
    output = {}
    for tag, scale in [('canonical', '9.36e-11'), ('alternate', '1.13e-10')]:
        def external(ctx):
            y = ctx.mpf('1.9')*ctx.mpf('9.36e-11')/ctx.mpf(scale)
            return (ctx.sqrt(1+4*y*y)-1)/2
        e = external(iv)
        det, rows = interval_test(e, newton=False)
        assert det > 0 or det < 0
        independent = numerical_check(external(mp))
        assert det.a <= iv.mpf(mp.nstr(independent,60)) <= det.b
        control, control_rows = interval_test(e, newton=True)
        assert control.a <= 0 <= control.b
        assert all((row[0]+row[2]).a <= 0 <= (row[0]+row[2]).b for row in control_rows)
        length_au = (mp.sqrt(mp.mpf('6.674e-11')*mp.mpf('1.989e30')*
                              mp.mpf('0.75')/mp.mpf(scale))/mp.mpf('1.496e11'))
        output[tag] = dict(separation_au=float(mp.mpf('1.5')*length_au),
                           external_newtonian_over_a0=str(e),
                           rows=[[interval_string(v) for v in row] for row in rows],
                           determinant=str(det), independent=mp.nstr(independent,55),
                           newton_control=str(control))
    return output


if __name__ == '__main__':
    print(json.dumps(run(), indent=2))
