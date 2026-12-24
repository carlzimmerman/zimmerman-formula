"""T25: is there an exact signal whose information is the push's energy? Modes of power 1/t, spread n(t) = 2 sqrt(t)/(pi (1+t)^2).
Checked separately with mpmath at 30 digits: number of modes 1, power 1, error 1/(1+E)^2, information ln(1+E) - E/(1+E), snr = E^2."""
from mpmath import mp, quad, sqrt, pi, log, inf, mpf, nstr
mp.dps = 30
# t = v^2 takes the root out of the integrals
I = lambda f: quad(lambda v: f(v*v)*2*v*2*v/(pi*(1+v*v)**2), [0, 0.01, 0.1, 1, 10, 100, 1e4, inf])
print("number of modes", nstr(I(lambda t: mpf(1)), 15), " total power", nstr(I(lambda t: 1/t), 15))
for E in (mpf('0.01'), mpf('0.1'), mpf(1), mpf(10), mpf(100)):
    s = E*E
    err, info = I(lambda t: 1/(t+s)), I(lambda t: log(1+s/t)/2)
    print(f"E = {nstr(E,4)}: error {nstr(err,12)} | 1/(1+E)^2 {nstr(1/(1+E)**2,12)};  information {nstr(info,12)} | W {nstr(log(1+E)-E/(1+E),12)}")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
