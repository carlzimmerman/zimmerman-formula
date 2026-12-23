"""XCP1: units shared by all steps."""
import numpy as np
RHO0 = 2.775e11 * .49; rhoz = lambda z: RHO0 * (.3 * (1 + z) ** 3 + .7); G_ = 4.30091e-9; EDS = np.geomspace(.1, 2., 11); Z0, Z1 = .05, .32
r200 = lambda M, z: (3 * M / (800 * np.pi * rhoz(z))) ** (1 / 3); v200 = lambda M, z: np.sqrt(G_ * M / r200(M, z))                 # Mpc, km/s (h = 0.7)
def m200(M5, c=4., D=500.):
    """M200c from the mass inside the radius of D times the critical density, concentration c (of R200c)"""
    f = lambda x: np.log1p(x) - x / (1 + x); x = np.linspace(.3, 2., 6001); y = f(c * x) / f(c) / x ** 3; return M5 / (f(c * np.interp(D / 200., y[::-1], x[::-1])) / f(c))
