"""Wave energy as a function of photon temperature, including electron–positron entropy."""
import math
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad_vec, solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.special import expit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "even"))
from even import Even

T0 = 2.7255 * 8.617333262e-11  # MeV
ME = 0.51099895
NEFF = 3.046
G_LATE = 2 + 1.75*NEFF*(4/11)**(4/3)


class Plasma:
    """Free photons and e± in equilibrium; neutrinos have T_nu proportional to 1/a."""

    def __init__(self, nodes=420):
        temperatures = np.geomspace(1e-6, 40, nodes)
        self.log_temperature = np.log(temperatures)
        values = []
        for t in temperatures:
            x = ME/t
            if x > 50:
                values.append((2., 2.))
                continue
            def integrand(y):
                energy = math.hypot(y, x)
                weight = y*y*expit(-energy)
                return weight*np.array([energy, y*y/(3*energy)])
            rho, pressure = quad_vec(integrand, 0, 70., epsabs=2e-10)[0] * (2/math.pi**2)
            values.append((2+30*rho/math.pi**2, 2+45*(rho+pressure)/(2*math.pi**2)))
        g_energy, g_entropy = np.array(values).T
        self.scale = T0/temperatures*(2/g_entropy)**(1/3)
        neutrino_ratio = (4/11*g_entropy/2)**(1/3)
        g_total = g_energy+1.75*NEFF*neutrino_ratio**4
        self.scale_at = PchipInterpolator(self.log_temperature, np.log(self.scale))
        self.g_at = PchipInterpolator(self.log_temperature, g_total)
        factor = g_total/G_LATE*(2/g_entropy)**(4/3)
        self.factor_at = PchipInterpolator(np.log(self.scale[::-1]), factor[::-1])
        assert np.all(np.diff(self.scale)<0)
        assert abs(factor[0]-1)<1e-13 and abs(g_entropy[-1]-5.5)<1.e-3

    def expansion_factor(self, scale):
        if scale >= self.scale[0]:
            return 1.
        return float(self.factor_at(math.log(scale)))


class ThermalWave(Even):
    def __init__(self, footing, mass, plasma):
        super().__init__(footing, mass)
        self.plasma = plasma

    def fluid(self, A):
        return self.plasma.expansion_factor(A*self.astar)/A**4 + self.beta/A**3 + self.lam_h

    def history(self, temperature, launch=100., rtol=2e-8):
        # All tabulated output hotter than launch follows the exact even radial equations.
        A = np.exp(self.plasma.scale_at(np.log(temperature)))/self.astar
        w = launch**-1.5
        logw = math.log(w)
        h = self.state(launch, logw, 0.)[0]/math.sqrt(1-1.125*self.eps*w*w)
        v = -1.5*h*w*launch**3
        ei = self.state(launch, logw, v)[1]
        def rhs(n, state):
            a = math.exp(n)
            f = math.exp(state[0])
            h, e, p, freq, *_ = self.state(a, state[0], state[1])
            return [state[1]/(a**3*f*h), -a**3*f*freq/h, -3*(1+p/e)]
        solution = solve_ivp(rhs, (math.log(launch),math.log(min(A))), [logw,v,math.log(ei)],
                             method="DOP853", dense_output=True, rtol=rtol, atol=rtol*1e-3,
                             first_step=.05/launch**2)
        assert solution.success
        rows = []
        for a,t in zip(A,temperature):
            if a > launch:
                # Later than the launch and well inside the cold branch. This part of the
                # table is only used at the very end of nuclear burning for heavier masses.
                e = ei*(launch/a)**3
                p = 0.
                err = 0.
            else:
                z = solution.sol(math.log(a))
                _,e,p,_,_,res = self.state(a,z[0],z[1])
                err = abs(math.exp(z[2])/e-1)
                assert res < 1e-10 and err < 3.e-5
            fraction = self.eps*e*a**4/self.plasma.expansion_factor(a*self.astar)
            radiation_GeV4 = math.pi**2/30*self.plasma.g_at(math.log(t))*(t/1000)**4
            rows.append((t, fraction*radiation_GeV4, fraction, p/e, err))
        return np.array(rows)
