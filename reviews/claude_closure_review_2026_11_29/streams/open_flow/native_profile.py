"""Native XJ1 inner and outer cumulative and potential used by the open-flow test.

Extracted from TFD2 kinetic/check.py (source SHA-256 in reference.json).
All masses are in solar masses, radii in kpc, and potentials in (km/s)^2.
"""
import math

import numpy as np


def nfw(ratio):
    return np.log1p(ratio)-ratio/(1+ratio)


class Profile:
    def __init__(self, rec, z, foot, halo, model):
        native = rec["F"]
        hubble = native["h"]
        kpc_per_unit = 1000/((1+z)*hubble)
        native_radius, native_total, info = model(halo)
        self.R = kpc_per_unit*info["R_set"]
        self.T = kpc_per_unit*halo["rta"]
        self.rs = kpc_per_unit*halo["rs"]
        self.gn = native["G"]*1000
        self.a0 = native["A0MPC"][foot]/1000
        self.mb = rec["Mb_fold"](halo,foot)/hubble
        self.rm = math.sqrt(self.gn*self.mb/self.a0)
        self.S = (1-native["FB"])*halo["Mta"]/hubble
        self.amp_b = (native["FB"]*halo["Mta"]/hubble-self.mb)/nfw(self.T/self.rs)
        self.amp_c = info["t"]*self.S/nfw(self.T/self.rs)
        self.CR = self.compact(self.R)
        self.cs = self.CR-self.amp_c*nfw(self.R/self.rs)
        self.sat = math.sqrt(self.gn*self.CR/self.a0)
        assert 0<self.sat<self.R<self.T and 0<self.CR<self.S<=self.compact(self.T)

        radius = native_radius*kpc_per_unit
        cold = (native_total-rec["Bar"](halo,foot,native_radius))/hubble
        reconstructed = np.where(radius<=self.R,self.compact(radius),
                                  self.cs+self.amp_c*nfw(radius/self.rs))
        assert max(abs(reconstructed-cold))/self.S<4e-13
        assert abs(self.cs+self.amp_c*nfw(self.T/self.rs)-self.S)<3e-13*self.S

    def compact(self,r):
        x = r/self.rm
        return self.mb*x*x/(np.hypot(.5,x)+.5)

    def hi(self,r):
        return 2*self.mb/self.rm**2/np.sqrt(1+4*(r/self.rm)**2)

    def ho(self,r):
        return self.amp_c/(r+self.rs)**2

    def phii(self,r):
        return self.gn*self.amp_b*(np.log1p(self.R/self.rs)/self.R-np.log1p(r/self.rs)/r)

    def outer_primitive(self,r):
        grav = -(self.mb+self.cs+(self.amp_b+self.amp_c)*np.log1p(r/self.rs))/r
        return self.gn*(grav+self.CR/self.sat*np.arctanh(self.sat/r))

    def phio(self,r):
        return self.outer_primitive(r)-self.outer_primitive(self.R)
