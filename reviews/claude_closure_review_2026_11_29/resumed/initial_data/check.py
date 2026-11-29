"""Construct finite-stiffness spherical initial data in dimensionless units."""
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, quad


def fixture(kappa, abundance, ngrid):
    # c=4 pi G=1 and one length unit. b and Lambda refer to the same vacuum.
    vacuum_density = .02
    cosmological_constant = 2*vacuum_density
    acceleration = kappa*math.sqrt(vacuum_density/(4*math.pi))
    mu2, gamma, q_external = 16., .2, 1.002
    density_external = mu2*(q_external-1)
    baryons = density_external/abundance
    r = np.linspace(0, 4, ngrid)
    dr = r[1]-r[0]
    x = np.clip(r-1, 0, 1)
    curv = .023*(1-(10*x**3-15*x**4+6*x**5))
    u = np.sqrt(1-curv*r**2)
    shape = 4*x*(1-x)
    pol = .00035*shape**5
    pol_r = .00035*20*shape**4*(1-2*x)
    pi_field = u*(pol_r+2*pol/np.where(r>0, r, 1))
    y = np.maximum(0., pi_field/vacuum_density)
    assert max(y) < .5
    coefficient = 122363904/44610575
    stiffness = vacuum_density**2*coefficient*y**6
    blend = 1+gamma*vacuum_density*6*coefficient*y**5
    xi = pol/acceleration
    assert min(blend)>0 and max(xi)<1
    log_gradient = pol/((1-xi)*blend*u)
    inward_integral = -cumulative_trapezoid(log_gradient[::-1],r[::-1],initial=0)[::-1]
    T = np.exp(-inward_integral)/q_external
    Q = blend/T
    charge = mu2*(Q-1) + T*pi_field + pol*u*T*log_gradient
    potential = acceleration**2*(-xi-np.log1p(-xi))
    energy = baryons + mu2*(Q**2-1)/2 + potential + pi_field + gamma*stiffness
    integrand = (2*energy+cosmological_constant)*r**2
    # Integrate the homogeneous central contribution exactly to avoid a
    # fictitious error in H near the central coordinate singularity.
    center = 2*energy[0]+cosmological_constant
    excess = cumulative_trapezoid(integrand-center*r*r,r,initial=0)
    h2 = center/3 + excess/np.where(r>0,r**3,1) - curv
    assert min(energy)>0 and min(charge)>0 and min(h2)>0
    h_tan = -np.sqrt(h2)  # extrinsic curvature sign: expansion has K<0
    h_rad = h_tan+r*np.gradient(h_tan, dr, edge_order=2)
    curvature3 = 6*curv+2*r*np.gradient(curv,dr,edge_order=2)
    residual = curvature3+4*h_rad*h_tan+2*h_tan*h_tan-4*energy-2*cosmological_constant
    gradient_error = np.gradient(np.log(T),dr,edge_order=2)-log_gradient
    exterior_hubble = math.sqrt((2*energy[-1]+cosmological_constant)/3)
    # Independent scalar quadrature of the exact interior lapse contrast.
    def derivative(s):
        z=s-1
        bshape=4*z*(1-z)
        v=math.sqrt(1-.023*(1-(10*z**3-15*z**4+6*z**5))*s*s)
        p=.00035*bshape**5
        div=v*(.00035*20*bshape**4*(1-2*z)+2*p/s)
        return p/((1-p/acceleration)*v*(1+gamma*vacuum_density*6*coefficient*
                                         max(0,div/vacuum_density)**5))
    log_contrast = quad(derivative,1,2,epsabs=1e-15)[0]
    assert abs(math.log(Q[0]/q_external)-log_contrast)<1e-13
    assert np.max(abs(residual))<1e-4 and np.max(abs(gradient_error))<1e-7
    assert Q[0]>q_external and 0 < -h_tan[0] < exterior_hubble
    return dict(kappa=kappa, exterior_charge_per_baryon=abundance,
                center_charge_excess_fraction=float(charge[0]/density_external-1),
                central_expansion_over_asymptotic=float(-h_tan[0]/exterior_hubble),
                max_p_over_a0=float(max(xi)), max_positive_Pi_over_blend_scale=float(max(y)),
                minimum_charge_density=float(min(charge)), minimum_total_energy=float(min(energy)),
                max_Hamiltonian_residual=float(max(abs(residual))),
                max_E2_log_gradient_residual=float(max(abs(gradient_error))))


def run():
    cases = []
    for kappa in (.5,.75):
        for abundance in (2.,7.):
            coarse=fixture(kappa,abundance,2001)
            fine=fixture(kappa,abundance,4001)
            for key in ("max_Hamiltonian_residual","max_E2_log_gradient_residual"):
                assert fine[key]<.27*coarse[key]
            cases.append(fine)
    return {"units":"c=4πG=1; synthetic smooth shell initial data", "cases":cases}


if __name__ == "__main__":
    Path(sys.argv[1]).write_text(json.dumps(run(), indent=2, allow_nan=False)+"\n")
