"""One-wave infrared radiation at x=1 in the regulated frame. Output is JSON."""
import importlib.util
import json
import math
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq

spec = importlib.util.spec_from_file_location("frame_cones", Path(__file__).resolve().parents[1] / "check.py")
frame = importlib.util.module_from_spec(spec)
spec.loader.exec_module(frame)

h, b, c2 = frame.h, frame.b, frame.c2
ct, cl = [h + 2*b*s for s in frame.susceptibility(1.0)]
A = 6 + 4/c2


def roots(u, cp=ct, ca=cl):
    """Squared speeds and curvature residues in units of 1/A; complex-step safe."""
    c = cp + (ca-cp)*u*u
    e = cp*ca/c
    d = 4/c - 2
    mix2 = (ca-cp)**2 * u*u * (1-u*u)
    total = d/A + h/e + 4*mix2/(A*e*c*c)
    prod = d*h/(A*e)
    high = (total + np.sqrt(total**2-4*prod))/2
    low = prod/high
    high_weight = (high-h/e)/(high-low)
    return (low, high), (1-high_weight, high_weight)


def angular(beta, angle, nphi, cp=ct, ca=cl, half_width=0.):
    # Reflection doubles the half-circle. For an oblique track both signs
    # of cos(phi) enter, hence the interval 0..pi.
    nodes, weights = leggauss(nphi)
    cs, ss = math.cos(angle), math.sin(angle)
    sums = np.zeros(2)
    for node, pw in zip(nodes, weights/2):
        cp_phi = math.cos(math.pi*(node+1)/2)
        def u(p):
            return cs*p + ss*np.sqrt(1-p*p)*cp_phi
        for j in (0, 1):
            def mismatch(p):
                return beta*p - np.sqrt(roots(u(p),cp,ca)[0][j])
            lo, hi = -0.003, 0.003
            p = brentq(mismatch,lo,hi,xtol=1e-16)
            weight = roots(u(p),cp,ca)[1][j]
            if half_width:
                # Replace delta by a unit-area top hat and directly integrate
                # its support, independent of the complex-step Jacobian.
                p0 = brentq(lambda q:mismatch(q)+half_width,lo,hi,xtol=1e-16)
                p1 = brentq(lambda q:mismatch(q)-half_width,lo,hi,xtol=1e-16)
                weight = sum(roots(u(q),cp,ca)[1][j]*w for q,w in
                             zip([p0,(p0+p1)/2,p1],[1/6,4/6,1/6]))
                term = beta*weight*(p1-p0)/(2*half_width)
            else:
                deriv = mismatch(p + 1e-25j).imag/1e-25
                assert deriv > 0.99*beta
                term = beta*weight/deriv
            sums[j] += pw*term
    return sums


def main():
    max_error = 0.
    for u in np.linspace(0,1,101):
        c = ct + (cl-ct)*u**2
        e = ct*cl/c
        d = 4/c-2
        m = (cl-ct)*u*math.sqrt(1-u*u)
        zs, ws = roots(u)
        assert abs(sum(ws)-1) < 2e-15 and min(ws)>-2e-13
        for z in zs:
            s = math.sqrt(z)
            mat = np.array([[A*z-d,2*m*s/c],[2*m*s/c,e*z-h]])
            # Balance the strongly unequal curvature and tilt kinetic terms.
            q = np.diag([1/math.sqrt(A),1/math.sqrt(e)])
            _, _, vh = np.linalg.svd(q @ mat @ q)
            ze, v = q @ vh[-1]
            lapse = -2*ze/c + m*s*v/c
            shift = -(3+2/c2)*s*ze
            # Contract the h00, h0k, hij of this independent polarization with
            # the conserved null stress T00=1, T0k=s, Tii=1.
            raw = -lapse + s*shift + ze
            max_error = max(max_error, abs(raw-2*ze))
    assert max_error < 1e-16
    orientations = {"parallel":0.0, "45_degrees":math.pi/4, "perpendicular":math.pi/2}
    bands = {}
    for label, th in orientations.items():
        coarse = angular(1.,th,64)
        fine = angular(1.,th,128)
        direct = angular(1.,th,128,half_width=1e-6)
        assert max(abs(coarse-fine)) < 1e-9 and max(abs(fine-direct)) < 1e-9
        bands[label] = dict(slow=float(fine[0]), fast=float(fine[1]), sum=float(sum(fine)))
    isotropic = angular(1.,math.pi/4,64,cp=0.8,ca=0.8)
    assert abs(sum(isotropic)-1)<1e-12 and min(abs(isotropic))<1e-12
    G, c_light, joule_per_eV = 6.67430e-11, 299792458., 1.602176634e-19
    au, pc = 149597870700., 3.085677581491367e16
    a0, path, energy = 9.3603e-11, 100*pc, 1e20*joule_per_eV
    rg = G*energy/c_light**4
    rm = math.sqrt(G*energy/(c_light**2*a0))
    K = (4/A)*b*rg*path*max(q["sum"] for q in bands.values())
    print(json.dumps(dict(orientation_factors=bands,isotropic_reference=isotropic.tolist(),
                          max_metric_contraction_error=max_error,curvature_weight_sum=1/A,
                          energy_J=energy,Gm_E_over_c4_m=rg,source_mond_radius_m=rm,
                          fraction_100pc_1_to_10_AU=K*(1/au**2-1/(10*au)**2),
                          loss_length_at_unit_fraction_extrapolation_1_over_k_m=math.sqrt(K),
                          dimensional_comparison_at_source_mond_radius=K/rm**2,
                          smallest_omega_times_transit_at_10_AU=math.sqrt(min(roots(0)[0]))*path/(10*au)),
                     indent=2))


if __name__ == "__main__":
    main()
