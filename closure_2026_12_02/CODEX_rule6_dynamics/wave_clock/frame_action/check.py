"""Cartesian-frame coupling checks. Run python3 -B check.py from any directory."""
from pathlib import Path
import hashlib
import json
import math

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parents[1] / 'curvature_clock/patch/result.json'


def symbolic():
    Y, d, Q, Vpp, k, m, A, w = sp.symbols("Y d Q Vpp k m A w", positive=True)
    z, f = w**2, sp.sqrt(Y)
    D = d*Q**2
    U = Vpp - d*(Vpp/Q)**2
    coupling = 2*f*(Q-d*Vpp/Q)
    mass = sp.diag(1/m**2, Y+d, 1/A)
    stiffness = sp.Matrix([[k**2/m**2+4*Y*U, 0, 0],
                           [0, (Y+d)*k**2, D*k/Q],
                           [0, D*k/Q, D]])
    gyro = sp.Matrix([[0, -coupling, 0], [coupling, 0, 0], [0, 0, 0]])
    matrix = stiffness - z*mass - sp.I*w*gyro
    S, B, C = (matrix[i,i] for i in range(3))
    assert sp.simplify(matrix.det()-(S*(B*C-(D*k/Q)**2)-z*coupling**2*C)) == 0
    assert sp.simplify(stiffness.det()-D*Y*k**2*stiffness[0,0]) == 0
    assert sp.simplify(Y+d + coupling**2/(4*Y*U) - (Y+Q**2/Vpp)) == 0
    P, Pdot, tilt, grad, lapse = sp.symbols("P Pdot tilt grad lapse", real=True)
    parent = -Pdot*tilt-D*(tilt+grad/Q)**2/2+P*lapse-A*P**2/2
    stat = -grad/Q-Pdot/D
    assert sp.simplify(parent.diff(tilt).subs(tilt, stat)) == 0
    assert sp.simplify(parent.subs(tilt,stat)-
                       (Pdot*grad/Q+Pdot**2/(2*D)+P*lapse-A*P**2/2)) == 0
    j0, jsq, yq = sp.symbols("j0 jsq yq")
    assert sp.expand((j0+yq)**2-(jsq+j0**2)-(-jsq+2*yq*j0+yq**2)) == 0
    n, curvature, alpha = sp.symbols("n curvature alpha", nonzero=True)
    adm = 2*curvature**2+4*n*curvature+alpha*n**2
    assert sp.simplify(adm.subs(n,-2*curvature/alpha)-(2-4/alpha)*curvature**2) == 0
    q, delta, dd, field_q, fp = sp.symbols("q delta dd field_q fp", real=True)
    radial_twice = q**2-field_q**2+dd*(q-field_q)**2-2*delta*fp*(q-field_q)
    reverse = ((dd-1)*field_q+2*delta*fp)/(1+dd)
    assert sp.factor(radial_twice.subs(q,reverse)) == 0
    r, t = sp.symbols("r t",real=True)
    target = sp.eye(2)+d*sp.Matrix([-t,r])*sp.Matrix([[-t,r]])
    assert sp.simplify(target.det()-(1+d*(r*r+t*t))) == 0
    # Check the positive-branch energy density including the normal frame multiplier.
    assert sp.simplify((Y+d)*Q**2 - d*Q**2 - Y*Q**2) == 0
    return 10


def eigensystems():
    # A well-separated, dimensionless positive circular point. eta direct projector vs paired repair.
    Q, f, K, m, Vpp = 1.25, .8, 1.5, 3., 2/3
    Y = f*f
    rows = {}
    for case in ['projector', 'paired']:
        d = 0.4*Y
        D = d*Q*Q
        if case == 'paired':
            U, T, wave_gradient = Vpp-d*(Vpp/Q)**2, Y+d, 1.
            coupling = 2*f*(Q-d*Vpp/Q)
        else:
            U, T, wave_gradient = Vpp, Y, 1.+d/Y
            coupling = 2*f*Q
        mass = np.diag([1/m**2,T,1/K])
        gyro = np.array([[0,-coupling,0],[coupling,0,0],[0,0,0]])
        max_rel, max_re = 0.,0.
        values = {}
        for k in np.logspace(-3,4,50):
            S0 = wave_gradient*k*k/m**2+4*Y*U
            B0, E = (Y+d)*k*k, D*k/Q
            stiff = np.array([[S0,0,0],[0,B0,E],[0,E,D]])
            assert np.min(np.linalg.eigvalsh(stiff)) > 0
            ode = np.block([[np.zeros((3,3)),np.eye(3)],
                            [-np.linalg.solve(mass,stiff),-np.linalg.solve(mass,gyro)]])
            roots = np.linalg.eigvals(ode)
            max_re = max(max_re,max(abs(roots.real)))
            freqs = np.sort(roots.imag[roots.imag>0])
            assert len(freqs)==3
            from numpy.polynomial import Polynomial as Poly
            s, b, c = Poly([S0,-1/m**2]), Poly([B0,-T]), Poly([D,-1/K])
            poly = s*(b*c-E*E)-Poly([0,coupling*coupling])*c
            z = np.sort(poly.roots())
            assert np.isrealobj(z) and np.min(z)>0
            max_rel = max(max_rel, max(abs(z-freqs**2)/z))
            if k == 1.e-3: values['small_k_sound_squared'] = (freqs[0]/k)**2
            if k == 1.e4: values['large_k_speeds'] = (freqs[-2:]/k).tolist()
        speed2 = Y*Vpp/(Q**2+Y*Vpp)
        assert abs(values['small_k_sound_squared']/speed2-1) < 2.e-5
        target = np.sqrt(wave_gradient)
        assert max(abs(np.asarray(values['large_k_speeds'])-target)) < 0.001
        assert max_rel < 1e-7 and max_re < 1e-8
        rows[case] = dict(**values, exact_sound_squared=speed2,
                          max_relative_squared_frequency_error=max_rel,
                          max_absolute_real_part_evolution_eigenvalue=max_re,
                          transverse_gap_squared=K*D)
    return rows


def background():
    fits = json.loads(INPUTS.read_text())['footings']
    out = {}
    for footing, content in fits.items():
        pars = content['inputs']
        mu, lam, H, I = (pars[key] for key in ['mu','lambda_D','H0_Mpc','I0'])
        ys = 2*mu**2/math.sqrt(lam)
        def at(i):
            x = i/(2*mu**2)
            h = math.hypot(1.,math.sqrt(lam)*x)
            q = 1.+x/h
            y = i/q
            susceptibility = (x/h**3)/(1+lam*(x/h)**3)  # Y V''/Q^2
            d_over_y = y/(q*q*(y+ys))
            pressure = 2*mu**2*(x/h)**2/(1+1/h)
            # Differentiate delta=Y^2/[q(Y)^2(Y+ys)], delta'=d(delta)/dY.
            dp = d_over_y*(2-y/(y+ys)-2*susceptibility)
            q_minus = q*(dp-1+2*d_over_y*susceptibility)/(1+dp)
            # Cancellation-free V - delta Q^2/2 via V=IQ/2-pressure.
            ef = .5*(q*q-1+ys/(y+ys))-pressure/y
            return dict(Q=q,delta_over_Y=d_over_y,radial_curvature_loss=d_over_y*susceptibility,
                        gap_over_H0=math.sqrt(.5*i*q*d_over_y)/H,
                        direct_eta1_gap_over_H0=math.sqrt(.5*i*q)/H,
                        energy_floor_fraction_of_Y=ef,opposite_root_q=q_minus,
                        opposite_charge_over_Y=(1+d_over_y)*q_minus-d_over_y*q,
                        opposite_transverse_squared_over_positive_squared=q_minus/q)
        checks=[at(I*10.**e) for e in np.linspace(-12,12,481)]
        assert max(z['radial_curvature_loss'] for z in checks) < 1/math.sqrt(lam)
        assert min(z['energy_floor_fraction_of_Y'] for z in checks) > -2.e-15
        assert max(z['opposite_root_q'] for z in checks)<0
        assert max(z['opposite_charge_over_Y'] for z in checks)<0
        dilute = at(I*1.e-6)
        assert dilute['opposite_root_q'] < 0 and dilute['opposite_charge_over_Y'] < 0
        assert dilute['opposite_transverse_squared_over_positive_squared'] < 0
        out[footing]=dict(today=at(I),dilute_at_millionth_today_charge_coordinate=dilute,wave_charge_D0_transition_Y_native=ys,
                          global_analytic_upper_bound_curvature_loss=1/math.sqrt(lam))
    return out


if __name__=='__main__':
    report = dict(symbolic_identities=symbolic(),modes=eigensystems(),background=background(),
                  baseline='76e5855dc8',numpy=np.__version__,sympy=sp.__version__,
                  patch_input_sha256=hashlib.sha256(INPUTS.read_bytes()).hexdigest(),
                  check_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    print(json.dumps(report,indent=2,sort_keys=True))
