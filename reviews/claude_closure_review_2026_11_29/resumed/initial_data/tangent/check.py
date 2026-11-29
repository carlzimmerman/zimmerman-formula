"""Instantaneous E2/E3 clock response. Print JSON. No writes on import."""
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson, solve_bvp
from scipy.interpolate import CubicSpline


REFERENCE = Path(__file__).resolve().parents[1] / "check.py"
DENSITY, MU2, GAMMA, Q0 = .02, 16., .2, 1.002
COEF = 122363904/44610575


def background(x, kappa, abundance, homogeneous):
    """Reconstruct the registered slice; the outer homogeneous density extends to infinity."""
    a0 = kappa*np.sqrt(DENSITY/(4*np.pi))
    y = np.clip(x-1, 0, 1)
    scale = 0. if homogeneous else 1.
    curvature = scale*.023*(1 - y**3*(10-15*y+6*y*y))
    curvature_grad = -scale*.023*30*y**2*(1-y)**2
    L = 1/np.sqrt(1-curvature*x**2)
    shape = 4*y*(1-y)
    p = scale*.00035*shape**5
    p_grad = scale*.00035*20*shape**4*(1-2*y)
    pi_field = (p_grad+2*p/np.where(x==0,1,x))/L
    positive = np.maximum(pi_field/DENSITY, 0)
    assert np.max(positive)<.5
    F = DENSITY**2*COEF*positive**6
    B = 1+GAMMA*DENSITY*6*COEF*positive**5
    C = GAMMA*30*COEF*positive**4/B
    Uprime = 1/(1-p/a0)**2
    eta = L*p/(B*(1-p/a0))
    integral = cumulative_simpson(eta,x=x,initial=0)
    T = np.exp(integral-integral[-1])/Q0
    Q = B/T
    W = a0**2*(-p/a0-np.log1p(-p/a0))
    baryons = MU2*(Q0-1)/abundance
    rho = baryons+MU2*(Q**2-1)/2 + W + pi_field + GAMMA*F
    grav = 2*rho+2*DENSITY
    # Integral of (grav−grav_core) vanishes exactly in the central ball.
    h2 = (grav[0]/3 + cumulative_simpson((grav-grav[0])*x*x,x=x,initial=0)
          / np.where(x==0,1,x**3) - curvature)
    h2grad = (grav-3*(h2+curvature))/np.where(x==0,1,x)-curvature_grad
    kt = -np.sqrt(h2)
    kr = kt + x*h2grad/(2*kt)
    n = 1/Q
    sr = -n*kt
    sl = -n*kr
    sv = sl+2*sr
    h_inf = np.sqrt(grav[-1]/3)
    s_inf = 3*h_inf/Q0
    g_inf = s_inf*(Q0-1)/Q0
    columns = np.array([L,p,pi_field,B,C,Uprime,eta,T,Q,sr,sl,sv]).T
    return CubicSpline(x,columns), g_inf, h_inf


def response(kappa, abundance, extent, spacing, tol, homogeneous=False):
    points = np.linspace(0,extent,round(extent/spacing)+1)
    coeff, g_inf, h_inf = background(points,kappa,abundance,homogeneous)

    def rhs(x, fields):
        # y=z/x² is regular and odd at the centre; its -2y/x term is applied by S.
        y, g = fields
        L,p,pi_field,B,C,Uprime,eta,T,Q,sr,sl,sv = coeff(x).T
        zprime_over_v = (MU2*(Q*g-(Q-1)*sv+Q*C*pi_field*sv)-T*eta*y/L)/(T+MU2*Q*C)
        gprime = eta*(sl-C*(zprime_over_v-pi_field*sv)) + L*Uprime/B*(y-2*p*sr)
        return np.array([L*zprime_over_v, gprime])

    def boundary(left,right):
        return np.array([left[0], right[1]-g_inf])

    nodes = np.linspace(0,extent,round(extent/.025)+1)
    solution = solve_bvp(rhs,boundary,nodes,np.array([nodes*0,nodes*0+g_inf]),
                         S=np.diag([-2.,0]),tol=tol,max_nodes=18000)
    if not solution.success:
        raise RuntimeError(solution.message)
    L,p,pi_field,B,C,Uprime,eta,T,Q,sr,sl,sv = coeff(0.)
    y_c,g_c = solution.sol(0.)
    assert abs(y_c)<1e-12
    nominal_charge = MU2*(Q-1)
    ratio = nominal_charge/(MU2*(Q0-1))
    dlog_bulk = -Q*g_c/(Q-1)
    s_inf = 3*h_inf/Q0
    # At centre, y'=(lim z'/x²)/3. Compute via the solver polynomial,
    # separately from E3's pointwise constraint.
    z_slope = solution.sol(0.,1)[0]
    direct_charge_dot = -MU2*Q*g_c+3*T*z_slope/L
    exact_charge_dot = -nominal_charge*sv
    assert abs(direct_charge_dot-exact_charge_dot) < 2e-8
    x_mid = (np.linspace(.125,extent-.125,501))
    ym,gm = solution.sol(x_mid)
    dy,dg = solution.sol(x_mid,1)
    Lv,pv,pi_v,Bv,Cv,Up,etav,Tv,Qv,srv,slv,svv = coeff(x_mid).T
    zp_v = (dy+2*ym/x_mid)/Lv
    bdot = Cv*(zp_v-pi_v*svv)
    e3 = MU2*((Qv-1)*svv+Qv*(bdot-gm))+Tv*zp_v+Tv*etav*ym/Lv
    e2 = dg-etav*(slv-bdot)-Lv*Up/Bv*(ym-2*pv*srv)
    assert np.max(abs(e2))<1e-6 and np.max(abs(e3))<1e-6
    return dict(outer_radius=extent,background_step=spacing,bvp_tolerance=tol,
                kappa=kappa,asymptotic_charge_per_baryon=abundance,
                central_charge_ratio=float(ratio),central_H_over_asymptotic=float(sr*Q/h_inf),
                central_g=float(g_c),asymptotic_g=float(g_inf),central_z_over_x3=float(z_slope),
                central_full_charge_contrast_derivative=float(ratio*(s_inf-sv)),
                central_mu_term_contrast_derivative=float(ratio*(s_inf+dlog_bulk)),
                core_direct_charge_derivative=float(direct_charge_dot),
                core_continuity_charge_derivative=float(exact_charge_dot),
                core_mu_term_log_rate=float(dlog_bulk),core_volume_log_rate=float(sv),
                exterior_volume_log_rate=float(s_inf),asymptotic_H=float(h_inf),
                max_e2_residual=float(np.max(abs(e2))),max_e3_residual=float(np.max(abs(e3))))


def run():
    spec=importlib.util.spec_from_file_location("registered_initial_data",REFERENCE)
    reference=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(reference)
    control=response(.5,2.,8,.002,2e-9,True)
    assert abs(control["central_z_over_x3"])<1e-12
    assert abs(control["central_g"]-control["asymptotic_g"])<1e-12
    assert abs(control["central_full_charge_contrast_derivative"])<1e-12
    cases=[]
    for kappa in (.5,.75):
        for abundance in (2.,7.):
            runs=[response(kappa,abundance,r,h,tol) for r,h,tol in
                  ((4,.002,2e-8),(8,.002,2e-8),(12,.002,2e-8),(12,.001,2e-9))]
            canonical=runs[-1]
            sibling=reference.fixture(kappa,abundance,4001)
            assert abs(canonical["central_charge_ratio"]-1-sibling["center_charge_excess_fraction"])<1e-10
            assert abs(canonical["central_H_over_asymptotic"]-sibling["central_expansion_over_asymptotic"])<1e-10
            for key in ("central_g","central_z_over_x3","central_mu_term_contrast_derivative"):
                assert abs(runs[1][key]-runs[2][key])<1e-8
                assert abs(runs[2][key]-canonical[key])<1e-7
            assert canonical["central_full_charge_contrast_derivative"]>0
            cases.append(runs)
    return dict(status="passed",reference_sha256=hashlib.sha256(REFERENCE.read_bytes()).hexdigest(),
                homogeneous_control=control,cases=cases,units="c=4*pi*G=1, derivatives in common clock time")


if __name__=="__main__":
    print(json.dumps(run(),indent=2,allow_nan=False))
