"""Necessary mass from two epochs of the self-gravitating homogeneous D0 wave, and radiation check."""
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import jv, yv

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
FIT = ROOT/'closure_2026_11_07/F1A_primary_cmb_audit/f1a.json'
KINETIC = ROOT/'closure_2026_11_08/KR1_running_k_mass/kr1.json'
GROWTH = HERE.parent/'growth/results.json'
H100 = 100 / 299792.458
EV_MPC = 1.973269804e-7 / 3.085677581491367e22
RAD = 3 * H100**2 * 2.47e-5 * (1+.2271*3.046)
AB = 1 / (1 + 1e5/(8.617333262e-5*2.7255))
AF = 1 / 1101


def radiation_shape(x):
    # Columns are the real J and Y solutions and their exact derivatives.
    field = np.array([[jv(.25,x), yv(.25,x)],[-jv(1.25,x), -yv(1.25,x)]]) * x**(-.25)
    assert abs(np.linalg.det(field)/(2/math.pi*x**-1.5)-1) < 2e-12
    gram = math.pi/2*x**1.5 * (field.T @ field)
    return gram, np.trace(gram)/2


def radiation_energy(x, maximum_late_ratio):
    _, circular = radiation_shape(x)
    return math.cosh(max(0., math.acosh(max(1.,circular))-math.acosh(maximum_late_ratio)))


def bound(foot, fit, kinetic, growth):
    i0, b0 = [3*H100**2*fit[k] for k in ('oc','ob')]
    rad_b = RAD / AB**4
    i_b = i0 / AB**3
    i_f = i0 / AF**3
    e_b = i_b + .067*rad_b
    e_f = 1.001*i_f
    f_b = i_b/math.sqrt(2*e_b)
    f_f = math.sqrt(2*e_f)
    lam, mu = kinetic['lam'], kinetic['mu']
    q_max = 1+1/math.sqrt(lam)
    k_max = 2*mu**2/lam
    # Upper bound on positive Lambda, sufficient for either fitted flat footing.
    lam_upper = 3*(H100*fit['h'])**2
    hr = math.sqrt(RAD/3)
    h_f_upper = math.sqrt((RAD/AF**4+b0/AF**3+e_f+lam_upper)/3)
    endpoint_min = (f_b-f_f)/(math.sqrt(6)*math.log(AF/AB))
    mass_tests = [growth['turnaround']['max_m_eV'],growth['epochs']['1089']['min_eV'],7.597471536104752e-23,1e-21,1e-20]
    c=3.; h=.35; d=1-1.5*h
    coast=c*hr
    zcap=AF**3*(e_f+k_max)
    survive=1-(c*q_max)**2/20
    assert 0<d<1 and 0<survive<1
    def boot(m):
        return 1/c**2+(b0+zcap/d**2)/(3*coast**1.5*math.sqrt(m))+lam_upper/(3*m**2)-h*h
    lower=brentq(boot,1,1e17)
    upper=coast*(f_b**2*survive**2*d**2/(2*zcap))**(2/3)
    assert AB < math.sqrt(coast/upper) < math.sqrt(coast/lower) < AF
    assert h_f_upper/lower < h and lower < endpoint_min < upper
    def exclusion_at(mass):
        m=mass/EV_MPC
        a=math.sqrt(coast/m)
        fu=math.sqrt(2*zcap/a**3)/d
        # Invert f_b <= fu/survive to a lower bound on E_B, using fixed charge.
        xmin=(i_b**2*survive**2/(2*fu**2)-i_b)/rad_b
        effective=m*q_max
        x=effective*AB**2/(2*hr)
        late=1.001/q_max
        return dict(mass_eV=mass,matching_a=a,bootstrap_slack=-boot(m),radius_lower=f_b*survive,
                    radius_upper=fu,necessary_BBN_excess_at_fixed_late=xmin,
                    radiation_circular_X=(q_max*radiation_energy(x,1.)-1)*i_b/rad_b,
                    radiation_optimized_X=(q_max*radiation_energy(x,late)-1)*i_b/rad_b)
    late=1.001/q_max
    def xbb(logm,r):
        x=math.exp(logm)/EV_MPC*q_max*AB**2/(2*hr)
        return (q_max*radiation_energy(x,r)-1)*i_b/rad_b-.067
    root=[math.exp(brentq(lambda logm:xbb(logm,r),math.log(1e-22),math.log(1e-19))) for r in [1.,late]]
    # Check a two-ended solution family of the radiation ODE independently of the spectrum formula.
    x1,x2=.01,5.; G,R=radiation_shape(x1); coeff,V=np.linalg.eigh(G)
    S=V@np.diag([late+math.sqrt(late**2-1),late-math.sqrt(late**2-1)])@V.T
    assert abs(np.sum(S*G)/2/radiation_energy(x1,late)-1)<1e-11
    def phi(x):return x**(-.25)*np.array([[jv(.25,x),yv(.25,x)],[-jv(1.25,x),-yv(1.25,x)]])
    def radial(t,w):return np.vstack([w.reshape(2,2)[1],-w.reshape(2,2)[0]-1.5/t*w.reshape(2,2)[1]]).ravel()
    sol=solve_ivp(radial,(x2,x1),phi(x2).ravel(),rtol=2e-11,atol=1e-13,method='DOP853')
    residual=np.max(abs(sol.y[:,-1].reshape(2,2)-phi(x1))/(1+abs(phi(x1))))
    assert sol.success and residual<1e-8
    return dict(footing=foot,charge0=i0,cap_q=q_max,maximum_virial_defect=k_max,BBN_a=AB,
                recombination_a=AF,BBN_field_lower=f_b,recombination_field_upper=f_f,
                triangle_mass_floor_eV=endpoint_min*EV_MPC,virial_bridge_constants=dict(c=c,h=h,retention=survive),
                bridge_starts_eV=lower*EV_MPC,unconditional_mass_floor_eV=upper*EV_MPC,
                radiation_BBN_circular_threshold_eV=root[0],radiation_BBN_optimal_threshold_eV=root[1],
                radial_basis_ode_scaled_residual=residual,tests=[exclusion_at(m) for m in mass_tests])


def main():
    fits, kinetics, growth=[json.loads(p.read_text()) for p in (FIT,KINETIC,GROWTH)]
    rows={f:bound(f,fits[f]['best_B2'],kinetics['footings'][f]['D0'],growth['footings'][f]) for f in ('canonical','alt')}
    sources=[FIT,KINETIC,GROWTH,Path(__file__).resolve()]
    result=dict(footings=rows,sources={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources})
    (HERE/'epochs.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for f,r in rows.items(): print(f, r['unconditional_mass_floor_eV'],r['radiation_BBN_optimal_threshold_eV'])


if __name__=='__main__':
    main()
