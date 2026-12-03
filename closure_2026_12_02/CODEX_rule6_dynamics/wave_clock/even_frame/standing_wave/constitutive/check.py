"""Sub-cosmic chemical-potential splice and prescribed-metric harmonic."""
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import betainc

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
C = 299792.458
NMIN = math.sqrt(1-(1000/C)**2)
EV_KPC = 1.973269804e-7/3.085677581491367e19
G_KPC = 4.30091727003628e-6  # kpc (km/s)^2 per solar mass
TINY = 1e-8


def smoothstep(s):
    s = min(1., max(0., s))
    return s**4*(35 - 84*s + 70*s*s - 20*s**3)


def run(mu, lam, oc):
    i0 = 3*(100/C)**2*oc
    x0, delta = i0/(2*mu**2), 1/math.sqrt(lam)
    ys = 2*mu**2*delta
    end = 0.875
    cuts = [TINY, 2*TINY, .5, .7, .75, end]
    def qn(u):
        return 1 + x0*u/math.hypot(1,x0*u/delta)
    def gn(u):
        return x0/math.hypot(1,x0*u/delta)**3
    def en(u):
        return u*(1+x0*u/(1+math.hypot(1,x0*u/delta)))
    def base(u):
        w = 1-smoothstep((u-TINY)/TINY) + smoothstep((u-.75)/.125)
        return (1e-6 + (1-1e-6)*w)*gn(u)
    def integrate(fun, lo, hi):
        return quad(fun, lo, hi, points=[p for p in cuts if lo<p<hi],
                    epsabs=1e-17, epsrel=5e-13)[0]
    def bump(u):
        s = (u-.5)/.2
        return 630*(s*(1-s))**4/.2 if 0<s<1 else 0.
    pres = qn(1)-en(1)
    amp = (pres-integrate(lambda u:u*base(u),0,1))/.6
    assert amp>0
    qvac = qn(1)-integrate(base,0,1)-amp
    def g(u):
        return base(u)+amp*bump(u) if u<end else gn(u)
    def q(u):
        if u>=end:
            return qn(u)
        return qvac+integrate(base,0,u)+amp*betainc(5,5,np.clip((u-.5)/.2,0,1))
    def vesc(q0, q1):
        return C*math.sqrt(max(0.,(q1-q0)*(q1+q0)))/q1
    qcos, qs = qn(1), 1+delta
    # For V+dY/2 the physical circular density is held fixed here.
    # At the escape threshold Q=sqrt(1+d)/Nmin and Y/I0=1/Q.
    def mass_shift_at_fixed_charge(dmass):
        new_q = math.sqrt(1+dmass)/NMIN
        old_u = brentq(lambda u: u*new_q-qn(u), 0., 2.)
        return (qn(old_u)-1)*(qn(old_u)+1)-(1+dmass)*(1/NMIN**2-1)
    fixed_charge_mass_shift = brentq(mass_shift_at_fixed_charge,0.,100.)
    moment = integrate(lambda u:u*g(u),0,1)
    matched_energy = integrate(q,0,1)
    assert math.isclose(moment,pres,rel_tol=3e-13)
    assert abs(matched_energy-en(1))<1e-13 and g(0)==gn(0)
    assert abs(q(np.nextafter(end,0))-qn(end))<2e-14
    # Y=I/q, dY/dI=(q-u*g)/q^2. Uniform bound uses u*gn(u)<=delta.
    max_ug = delta + amp*630/(256*.2)
    max_e = max_ug/(qvac-max_ug)
    assert max_e < .00023
    # Prescribed static isotropic metric and a smooth finite-energy ansatz.
    # Express frequencies using t=(Q^2-q^2)/d to avoid subtracting near-equals.
    d = (EV_KPC/(1e-20*10))**2
    omega2 = qvac*qvac-d
    ic = 1e5*i0
    yc = ic/qn(1e5)
    max_residual = 0.
    max_v = 0.
    for R in np.r_[0., np.geomspace(1e-3,100,161)]:
        sech2 = 1/math.cosh(R)**2
        y = yc*sech2
        # q lies between qvac and qs, so Y->I inversion uses a short interval.
        u0 = y/i0
        u = brentq(lambda v:v-q(u0*v),1.,1.001)*u0
        qy = q(u)
        e = u*g(u)/(qy-u*g(u))
        ratio = ys/y
        alpha = .05*math.exp(-ratio) if ratio<745 else 0.
        ell = 2*sech2-1+2*(math.tanh(R)/R if R else 1.)
        def residual(t):
            s = d*t/qy**2
            hs = math.hypot(1,s)
            B = 1 + alpha*((1+ratio+2*e)*s/(1+hs)-2*e*(1+s)/hs)
            return (qy*qy+d*t)/omega2*B*t-ell
        t = brentq(residual,-4,4,xtol=1e-14)
        max_residual = max(max_residual,abs(residual(t)))
        Q2 = qy*qy+d*t
        max_v = max(max_v,C*math.sqrt(max(0,1-omega2/Q2)))
    assert vesc(math.sqrt(omega2),math.sqrt(qs**2+4*d))<1000 and max_residual<1e-13
    # ell=-1+2L/r+o(L/r), giving 1-N=d L/[(omega2-d)r]+o(1/r).
    metric_mass = C*C*10*d/((omega2-d)*G_KPC)
    # Independent check of -Laplace(sech R)/sech R by a five-point stencil.
    lap_error = 0.
    step = .002
    for R in (.2,.7,1.5,3.,8.):
        fm2,fm1,f0,fp1,fp2 = [1/math.cosh(R+j*step) for j in (-2,-1,0,1,2)]
        first = (fm2-8*fm1+8*fp1-fp2)/(12*step)
        second = (-fm2+16*fm1-30*f0+16*fp1-fp2)/(12*step**2)
        exact = 2*f0*f0-1+2*math.tanh(R)/R
        lap_error = max(lap_error,abs((second+2*first/R)/f0+exact))
    assert lap_error < 1e-8
    budget = 1/NMIN-1
    return dict(native_q_cos=qcos,native_E0_over_I0=en(1),pressure0_over_I0=pres,
                native_frequency_excess=qcos-1,escape_fractional_ceiling=budget,
                native_escape_cos_km_s=vesc(1,qcos),minimum_vacuum_uplift=NMIN*qcos-1,
                minimum_constant_additive_shift=(qcos-1)/budget-1,
                minimum_additive_mass_squared=(qcos*qcos-1)/(1/NMIN**2-1)-1,
                minimum_additive_mass_squared_at_fixed_charge=fixed_charge_mass_shift,
                convex_floor_escape_cos_km_s=vesc(en(1),qcos),
                convex_floor_escape_saturated_km_s=vesc(en(1),qs),
                splice=dict(amplitude=amp,qvac=qvac,max_e_bound=max_e,
                            minimum_cos_escape_km_s=vesc(qvac,qcos),
                            minimum_saturated_escape_km_s=vesc(qvac,qs),
                            energy_match_abs=abs(matched_energy-en(1)),
                            vacuum_susceptibility_ratio=g(0)/gn(0)),
                prescribed_metric=dict(mass_eV=1e-20,scale_kpc=10,
                                       mass_length_inverse_squared=d,core_Y_over_Ycos=yc/(i0/qcos),
                                       max_escape_sample_km_s=max_v,
                                       max_escape_uniform_bound_km_s=vesc(math.sqrt(omega2),math.sqrt(qs**2+4*d)),
                                       asymptotic_metric_mass_solar=metric_mass,
                                       max_stencil_laplacian_error=lap_error,
                                       max_scaled_wave_residual=max_residual))


if __name__=="__main__":
    fits=json.loads((ROOT/"closure_2026_11_07/F1A_primary_cmb_audit/f1a.json").read_text())
    ks=json.loads((ROOT/"closure_2026_11_08/KR1_running_k_mass/kr1.json").read_text())
    rows={}
    for foot in ("canonical","alt"):
        k=ks["footings"][foot]["D0"]
        rows[foot]=run(k["mu"],k["lam"],fits[foot]["best_B2"]["oc"])
    print(json.dumps(rows,indent=2))
