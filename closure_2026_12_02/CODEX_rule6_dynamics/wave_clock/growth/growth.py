"""Recover the polarized scalar response, conditional transfer, and projected matter power."""
import hashlib
import json
import math
import os
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
F1A = ROOT / "closure_2026_11_07/F1A_primary_cmb_audit/f1a.json"
KR1 = ROOT / "closure_2026_11_08/KR1_running_k_mass/kr1.json"
WV1 = ROOT / "closure_2026_11_10/WV1_wave_dust_split_charge/wv1_s1s2.json"
CLASS_DIR = ROOT / ("real_research/handoff_resolution_2026_09_27/turnaround/mirror/"
                    "real_research/cross_thread_review_2026_09_26")
sys.path.insert(0, str(CLASS_DIR))
os.environ.setdefault("OMP_NUM_THREADS", "1")
from classy import Class

H100 = 100/299792.458
EV = 1.973269804e-7/3.085677581491367e22
OMEGAR = 2.47e-5*(1+.2271*3.046)
P_TA = 2*math.pi/.234
FOREST_Z = np.array([4.,3.,2.])


class Cosmology:
    def __init__(self, fit, member):
        self.fit = fit
        self.i0 = 3*H100**2*fit["oc"]
        self.b0 = 3*H100**2*fit["ob"]
        self.rad0 = 3*H100**2*OMEGAR
        self.mu, self.lam = member["mu"], member["lam"]
        self.dark = 3*(fit["h"]*H100)**2-self.rad0-self.b0-self.clock(self.i0)[0]

    def clock(self,i):
        x = i/(2*self.mu**2)
        r = math.hypot(1,math.sqrt(self.lam)*x)
        q = 1+x/r
        y = i/q
        chi = 2*self.mu**2*r**3
        vpp = q*q/(chi-y)
        return i*(1+x/(1+r)),q,y,chi,vpp

    def expansion(self,a):
        i = self.i0/a**3
        b,rad = self.b0/a**3,self.rad0/a**4
        e,q,*_ = self.clock(i)
        h2 = (e+b+rad+self.dark)/3
        dlnh = -(q*i+b+4*rad/3)/(2*h2)
        return h2,dlnh


def response(c,i,p,m,delay=0.):
    """delay=-omega^2, normally set to zero on the slowly growing branch."""
    _,q,y,chi,vpp = c.clock(i)
    if m == 0:
        chi = y
    elif math.isfinite(m):
        chi = y+4*m*m*y*q*q/(p*p+delay+4*m*m*y*vpp)
    return chi/(chi+2*p*p/q**2)


def half_mass(c,i,p,dynamic=False):
    _,q,y,_,vpp = c.clock(i)
    u = 2*p*p/q**2-y
    delay = q*i/4 if dynamic else 0.
    assert u>0 and q*q-u*vpp>0
    return math.sqrt((p*p+delay)*u/(4*y*(q*q-u*vpp)))


def half_q(c,i,m):
    return math.exp(brentq(lambda x:response(c,i,math.exp(x),m)-.5,-14,42))


def weight(c,k):
    fit = c.fit
    model = Class()
    model.set(dict(output="mPk",h=fit["h"],omega_b=fit["ob"],omega_cdm=fit["oc"],
                   A_s=math.exp(fit["lnA"])*1e-10,n_s=fit["ns"],tau_reio=fit["tau"],
                   N_ur=3.046,T_cmb=2.7255,**{"P_k_max_1/Mpc":max(k)*1.2,"z_max_pk":5.}))
    model.compute()
    pk = np.array([[model.pk_lin(float(x),z) for z in FOREST_Z] for x in k])
    model.struct_cleanup()
    model.empty()
    return pk


def dust_seed(c,k,z=100.):
    """CLASS species transfer and numerical logarithmic slopes on Newtonian slices."""
    f=c.fit
    model=Class()
    model.set(dict(output="dTk",h=f["h"],omega_b=f["ob"],omega_cdm=f["oc"],
                   A_s=math.exp(f["lnA"])*1e-10,n_s=f["ns"],tau_reio=f["tau"],
                   N_ur=3.046,T_cmb=2.7255,gauge="newtonian",
                   **{"P_k_max_1/Mpc":max(k)*1.2,"z_max_pk":z+2,"k_per_decade_for_pk":60}))
    model.compute()
    dx=1e-4
    def fields(d):
        t=model.get_transfer((1+z)*math.exp(-d)-1)
        grid=f["h"]*t["k (h/Mpc)"]
        assert min(grid)<min(k) and max(grid)>max(k)
        return np.array([np.interp(np.log(k),np.log(grid),t[key]) for key in ["d_b","d_cdm"]])
    b,d=fields(0)
    bv,dv=(fields(dx)-fields(-dx))/(2*dx)
    bvh,dvh=(fields(dx/2)-fields(-dx/2))/dx
    assert max(abs(bv/bvh-1).max(),abs(dv/dvh-1).max())<1e-6
    reference = []
    for target in FOREST_Z:
        target_b,target_d=fields(math.log((1+z)/(1+target)))
        reference.append((c.b0*target_b+c.i0*target_d)/((c.b0+c.i0)*d))
    model.struct_cleanup()
    model.empty()
    seed=np.array([b,bv,d,dv])/d
    assert seed.min()>0
    return seed,np.array(reference).T


def linear(c,k,initial_z,m,tol=1e-9,seed=None):
    """Equal, unit growing contrast and logarithmic slope for both species at launch."""
    def rhs(x,flat):
        a = math.exp(x)
        b,bv,d,dv = flat.reshape((4,len(k)))
        i = c.i0/a**3
        _,q,*_ = c.clock(i)
        h2,dlnh = c.expansion(a)
        gb,gc = c.b0/(2*a**3*h2),q*i/(2*h2)
        f = 1. if m is None else response(c,i,k/a,m)
        return np.array([bv,gb*b+gc*d-(2+dlnh)*bv,
                         dv,gb*b+gc*f*d-(2+dlnh)*dv]).ravel()
    state = np.ones(4*len(k)) if seed is None else seed.ravel()
    result = solve_ivp(rhs,(-math.log1p(initial_z),-math.log(3)),state,
                       t_eval=-np.log1p(FOREST_Z),method="DOP853",rtol=tol,atol=tol*1e-2)
    assert result.success
    b,_,d,_ = result.y.reshape((4,len(k),len(FOREST_Z)))
    a = 1/(1+FOREST_Z)
    qi_per_i0 = np.array([c.clock(c.i0/t**3)[1] for t in a])
    total = (c.b0*b+c.i0*qi_per_i0*d)/(c.b0+c.i0*qi_per_i0)
    return total,b,d


def metric(c,k_f,power,ratios):
    kh = k_f/c.fit["h"]
    kval = np.geomspace(.2,2,11)
    out = []
    for kp in kval:
        mask = kh>=kp*(1-1e-13)
        w = k_f[mask,None]*power[mask]
        out.append(np.trapz(w*ratios[mask]**2,k_f[mask],axis=0)/
                   np.trapz(w,k_f[mask],axis=0))
    return np.array(out)


def waves(c,i,p,m):
    _,q,y,_,vpp = c.clock(i)
    a = y+2*p**2/q**2
    b = 4*m*m*y*q*q
    eta = 4*m*m*y*vpp
    d = p**2+eta
    # Quadratic in omega^2 for fixed metric; stable light root even for large gaps.
    t = d+(y*p*p+b)/a
    prod = y*p*p*d/a
    fast = (t+math.sqrt(t*t-4*prod))/2
    slow = prod/fast
    residual = abs((a*slow-y*p*p)*(slow-d)-b*slow)/max(y*p*p*d,b*slow)
    return slow,fast,residual


def turnaround_growth(c,it,mt,mc):
    """Weak-field short-wavelength scalar modes on a closed, collapsing D0 patch."""
    # Match the prior closed calculation's ordinary stock. Positive spatial curvature
    # at turnaround follows from the homogeneous Hamiltonian constraint.
    bt=it/5.41
    curv=(c.clock(it)[0]+bt+c.dark)/3
    ell=round(math.sqrt(1+P_TA**2/curv)-1)
    kt=math.sqrt(curv*ell*(ell+2))
    gyr=299792.458*(1e9*365.25*86400)/3.085677581491367e19
    times=np.array([.1,.3,1.])*gyr
    rows={}
    for seed,initial in [("baryon_only",[1.,0.,0.,0.]),("common",[1.,0.,1.,0.])]:
        rows[seed]={}
        for name,m in [("dust",None),("D0",float("inf")),("ta_max",mt),("cos_min",mc),("zero_self_gravity_bound",0.)]:
            def rhs(t,state):
                a,h,b,bv,d,dv=state
                i=it/a**3
                q=c.clock(i)[1]
                gb,gc=bt/(2*a**3),q*i/2
                r=1. if m is None else (0. if m==0. else response(c,i,kt/a,m))
                return [a*h,curv/a**2-gb-gc,bv,gb*b+gc*d-2*h*bv,
                        dv,gb*b+gc*r*d-2*h*dv]
            sol=solve_ivp(rhs,[0,times[-1]],[1.,0.,*initial],method="DOP853",
                          t_eval=times,rtol=1e-11,atol=1e-15)
            assert sol.success
            a,h,b,_,d,_=sol.y
            constraint=[abs(3*H**2+3*curv/A**2-c.dark-c.clock(it/A**3)[0]-bt/A**3)/
                        (3*curv/A**2) for A,H in zip(a,h)]
            assert max(constraint)<1e-10
            rows[seed][name]=dict(b=b.tolist(),clock=d.tolist(),a=a.tolist(),
                                  max_relative_constraint=float(max(constraint)))
    return dict(ell=ell,wavelength_kpc=2*math.pi*1000/kt,times_Gyr=(times/gyr).tolist(),rows=rows)


def run(foot):
    fit = json.loads(F1A.read_text())[foot]["best_B2"]
    member = json.loads(KR1.read_text())["footings"][foot]["D0"]
    c = Cosmology(fit,member)
    it = c.i0*brentq(lambda r:c.clock(c.i0*r)[0]/c.clock(c.i0)[0]-149.85,140,160)
    mt = half_mass(c,it,P_TA)
    table = {}
    for z in [3,10,100,1089]:
        i = c.i0*(1+z)**3
        p = (1+z)*2*math.pi*fit["h"]/.42
        m = half_mass(c,i,p)
        table[z] = dict(p=p,min_eV=m*EV,full_half_mass_eV=half_mass(c,i,p,True)*EV,
                        at_ta_mass=response(c,i,p,mt),p_half_at_ta_mass=half_q(c,i,mt))
    mc = table[1089]["min_eV"]/EV
    i = c.i0*1090**3
    kf = fit["h"]*np.geomspace(.05,50,60)
    ks = np.array([.1,1,2,3,5,10,15])*fit["h"]
    k = np.r_[kf,ks]
    power = weight(c,kf)
    fields = {}
    for zi in [30,100,1089]:
        ref = linear(c,k,zi,None)[0]
        fields[zi] = {}
        for label,m in [("D0",float("inf")),("ta_max",mt),("cos_min",mc)]:
            d,b,dc = linear(c,k,zi,m)
            ratios = d/ref
            projected = metric(c,kf,power,ratios[:len(kf)])
            fields[zi][label] = dict(z3_total_over_cold=ratios[len(kf):,1].tolist(),
                z3_clock_over_baryon=(dc[len(kf):,1]/b[len(kf):,1]).tolist(),
                p1d_over_cold=projected.tolist(),minimum=float(projected.min()),maximum=float(projected.max()))
    ref = linear(c,k,100,None)[0]
    def min_projected(logm):
        delta = linear(c,k,100,math.exp(logm))[0]/ref
        return float(metric(c,kf,power,delta[:len(kf)]).min())
    # An illustrative conditional lower bound using just growth from z=100.
    m_gfo = math.exp(brentq(lambda mass:min_projected(mass)-.90,
                            math.log(mt/10),math.log(mc*100)))
    seed,late_reference = dust_seed(c,k)
    matched_ref = linear(c,k,100,None,seed=seed)[0]
    def matched_projection(m):
        delta = linear(c,k,100,m,seed=seed)[0]/matched_ref
        return metric(c,kf,power,delta[:len(kf)])
    matched = matched_projection(mt)
    matched_limit = math.exp(brentq(lambda logm:float(matched_projection(math.exp(logm)).min())-.90,
                                    math.log(mt/10),math.log(mc*100)))
    dense_k = fit["h"]*np.geomspace(.05,50,120)
    dense_power = weight(c,dense_k)
    dense_seed,_ = dust_seed(c,dense_k)
    dense_ref = linear(c,dense_k,100,None,seed=dense_seed)[0]
    dense_delta = linear(c,dense_k,100,mt,seed=dense_seed)[0]/dense_ref
    dense_projected = metric(c,dense_k,dense_power,dense_delta)
    # Controls on ODE tolerance, determinant and endpoint susceptibility.
    dr = linear(c,k,100,mt,3e-11)[0]/linear(c,k,100,mt)[0]-1
    p = table[1089]["p"]
    g = i*c.clock(i)[1]/2
    sy = brentq(lambda u:u-response(c,i,p,mt,g*u),0,1)
    slow,fast,_ = waves(c,it,P_TA,mt)
    residues = [waves(c,I,P,M)[2] for I in [c.i0,it,i] for M in [mt,mc]
                for P in [1e-3,P_TA,p,M*1e4]]
    d0_limit = max(abs(response(c,it,P,float("inf"))-1/(1+(P/member["GC"]["M_ta"])**2))
                   for P in [1.,P_TA,1000.,10000.])
    assert abs(response(c,it,P_TA,mt)-.5)<1e-12 and abs(response(c,i,p,mc)-.5)<1e-12
    assert max(residues)<2e-14 and max(abs(dr.ravel()))<2e-8 and d0_limit<1e-11
    third = c.b0/c.i0
    two_fluid_floor = (third+math.sqrt(third**2+4*third))/(2*(1+third))
    sphere = json.loads((HERE.parent/"sphere/run/base.json").read_text())
    vscale=sphere["v_unit_kms"]/299792.458
    halo = {}
    for label,m in [("ta_max",mt),("cos_min",mc)]:
        eps=1/(m*(sphere["R0_kpc"]/1000)*vscale)
        halo[label]=dict(eps=eps,de_broglie_kpc=2*math.pi*1000/(m*vscale))
    return dict(turnaround_transfer=turnaround_growth(c,it,mt,mc),halo_units=dict(v_kms=sphere["v_unit_kms"],R_kpc=sphere["R0_kpc"],cases=halo),
                CLASS_seed_z100=dict(cold_ref_vs_CLASS_max_abs=float(abs(matched_ref/late_reference-1).max()),
                     min_at_ta_120grid=float(dense_projected.min()),max_at_ta_120grid=float(dense_projected.max()),
                     minimum_at_ta=float(matched.min()),maximum_at_ta=float(matched.max()),
                     minimum_mass_eV=matched_limit*EV,ratio_to_ta=matched_limit/mt,
                     b_over_cdm_range=[float(seed[0].min()),float(seed[0].max())]),
                inputs=dict(fit=fit,mu=c.mu,lambda_D=c.lam,I0=c.i0,k_h_per_Mpc=(ks/fit["h"]).tolist(),
                            forest_z=FOREST_Z.tolist(),forest_kpar_h_per_Mpc=np.geomspace(.2,2,11).tolist()),
                turnaround=dict(I_ta=it,I_ta_over_I0=it/c.i0,M_ta=member["GC"]["M_ta"],p=P_TA,
                    max_m_Mpc=mt,max_m_eV=mt*EV,max_m_full_eV=half_mass(c,it,P_TA,True)*EV,
                    F_at_cos_min=response(c,it,P_TA,mc),half_p_at_cos_min=half_q(c,it,mc),
                    homogeneous_two_fluid_zero_F_floor=two_fluid_floor),
                epochs=table,mass_gap=mc/mt,
                conditional_projection_from_z100=dict(min_m_eV=m_gfo*EV,mass_gap=m_gfo/mt,
                    min_ratio_at_root=min_projected(math.log(m_gfo))),
                cutoff=dict(rec_p_over_ta_m=p/mt,H_rec_over_ta_m=math.sqrt(c.expansion(1/1090)[0])/mt,
                    z_H_eq_m_for_ta=math.exp(brentq(lambda x:math.log(c.expansion(math.exp(-x))[0])*.5-math.log(mt),5,22))-1,
                    H_BBN_over_ta_m=math.sqrt(c.expansion(1/(1+1e5/(8.617333262e-5*2.7255)))[0])/mt,
                    compton_pc_at_ta=1e6/mt),
                controls=dict(frozen_rec_frac=sy,quasistatic_rec_frac=table[1089]["at_ta_mass"],
                    max_fixed_metric_polynomial_relresid=max(residues),ta_fixed_metric_light_omega=math.sqrt(slow),
                    ta_fixed_metric_heavy_omega=math.sqrt(fast),max_D0_hold_error=d0_limit,max_ODE_tightening=float(abs(dr).max())),
                transfer=fields)


if __name__ == "__main__":
    inputs = [F1A,KR1,WV1,Path(__file__),HERE.parent/"sphere/run/base.json",
              next((CLASS_DIR/"classy").glob("_classy*.so"))]
    result = dict(sha256={str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in inputs},
                  footings={foot:run(foot) for foot in ["canonical","alt"]})
    path = Path(sys.argv[1]) if len(sys.argv)>1 else HERE/"results.json"
    path.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
