"""Growing subhorizon matter response of the independently varying unit frame."""
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.linalg import expm
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
WAVE=HERE.parents[1]
sys.path.insert(0,str(WAVE/'growth'))
from growth import Cosmology, Class, EV, CLASS_DIR

ZHI=3400
ZLO=100
KS=np.array([.10,.18,.25])
EPS=1.e-4
DREF=.05*EPS
GROWTH=WAVE/'growth/results.json'
EVEN=WAVE/'cosmology/even/results.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def background(c,N,k,m):
    a=math.exp(N)
    I=c.i0/a**3
    _,q,Y,_,vpp=c.clock(I)
    e=Y*vpp/q**2
    qn=-3*e/(1+e)
    alpha=.05*math.exp(-2*c.mu**2/math.sqrt(c.lam)/Y)
    p=k/a
    A=q*(1-2*alpha*e)
    U=vpp*(1-2*alpha*e)
    chi=Y*(1+2*alpha)+A*A/(U+p*p/(4*m*m*Y))
    W=p*p*Y/chi
    h2,hlog=c.expansion(a)
    g=.5*q*I
    return W/h2,g/h2,hlog,alpha*EPS,qn,h2,p


def polynomial(r,d):
    t=1-d-(1+d)*r
    v=math.hypot(t,2*math.sqrt(d))
    u=(t+v)/2 if t>=0 else 2*d/(v-t)
    return np.array([u,-d/u])


def reference(c,n):
    fit=c.fit
    model=Class()
    model.set(dict(output='dTk',h=fit['h'],omega_b=fit['ob'],omega_cdm=fit['oc'],
                   A_s=math.exp(fit['lnA'])*1e-10,n_s=fit['ns'],tau_reio=fit['tau'],
                   N_ur=3.046,T_cmb=2.7255,gauge='newtonian',matter_source_in_current_gauge='yes',
                   **{'P_k_max_1/Mpc':.4,'z_max_pk':ZHI+5,'k_per_decade_for_pk':60}))
    model.compute()
    N=np.linspace(-math.log1p(ZHI),-math.log1p(ZLO),n)
    contrasts=[]
    for t in N:
        transfer=model.get_transfer(math.exp(-t)-1)
        kval=fit['h']*transfer['k (h/Mpc)']
        assert kval[0]<min(KS) and kval[-1]>max(KS)
        contrasts.append(np.interp(np.log(KS),np.log(kval),transfer['d_cdm']))
    model.struct_cleanup()
    model.empty()
    D=np.array(contrasts)/contrasts[0]
    assert np.all(np.diff(D,axis=0)>0)
    return CubicSpline(N,D,axis=0)


def transfer(c,m,ref,tol):
    start,stop=ref.x[0],ref.x[-1]
    wh,g,*_=background(c,start,KS,m)
    norm=wh/g
    def equations(N,state):
        h,u,x,v=state.reshape(4,-1)
        W,G,hlog,d,qn,*_=background(c,N,KS,m)
        T=ref(N)
        theta_ref=-ref(N,1)
        # Differences divided by norm; polarization divided by an additional DREF.
        driving=W*(T/norm+h-DREF*x)
        return np.array([u-qn*DREF*x,
                         -(2+hlog+qn)*u+G*h-driving+qn*theta_ref/norm,
                         (d/DREF)*v-qn*x,
                         -(2+hlog)*v-G*DREF*x+driving-qn*(theta_ref/norm-u)]).ravel()
    z_obs=np.array([3400,2000,1100,300,100])
    N=-np.log1p(z_obs)
    N[0],N[-1]=start,stop
    sol=solve_ivp(equations,(start,stop),np.zeros(4*len(KS)),method='DOP853',
                  rtol=tol,atol=tol*1e-3,t_eval=N)
    assert sol.success
    h,_,x,_=sol.y.reshape(4,len(KS),-1)
    ref_obs=ref(N).T
    frac=h*norm[:,None]/ref_obs
    pol=x*DREF*norm[:,None]/ref_obs
    return dict(z=z_obs.tolist(),cold_fraction_change=frac.tolist(),
                polarization_over_reference_density=pol.tolist())


def controls():
    errors=[]
    for d in [.001,5.e-6,.9]:
        for r in np.geomspace(1.e-8,1.e4,49):
            A=np.array([[1-r,r],[d*r,-d*(1+r)]])
            exact=polynomial(r,d)
            numeric=np.linalg.eigvals(A)
            errors.append(max(abs(np.sort(numeric)-np.sort(exact)))/(1+r))
            assert exact[0]>0 and exact[1]<0
    assert max(errors)<5e-14
    # Independent EdS mode-exponent test on the four first-order equations.
    d=.01
    r=.35
    M=np.array([[0,1,0,0],[1.5*(1-r),-.5,1.5*r,0],[0,0,0,1],
                [1.5*d*r,0,-1.5*d*(1+r),-.5]])
    u=polynomial(r,d)[0]
    rate=(-.5+math.sqrt(.25+6*u))/2
    eigenvector=np.array([1.,rate,d*r/(u+d*(1+r)),rate*d*r/(u+d*(1+r))])
    eds=max(abs(expm(3*M)@eigenvector-math.exp(3*rate)*eigenvector))
    assert eds<1e-12
    return dict(two_mode_max_scaled_discrepancy=max(errors),exact_EdS_max_error=eds)


def continuous_bound(c,k,m,retain_frequency=False):
    # For xbar=I/(2mu²), e<=1/(lambda^(3/2)*xbar²) since h>=sqrt(lambda)*xbar.
    eps0=1/(c.lam**1.5*(c.i0*(1+ZLO)**3/(2*c.mu**2))**2)
    lower=1-.1*eps0
    # g>=I/2, Q>=1. First term scales as <=(1+z)^-1; wave term as <=(1+z).
    bare=2*k*k*eps0/(c.i0*(1+ZLO)*lower)
    quantum=k**4*(1+ZHI)/(2*m*m*c.i0*lower**2)
    dynamic = (k*(1+ZHI)/m)**2/(4*lower**2) if retain_frequency else 0.
    return bare+quantum+dynamic


def cell(c,m,ref1,ref2):
    N=np.linspace(-math.log1p(ZHI),-math.log1p(ZLO),301)
    ratio,wave,hp,om,qs=[],[],[],[],[]
    for t in N:
        W,G,_,d,qn,H2,p=background(c,t,KS[-1],m)
        ratio.append(W/G)
        wave.append(polynomial(W/G,d)[0])
        hp.append(p/math.sqrt(H2))
        om.append(math.sqrt(G*d))
        qs.append(abs(qn))
    bound=continuous_bound(c,KS[-1],m)
    assert max(ratio)<=bound*(1+1e-12)
    coarse=transfer(c,m,ref1,2e-8)
    fine=transfer(c,m,ref2,1e-10)
    control=transfer(c,m,ref2,2.e-8)
    a=np.asarray(fine['cold_fraction_change']);b=np.asarray(coarse['cold_fraction_change'])
    ctol=np.asarray(control['cold_fraction_change'])
    x=np.asarray(fine['polarization_over_reference_density'])
    assert np.max(a)<1e-22 and np.min(x)>-1e-22
    grid=max(abs(a-b).ravel())/max(abs(a.ravel()))
    ode=max(abs(a-ctol).ravel())/max(abs(a.ravel()))
    assert grid<3e-5 and ode<1e-6
    return dict(mass_eV=m*EV,max_W_over_g=max(ratio),all_z_k_upper_bound=bound,
                frequency_retained_upper_bound=continuous_bound(c,KS[-1],m,True),
                min_frozen_growth_squared_over_g=min(wave),p_over_H_range=[min(hp),max(hp)],
                p_over_m_max=KS[-1]*(1+ZHI)/m,max_H_over_m=KS[-1]*(1+ZHI)/(min(hp)*m),
                max_Q_log_derivative=max(qs),gap_over_H_range=[min(om),max(om)],
                transfer=fine,interpolation_and_ODE_fraction_of_largest_signal=grid,
                ODE_refinement_fraction_of_largest_signal=ode)


def main():
    src=json.loads(GROWTH.read_text())['footings']
    masses=json.loads(EVEN.read_text())['footings']
    result={}
    for name,rows in src.items():
        inp=rows['inputs']
        c=Cosmology(inp['fit'],dict(mu=inp['mu'],lam=inp['lambda_D']))
        ref1,ref2=reference(c,97),reference(c,193)
        modes={}
        for key in ['heavy','cosmic','turnaround']:
            m=masses[name][key]['mass_eV']/EV
            modes[key]=cell(c,m,ref1,ref2)
        minmass=brentq(lambda lg:continuous_bound(c,KS[-1],math.exp(lg),True)-.01,
                       math.log(1e-26/EV),math.log(1e-21/EV))
        result[name]=dict(modes=modes,sufficient_mass_for_one_percent_pressure_eV=math.exp(minmass)*EV,
                          CLASS_dust_at_z100_per_unit_z3400=ref2(ref2.x[-1]).tolist())
    paths=[Path(__file__),WAVE/'growth/growth.py',GROWTH,EVEN,HERE.parent/'cones.py',
           *list((CLASS_DIR/'classy').glob('_classy.*so'))]
    report=json.dumps(dict(footings=result,checks=controls(),k_comoving_Mpc=KS.tolist(),
                          inputs_sha256={str(f.relative_to(HERE.parents[4])):sha(f) for f in paths}),indent=2)
    if len(sys.argv)>1:
        assert len(sys.argv)==2
        assert report+'\n'==(HERE/'results.json').read_text()
        Path(sys.argv[1]).write_text(json.dumps(dict(match=True,results_sha256=sha(HERE/'results.json')))+'\n')
    else:
        print(report)


if __name__=='__main__':
    main()
