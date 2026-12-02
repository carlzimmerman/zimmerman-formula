"""Homogeneous charged D0 wave with the scalar stress in the Friedmann constraint."""
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[4]
GROW=HERE.parents[1]/"growth/results.json"
EV=1.973269804e-7/3.085677581491367e22
H100=100/299792.458
ORAD=2.47e-5*(1+.2271*3.046)
ABB=1/(1+1e5/(8.617333262e-5*2.7255))
AE=1/1101
LEFT=(60/7)**.25


class Model:
    def __init__(self,foot,m_ev):
        data=json.loads(GROW.read_text())["footings"][foot]["inputs"]
        fit=data["fit"]
        self.mu,self.lam=data["mu"],data["lambda_D"]
        self.m=m_ev/EV
        self.cap=1+1/math.sqrt(self.lam)
        self.omega=self.m*self.cap
        self.astar=math.sqrt(H100*math.sqrt(ORAD)/self.omega)
        self.istar=data["I0"]/self.astar**3
        self.eps=self.cap*self.istar/(3*self.omega**2)
        self.beta=3*H100**2*fit["ob"]/(3*self.omega**2*self.astar**3)
        # Exact D0 density at a=1 fixes the baseline flat radiation+baryon+Lambda closure.
        qzero,e0=self.dbi(data["I0"])
        self.lam_h=((fit["h"]*H100)**2-H100**2*(ORAD+fit["ob"])-e0/3)/self.omega**2
        self.bbn=ABB/self.astar
        self.rec=AE/self.astar

    def dbi(self,i):
        z=i/(2*self.mu**2)
        h=math.hypot(1.,math.sqrt(self.lam)*z)
        return 1+z/h,i*(1+z/(1+h))

    def potential(self,abs2):
        y=self.istar/self.cap*abs2
        # Fixed point I=Y*Q_D(I) starting from the upper endpoint. On the sampled
        # trajectories the capped large-density D0 branch converges in two steps.
        i=y*self.cap
        for _ in range(4):
            q,_=self.dbi(i)
            i=y*q
        q,e=self.dbi(i)
        return (q/self.cap)**2,(e-.5*i*q)/(self.cap*self.istar)

    def fluid(self,A):
        return A**-4+self.beta*A**-3+self.lam_h

    def diag(self,A,w,v):
        _,pot=self.potential(abs(w)**2)
        kin=.5*abs(v)**2*A**-6
        e=kin+pot
        h=math.sqrt(self.fluid(A)+self.eps*e)
        return h,e,kin-pot

    def start(self,A,r,angle):
        c,d=math.cosh(r),math.sinh(r)*np.exp(1j*angle)
        U,C=c+d,-1j*(c-d)
        w=U*A**-1.5
        _,pot=self.potential(abs(w)**2)
        k=self.eps/A**3
        qa=1-1.125*k*abs(U)**2
        qb=1.5*k*(U.conjugate()*C).real
        qc=self.fluid(A)+self.eps*pot+.5*k*abs(C)**2
        h=2*qc/(qb+math.sqrt(qb*qb+4*qa*qc))
        v=A**1.5*(C-1.5*h*U)
        assert abs(h/self.diag(A,w,v)[0]-1)<1e-11
        return [w.real,w.imag,v.real,v.imag]

    def evolve(self,A,r,angle,rtol=2e-9,detailed=False):
        def rhs(x,state):
            a=math.exp(x)
            w=complex(*state[:2])
            v=complex(*state[2:])
            q2,pot=self.potential(abs(w)**2)
            energy=.5*abs(v)**2*a**-6+pot
            h=math.sqrt(self.fluid(a)+self.eps*energy)
            dw=v/(a**3*h)
            dv=-a**3*q2*w/h
            return [dw.real,dw.imag,dv.real,dv.imag]
        samples=np.geomspace(A,self.bbn,141 if detailed else 2)
        sol=solve_ivp(rhs,np.log([A,self.bbn]),self.start(A,r,angle),method="DOP853",
                      t_eval=np.log(samples),rtol=rtol,atol=rtol*1e-2)
        assert sol.success
        w=sol.y[0]+1j*sol.y[1]
        v=sol.y[2]+1j*sol.y[3]
        charge=-(w.conj()*v).imag
        rows=[]
        for a,wt,vt in zip(samples,w,v):
            h,e,p=self.diag(a,wt,vt)
            rows.append(dict(A=a,z=1/(a*self.astar)-1,X=self.eps*(a**4*e-a/self.cap),
                             e_over_I=self.cap*a**3*e,w=p/e,
                             H_over_Hrad=h*a*a,phase_Q=self.cap/(a**3*abs(wt)**2),vabs=abs(vt),alignment=float((wt.conjugate()*vt).real)))
        return dict(r=r,angle=angle,A_start=A,
                    max_charge_error=float(np.max(abs(charge-1))),BBN=rows[-1],
                    history=rows if detailed else [])

    def early(self,radial_alignment,bb_momentum=None,target_A=None):
        """Data on BBN slice. Stop at H/m=.02 or today. Bound later energies by a virial inequality."""
        a0=self.bbn
        vb=math.sqrt(2*.066*a0*a0/self.eps) if bb_momentum is None else bb_momentum
        wb=(radial_alignment+1j)/vb
        R0=abs(wb)
        P0=radial_alignment*vb/math.sqrt(1+radial_alignment**2)
        _,eb,_=self.diag(a0,wb,vb)
        def field(z,state):
            R=math.exp(state[0])
            P=state[1]
            a=math.exp(z)
            q2,vt=self.potential(R*R)
            ek=(P*P+R**-2)/(2*a**6)
            e=ek+vt
            h=math.sqrt(self.fluid(a)+self.eps*e)
            return R,P,a,h,e,ek-vt,q2
        def rhs(z,state):
            R,P,a,h,e,prs,q2=field(z,state)
            return [P/(a**3*h*R),(1/(a**3*R**3)-a**3*q2*R)/h,-3*(e+prs)/e]
        def stop(z,state):
            return self.cap*field(z,state)[3]-.02
        stop.direction=-1
        stop.terminal=True
        end=1/self.astar if target_A is None else target_A
        sol=solve_ivp(rhs,np.log([a0,end]),[math.log(R0),P0,math.log(eb)],method="DOP853",
                      dense_output=True,rtol=2e-10,atol=1e-12,events=stop if target_A is None else None)
        assert sol.success
        last=sol.t[-1]
        rr,pr,a,h,e,prs,_=field(last,sol.y[:,-1])
        if target_A is not None:
            return dict(A=a,vabs=math.hypot(pr,1/rr),alignment=rr*pr,
                        e_over_I=self.cap*a**3*e,charge=1.,
                        energy_continuity_error=abs(math.exp(sol.y[2,-1])/e-1))
        def late_ratio(target):
            if math.log(target)<=last:
                _,_,an,hn,en,pn,_=field(math.log(target),sol.sol(math.log(target)))
                val=self.cap*an**3*en
                return dict(exact_ODE=True,lower=val,upper=val,w=pn/en)
            xi=1.5*h*self.cap
            gap=(2*self.mu**2/self.lam)/self.istar*target**3
            val=self.cap*a**3*e
            return dict(exact_ODE=False,lower=(1-xi)**2*val-gap,
                        upper=(1+xi)/(1-xi)*val)
        return dict(radial_alignment=radial_alignment,BBN_X=self.eps*(a0**4*eb-a0/self.cap),
                    stopped_H_over_m=h*self.cap,anchor_z=1/(a*self.astar)-1,
                    anchor_energy_continuity_error=abs(math.exp(sol.y[2,-1])/e-1),
                    rec_ratio=late_ratio(self.rec),today_ratio=late_ratio(1/self.astar))

    def envelope(self,lo,hi):
        """Under E_U<=2, uniform H bound at lo and integrated |frequency^2-1|."""
        b=2*self.eps/lo**3
        h=(math.sqrt(self.fluid(lo))+math.sqrt(b))/(1-1.5*math.sqrt(b))
        ecap=2*(1+1.5*h)**2
        ymin=self.istar/(4*self.cap*hi**3)
        delta_q=(self.cap-1)/self.cap*(2*self.mu**2/(math.sqrt(self.lam)*ymin))**2
        # delta=(Q_D/Qcap)^2-1 - (3/2) hdot -(9/4)h^2. Radiation
        # contributes 3/(4A^4); scalar pressure and Lambda contribute +/-9/4.
        dint=.375/lo**2+2.25*ecap*self.eps/lo+1.125*self.lam_h*hi**2+.5*delta_q*hi**2
        return h,ecap,dint

    def necessary(self):
        lo,hi=2.,self.rec
        h2,_,d=self.envelope(lo,hi)
        late_h=math.sqrt(self.fluid(hi)+self.eps*1.001/(self.cap*hi**3))
        late_e=1.001*self.cap*(1+1.5*late_h)**2
        # E'_U <= |delta| sqrt(E_U^2-1), with unit Wronskian.
        e2=math.cosh(math.acosh(late_e)+d)
        assert hi>lo>LEFT>self.bbn and e2<2
        ephys2=e2*(1+1.5*h2)**2/lo**3
        vb2=(1-LEFT**4/20)**2*LEFT**6/(2*self.cap**2*ephys2*lo**6)
        bound=self.eps*(vb2/(2*self.bbn**2)-self.bbn/self.cap)
        return dict(C1_implies_X_at_least=bound,at_A2_EU_upper=e2,at_A2_e_upper=ephys2,
                    early_v2_lower=vb2,max_integral_abs_delta=d)

    def forward_bound(self,A,r):
        hi=1/(101*self.astar)
        _,_,d=self.envelope(A,hi)
        squeeze=2*r+d
        eu=math.cosh(squeeze)
        assert eu<2 and A<1/(3401*self.astar)
        front=1/(3401*self.astar)
        hfront=self.envelope(front,hi)[0]
        gap=(2*self.mu**2/self.lam)/(self.cap*self.istar)*hi**3
        w=self.cap*((1+1.5*hfront)*math.sinh(squeeze)+2.25*hfront*hfront*eu+gap)
        hr=self.envelope(self.rec,hi)[0]
        e=self.cap*(eu+1.5*hr*math.sinh(squeeze)+2.25*hr*hr*eu)
        h100=self.envelope(hi,hi)[0]
        x100=1.5*h100*self.cap
        upper=self.cap*(eu+1.5*h100*math.sinh(squeeze)+2.25*h100*h100*eu)
        i100=self.istar/hi**3
        lower=self.dbi(i100)[1]/i100
        today_l=(1-x100)**2*lower-(2*self.mu**2/self.lam)/(self.istar*self.astar**3)
        today_h=(1+x100)/(1-x100)*upper
        return dict(abs_w_upper_z100_3400=w,C1_abundance_upper_z1100=e,
                    present_E_over_I_interval=[today_l,today_h],
                    max_integral_abs_delta=d)


def full():
    both={}
    for foot in ["canonical","alt"]:
        grown=json.loads(GROW.read_text())["footings"][foot]
        masses={"turnaround":grown["turnaround"]["max_m_eV"],
                "cosmic":grown["epochs"]["1089"]["min_eV"],
                "1e-21":1e-21,"1e-20":1e-20,"1e-19":1e-19}
        out={}
        for name,m in masses.items():
            c=Model(foot,m)
            # A=18,40,70 comparison separates initial-state sensitivity and integration error.
            late=40.
            case=c.evolve(late,0.,0.,3e-10,True)
            case["tight_control"]=c.evolve(late,0.,0.,1.5e-11)["BBN"]["X"]
            case["forward"]=c.forward_bound(late,0.)
            # Cartesian backward and charge-reduced polar forward from its BBN endpoint.
            # At the initial A=40 the phase-insensitive energy should match directly.
            qbb=case["BBN"]
            rt=c.early(qbb["alignment"],qbb["vabs"],late)
            ref=case["history"][0]
            rt["relative_E_return_error"]=abs(rt["e_over_I"]/ref["e_over_I"]-1)
            assert rt["relative_E_return_error"]<1e-5
            case["independent_roundtrip"]=rt
            case["necessary"]=c.necessary() if c.bbn<LEFT else None
            case["m_eV"]=m
            case["numbers"]=dict(A_BBN=c.bbn,A_rec=c.rec,eps=c.eps,beta=c.beta,astar=c.astar,
                                 Qcap=c.cap)
            if foot=="canonical" and name in ("cosmic","turnaround","1e-20"):
                case["other_launches"]={a:c.evolve(a,0.,0.)["BBN"]["X"] for a in [18,70]}
                case["squeezed"]=[]
                for r in [.0003,.01,.02,.25,1.,2.]:
                    for phi in np.arange(8)*math.pi/4:
                        v=c.evolve(12,r,float(phi))
                        case["squeezed"].append({k:v[k] for k in ["r","angle","BBN","max_charge_error"]})
            out[name]=case
        early_cases={}
        for name in ("turnaround","cosmic","1e-20"):
            c=Model(foot,masses[name])
            early_cases[name]=[c.early(d) for d in (-1.,0.,1.)]
        out["BBN_initialized"]=early_cases
        c=Model(foot,1e-20)
        out["open_set_1e-20"]=dict(r=.0003,C1_bound=c.forward_bound(40.,.0003),
            BBN_X_by_eight_phases=[c.evolve(40.,.0003,float(phi),2e-9)["BBN"]["X"]
                                  for phi in np.arange(8)*math.pi/4])

        # This numerical threshold is for the r=0, A=40 initial-state family.
        root=brentq(lambda lm:Model(foot,10**lm).evolve(40.,0.,0.,5e-10)["BBN"]["X"]-.067,
                    -21.,-20.,xtol=1e-7)
        out["BBN_threshold_circular_eV"]=10**root
        out["at_circular_threshold_forward_C1"]=Model(foot,10**root).forward_bound(40.,0.)
        threshold=brentq(lambda lg:Model(foot,10**lg).necessary()["C1_implies_X_at_least"]-.067,
                         -23.,-19.)
        out["bound_crossing_eV"]=10**threshold
        # Uniform-in-m bound: geometry, eps and late H are largest at the left mass.
        # ymin at z1100 is mass-independent; delta_q*A_rec^2 is largest at right.
        low,high=Model(foot,masses["turnaround"]),Model(foot,1e-21)
        lo=2.
        h2,ecap,_=low.envelope(lo,low.rec)
        ymin=high.istar/(4*high.cap*high.rec**3)
        dq=(high.cap-1)/high.cap*(2*high.mu**2/(math.sqrt(high.lam)*ymin))**2
        dint=.375/lo**2+2.25*ecap*low.eps/lo+1.125*low.lam_h*low.rec**2+.5*dq*high.rec**2
        hrec=math.sqrt(low.fluid(low.rec)+low.eps*1.001/(low.cap*low.rec**3))
        e2=math.cosh(math.acosh(1.001*low.cap*(1+1.5*hrec)**2)+dint)
        vb2=(1-LEFT**4/20)**2*LEFT**6/(2*low.cap**2*e2*(1+1.5*h2)**2*lo**3)
        out["whole_TA_to_1e-21_X_floor"]=high.eps*(vb2/(2*high.bbn**2)-high.bbn/high.cap)
        assert out["whole_TA_to_1e-21_X_floor"]>.09
        both[foot]=out
    return both


if __name__=="__main__":
    result=dict(footings=full(),sha256={str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest()
                  for f in [Path(__file__),GROW]})
    file=Path(sys.argv[1]) if len(sys.argv)>1 else HERE/"results.json"
    file.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
