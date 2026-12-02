"""Orientation-even homogeneous charge Legendre transform and Friedmann/radial evolution."""
import hashlib
import json
import math
from pathlib import Path
import sys

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"background"))
from background import Model,GROW,ROOT

ALPHA=.05


class Even(Model):
    def __init__(self,foot,mass,saturated=False,strength=ALPHA):
        super().__init__(foot,mass)
        self.ys=2*self.mu**2/math.sqrt(self.lam)
        self.kmax=2*self.mu**2/self.lam
        self.saturated=saturated
        self.strength=strength

    def material(self,y,x):
        # The partial Y derivative below holds Q fixed after inverting I=L_Q.
        if self.saturated:
            q=self.cap
            alpha=self.strength
            eta=lq=K=0.
        else:
            i=y*self.cap
            for _ in range(4):
                q,_=self.dbi(i)
                i=y*q
            d=self.ys/i
            h=math.hypot(1,d)
            q=self.cap-(self.cap-1)*d*d/(h*(1+h))
            iqprime=(self.cap-1)*d*d/h**3
            lq=iqprime/(q-iqprime)
            eta=self.ys/y
            alpha=self.strength*math.exp(-eta)
            K=self.kmax*(1-d/h)
        R=x/q
        qhat=R/(1+alpha*np.sign(R-1))
        for _ in range(5):
            s=(qhat-1)*(qhat+1)
            h=math.hypot(1,s)
            z=s/h
            derivative=1+alpha*(z+2*qhat*qhat/h**3)
            qhat-=(qhat*(1+alpha*z)-R)/derivative
        Q=q*qhat
        s=(qhat-1)*(qhat+1)
        h=math.hypot(1,s)
        F=s*(s/(1+h))
        z=s/h
        # F-(1+s)F' is bounded even when Q is far off the algebraic D0 branch.
        comb=(1-s)/h-1
        ul_y=-q*q*(s+alpha*((1+eta)*F+2*lq*comb))
        # V(Y)=Yq^2/2-K on the D0 branch.
        pressure_Y=.5*q*q*(s+alpha*F)+K/y
        energy_Y=x*Q-pressure_Y
        residual=abs(Q*(1+alpha*z)-x)/x
        return ul_y,energy_Y,pressure_Y,Q,residual

    def state(self,A,logw,v):
        w=math.exp(logw)
        y=self.istar/self.cap*w*w
        x=self.istar/(A**3*y)
        force,ue,pe,Q,res=self.material(y,x)
        kinetic=.5*v*v/A**6
        e=kinetic+y*ue/(self.cap*self.istar)
        p=kinetic+y*pe/(self.cap*self.istar)
        h=math.sqrt(self.fluid(A)+self.eps*e)
        return h,e,p,force/self.cap**2,Q,res

    def pressure_bound(self,A=100.):
        """Uniform instantaneous pressure about the exact saturated circular energy minimum."""
        L=min(A,1/(3401*self.astar))
        R=1/(101*self.astar)
        imin=self.istar/R**3
        dmax=1+ALPHA*(1+2*math.sqrt(2))
        # Bootstrap saturated radial energy Es <= 1.001.
        off=math.sqrt(.002*dmax)
        rmax=(math.sqrt(4+off**2)+off)/2
        rmin=1/rmax
        ymin=rmin**2*imin/self.cap
        ydelta=.5*(self.cap-1)*self.ys**2/ymin
        yyprime=2*(self.cap-1)*self.ys**2/ymin
        # Both actual and saturated optimizing rates lie in [x/(1+alpha),x/(1-alpha)].
        smax=max((self.cap/rmin**2/(1-ALPHA))**2-1,1-(1/rmax**2/(1+ALPHA))**2)
        fmax=.5*smax*smax
        kap=self.kmax
        dus=kap+(1+3*ALPHA)*self.cap*ydelta+.5*ALPHA*self.cap**2*self.ys*fmax
        br=kap+3*ALPHA*self.cap*yyprime+.5*ALPHA*self.cap**2*self.ys*fmax
        offset=dus/(self.cap*imin)
        explicit=br/(self.cap*imin)
        b=2*self.eps/L**3
        h=(math.sqrt(self.fluid(L))+math.sqrt(b))/(1-1.5*math.sqrt(b))
        ecap=2*(1+1.5*h)**2
        gint=.375/L**2+2.25*self.eps*ecap/L+1.125*self.lam_h*R**2
        mmax=rmax*gint+math.sqrt((rmax*gint)**2+2*(2*offset+explicit))
        assert 1+.5*mmax*mmax<1.001
        # |r-r^{-1}|<=sqrt(dmax)*mmax and |r'|<=mmax, prime=d/d(m q_s t).
        qoff=(self.cap*math.sqrt(dmax)*mmax/rmin+ydelta/ymin)/(1-ALPHA)
        sb=2*qoff+qoff*qoff
        pbound=.5*(mmax+1.5*h*rmax)**2+.5*rmax**2*(sb+ALPHA*sb**2/2)+kap/(self.cap*imin)
        wbound=self.cap*pbound/(1-kap/imin)
        return dict(w_abs_z100_3400=wbound,saturated_energy_excess_upper=.5*mmax**2,
                    radial_velocity_bound=mmax,geometric_integral=gint,
                    Legendre_discrepancy=offset,integrated_explicit_change=explicit)

    def run(self,A=100.,tol=2e-8,detailed=False,departure=0.):
        # A^1.5 times amplitude is 1+departure and has zero proper-time derivative.
        w=(1+departure)*A**-1.5
        h0=self.state(A,math.log(w),0.)[0]
        h=h0/math.sqrt(1-1.125*self.eps*w*w)
        v=-1.5*h*w*A**3
        _,ei,*_=self.state(A,math.log(w),v)
        def rhs(t,z):
            a=math.exp(t)
            w=math.exp(z[0])
            h,e,p,freq,*_=self.state(a,z[0],z[1])
            return [z[1]/(a**3*w*h),-a**3*w*freq/h,-3*(e+p)/e]
        grid=np.geomspace(A,self.bbn,141 if detailed else 2)
        sol=solve_ivp(rhs,np.log([A,self.bbn]),[math.log(w),v,math.log(ei)],method='DOP853',
                      t_eval=np.log(grid),first_step=.05/A**2,rtol=tol,atol=tol*1e-3)
        assert sol.success
        rows=[]
        for a,z in zip(grid,sol.y.T):
            h,e,p,force,Q,res=self.state(a,z[0],z[1])
            rows.append(dict(A=a,z=1/(a*self.astar)-1,BBN_excess=self.eps*(e*a**4-a/self.cap),
                             E_over_I=self.cap*e*a**3,w=p/e,H_over_Hrad=h*a*a,
                             phase_Q=Q,energy_error=abs(math.exp(z[2])/e-1),constitutive_error=res))
        # C1(c) from a virial inequality, without following high-frequency late oscillations.
        imin=self.istar/self.rec**3
        acoef=(1-ALPHA*self.cap**2)/2
        delta=1.5*self.cap*rows[0]["H_over_Hrad"]/A**2/math.sqrt(2*acoef)
        xmax=4*(1+ALPHA)  # from E/I<=2 and U >= I^2/[2(1+alpha)Y]+acoef*Y
        ymin=imin/xmax
        gmax=1+(xmax/(1-ALPHA))**2  # conservative bound for |F|
        YYqp=2*(self.cap-1)*self.ys**2/ymin
        rb=self.kmax+.5*ALPHA*self.cap**2*self.ys*gmax+3*ALPHA*self.cap*YYqp
        initial=rows[0]["E_over_I"]
        low=(1-delta)**2*initial-rb/imin
        high=((1+delta)*initial+rb/imin)/(1-delta)
        assert high<2 and delta<1
        return dict(launch_A=A,launch_departure=departure,launch=rows[0],BBN=rows[-1],
                    C1c=[low,high],max_energy_error=max(s["energy_error"] for s in rows),
                    max_inverse_residual=max(s["constitutive_error"] for s in rows),
                    history=rows if detailed else [])

def check(c):
    mp.mp.dps=55
    cap,ys,lam,mu=map(mp.mpf,[c.cap,c.ys,c.lam,c.mu])
    def L(y,Q):
        i=y*cap
        for _ in range(25):
            q=1+i/(2*mu**2)/mp.sqrt(1+(i/ys)**2)
            i=y*q
        K=2*mu**2/lam*(1-1/mp.sqrt(1+(i/ys)**2))
        al=mp.mpf('.05')*mp.exp(-ys/y)
        return y*((Q*Q-q*q)/2+al*q*q*(mp.sqrt(1+(Q**2/q**2-1)**2)-1)/2)+K
    residual=[]
    for level in [.002,1,1e3,1e12]:
        y=ys*level
        for x in [.02,.85,1,1.02,35,1e5]:
            twoUY,e,p,q,_=c.material(float(y),x)
            Q=mp.mpf(q)
            vals=[(-2*mp.diff(lambda Y:L(Y,Q),y),twoUY),(L(y,Q)/y,p),
                  (x*Q-L(y,Q)/y,e),(mp.diff(lambda u:L(y,u),Q)/y,x)]
            residual.extend([abs(float(v)-test)/max(1,abs(float(v))) for v,test in vals])
    return max(residual)


if __name__=="__main__":
    out={}
    for foot in ["canonical","alt"]:
        g=json.loads(GROW.read_text())["footings"][foot]
        masses={"heavy":1e-20,"cosmic":g["epochs"]["1089"]["min_eV"],
                "turnaround":g["turnaround"]["max_m_eV"]}
        data={}
        for name,m in masses.items():
            c=Even(foot,m)
            row=c.run(detailed=True)
            row["mass_eV"]=m
            row["C1a"]=c.pressure_bound(100.)
            row["high_precision_material_residual"]=check(c)
            row["tight_BBN"]=c.run(tol=2e-10)["BBN"]["BBN_excess"]
            row["saturated_BBN"]=Even(foot,m,True).run()["BBN"]["BBN_excess"]
            row["A40_BBN"]=c.run(40.)["BBN"]["BBN_excess"]
            canonical=Model(foot,m).evolve(40.,0.,0.,3e-9)["BBN"]["X"]
            recovery=Even(foot,m,strength=0.).run(40.,tol=1e-9)["BBN"]["BBN_excess"]
            row["alpha_zero_recovery_relative"]=abs(recovery/canonical-1)
            assert row["alpha_zero_recovery_relative"]<1e-6
            if name=="heavy":
                row["amplitude_brackets"]=[c.run(100.,departure=v) for v in [-.0002,.0002]]
            assert row["max_energy_error"]<2e-5 and row["max_inverse_residual"]<1e-12
            assert row["high_precision_material_residual"]<1e-12
            data[name]=row
        logcrit=brentq(lambda z:Even(foot,10**z).run(16.)["BBN"]["BBN_excess"]-.067,-21,-20)
        data["A16_threshold_eV"]=10**logcrit
        data["A100_X_at_A16_threshold"]=Even(foot,10**logcrit).run()["BBN"]["BBN_excess"]
        out[foot]=data
    files=[Path(__file__),GROW,HERE.parent/"background/background.py"]
    result=dict(footings=out,sha256={str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files})
    dest=Path(sys.argv[1]) if len(sys.argv)>1 else HERE/"results.json"
    dest.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
