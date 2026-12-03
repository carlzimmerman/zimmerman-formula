"""Positive-charge FLRW capped-frame Hamiltonian, compared to its saturated limit."""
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
from background import Model, GROW, ROOT, EV


class Capped(Model):
    def __init__(self,foot,m_ev,saturated=False):
        super().__init__(foot,m_ev)
        self.saturated=saturated
        self.ys=2*self.mu**2/math.sqrt(self.lam)
        self.binf=1/self.cap**2
        self.B=1+self.binf
        self.kmax=2*self.mu**2/self.lam
        self.omega/=math.sqrt(self.B)
        self.astar*=self.B**.25
        self.istar/=self.B**.75
        self.eps*=self.B**.25
        self.beta*=self.B**.25
        self.lam_h*=self.B
        self.bbn/=self.B**.25
        self.rec/=self.B**.25

    def coefficients(self,y,x):
        """Returns U_Y's regularized force, plus the corrections to Cartesian kinetic energy."""
        if self.saturated:
            return (1.,self.binf*self.cap*x/self.B+self.cap**2/(2*self.B),
                    -self.cap**2/(2*self.B),self.binf,self.cap,(x+self.binf*self.cap)/self.B)
        i=y*self.cap
        for _ in range(4):
            q,_=self.dbi(i)
            i=y*q
        t=self.ys/i
        h=math.hypot(1,t)
        q=self.cap-(self.cap-1)*t*t/(h*(1+h))
        iqprime=(self.cap-1)*t*t/h**3
        yqp=iqprime/(1-iqprime/q)
        s=self.ys/(y+self.ys)
        b=(1-s)/q**2
        D=1+b
        db=((self.cap-1)*t*t*(self.cap+q)/(h*(1+h))-self.cap**2*s)/(self.cap**2*q**2)
        ybp=b*(s-2*yqp/q)
        # Add artificial phase centrifugal force m^2*x^2/B to the radial equation.
        force=q*q/D+x*x*db/(self.B*D)-(x-q)**2*ybp/D**2+2*b*yqp*(x-q)/D
        stiff=-.5*x*x*db/(self.B*D)
        kw=self.kmax/y*(1-t/h)
        uadd=stiff+b*q*x/D+q*q/(2*D)-kw
        padd=stiff-q*q/(2*D)+kw
        return force*self.B/self.cap**2,uadd,padd,b,q,(x+b*q)/D

    def state(self,A,w,v):
        y=self.istar/self.cap*abs(w)**2
        x=self.istar/A**3/y
        freq,ue,pe,b,q,qtrue=self.coefficients(y,x)
        kinetic=.5*abs(v)**2/(self.B*A**6)
        e=kinetic+ue*y/(self.cap*self.istar)
        p=kinetic+pe*y/(self.cap*self.istar)
        h=math.sqrt(self.fluid(A)+self.eps*e)
        return h,e,p,freq,b,qtrue,y

    def launch(self,A,r=0.,phi=0.):
        u=math.cosh(r)+math.sinh(r)*np.exp(1j*phi)
        du=-1j*(math.cosh(r)-math.sinh(r)*np.exp(1j*phi))
        w=u*A**-1.5
        v0=A**1.5*du
        h0=self.state(A,w,v0)[0]
        k=self.eps/(self.B*A**3)
        qa=1-1.125*k*abs(u)**2
        qb=1.5*k*(u.conjugate()*du).real
        h=2*h0*h0/(qb+math.sqrt(qb*qb+4*qa*h0*h0))
        v=A**1.5*(du-1.5*h*u)
        assert abs(self.state(A,w,v)[0]/h-1)<1e-12
        return w,v

    def pressure_envelope(self,A,r):
        """Control the exact nonlinear oscillator with its amplitude potential, not integrated detuning."""
        L=min(A,1/(3401*self.astar))
        R=1/(101*self.astar)
        imin=self.istar/R**3
        ymin=.95*imin
        gap=self.cap-1
        # Bootstrap E0=(|U'|^2+|U|^2)/2<=1.001. Unit Wronskian then gives
        # .95 I<Y<1.05 I, |I/Y-q| and |I/Y-q_s|<.051 throughout.
        ydq=.5*gap*self.ys**2/ymin
        yyqp=2*gap*self.ys**2/ymin
        ydb=self.ys+3*ydq
        yybp=self.ys+2*yyqp
        du=self.kmax+2*ydq+.051**2*ydb/2
        br=self.kmax+.051*yyqp+.051**2*yybp/2
        dp=self.kmax+2*ydq+1.2*ydb
        dw=self.B*du/(self.cap*imin)
        residual_integral=self.B*br/(self.cap*imin)
        base=2.01
        b=base*self.eps/L**3
        h=(math.sqrt(self.fluid(L))+math.sqrt(b))/(1-1.5*math.sqrt(b))
        ec=base*(1+1.5*h)**2
        gc=.375/L**2+2.25*self.eps*(ec+2*self.kmax/(self.cap*imin))/L+1.125*self.lam_h*R**2
        S=math.acosh(math.cosh(2*r)+2*dw+residual_integral)+gc
        bound=math.cosh(S)
        assert bound<1.001 and A<R
        p_over_e=((1+1.5*h)*math.sinh(S)/self.B+2.25*h*h*bound/self.B+
                  dp/(self.cap*imin))*self.cap/(1-self.kmax/imin)
        return dict(E0_upper=bound,geometric_integral=gc,nonlinear_potential_offset=dw,
                    integrated_explicit_potential_change=residual_integral,
                    w_absolute_z100_3400=p_over_e)

    def trajectory(self,A=100.,r=0.,phi=0.,tol=8e-10,keep=False):
        def rhs(t,z):
            a=math.exp(t)
            w,v=complex(*z[:2]),complex(*z[2:4])
            h,e,p,freq,*_=self.state(a,w,v)
            dw=v/(a**3*h)
            dv=-a**3*freq*w/h
            return [dw.real,dw.imag,dv.real,dv.imag,-3*(e+p)/e]
        w,v=self.launch(A,r,phi)
        initial=self.state(A,w,v)
        grid=np.geomspace(A,self.bbn,121 if keep else 2)
        sol=solve_ivp(rhs,np.log([A,self.bbn]),[w.real,w.imag,v.real,v.imag,math.log(initial[1])],
            t_eval=np.log(grid),method="DOP853",rtol=tol,atol=tol*1e-2)
        assert sol.success
        rows=[]
        for a,s in zip(grid,sol.y.T):
            w,v=complex(*s[:2]),complex(*s[2:4])
            h,e,p,freq,b,qtrue,y=self.state(a,w,v)
            rows.append(dict(z=1/(a*self.astar)-1,A=a,X=self.eps*(e*a**4-a/self.cap),
                             w=p/e,E_over_I=self.cap*e*a**3,h_over_rad=h*a*a,
                             q=qtrue,Y=y,b=b,freq=freq,angular_charge=-(w.conjugate()*v).imag,
                             energy_error=abs(math.exp(s[4])/e-1)))
        # Analytic virial estimate, requiring only E/I<2 up to recombination.
        # With Ebar=E+Kmax, T+Y/4<=Ebar, I^2/(4Y)<=Ebar. For I>=I_rec,
        # E/I<=2 bounds x=I/Y<8.01, Y>=I/8.01. Use conservative residual bound.
        h=initial[0]
        alpha=1.5*math.sqrt(2)*h/math.sqrt(self.B)
        irec=self.istar/self.rec**3
        ylo=irec/8.01
        small=(self.cap-1)*(self.ys/ylo)**2
        # |Rvir-Kmax| <= Kmax + Y b |Yq'| |x-q|/D + Y |Yb'|(x-q)^2/(2D^2).
        # Y*|Yq'| <= 2(qcap-1) Ys^2/ylo and Y*|Yb'| <= Ys+2Y*|Yq'|.
        y_yqp=2*(self.cap-1)*self.ys**2/ylo
        residual=self.kmax+9.1*y_yqp+.5*9.1**2*(self.ys+2*y_yqp)
        # Apply this bound to Ebar for the whole interval. Lower measured with E.
        cinit=rows[0]["E_over_I"]+self.kmax/(self.istar/A**3)
        hi=((1+alpha)*cinit+residual/irec)/(1-alpha)
        lo=(1-alpha)**2*cinit-(residual+self.kmax)/irec
        assert hi<2 and ylo>100*self.ys and small<1e-12
        return dict(BBN=rows[-1],launch=rows[0],C1_E_over_I_interval=[lo,hi],
                    max_charge_error=max(abs(z["angular_charge"]-1) for z in rows),
                    max_energy_error=max(z["energy_error"] for z in rows),
                    largest_frequency_correction=max(abs(z["freq"]-1) for z in rows),
                    history=rows if keep else [])

def derivative_test(c):
    mp.mp.dps=55
    ys=mp.mpf(c.ys)
    lam=mp.mpf(c.lam)
    mu=mp.mpf(c.mu)
    B=mp.mpf(c.B)
    cap=mp.mpf(c.cap)
    def energy(y,i):
        charge=y*cap
        for _ in range(25):
            q=1+charge/(2*mu**2)/mp.sqrt(1+(charge/ys)**2)
            charge=y*q
        b=y/(y+ys)/q**2
        K=2*mu**2/lam*(1-1/mp.sqrt(1+(charge/ys)**2))
        return (i**2/y/2+b*q*i+y*q*q/2)/(1+b)-K
    errors=[]
    for scale in [.002,1.,1e3,1e12]:
        y=scale*ys
        for rat in [.04,1.002,11.]:
            i=rat*y
            predicted=c.coefficients(float(y),float(rat))
            true=(2*mp.diff(lambda Y:energy(Y,i),y)+rat**2/B)*B/cap**2
            e=energy(y,i)/y-rat**2/(2*B)
            p=(i*mp.diff(lambda I:energy(y,I),i)-energy(y,i))/y-rat**2/(2*B)
            for theory,ref in zip(predicted[:3],(true,e,p)):
                errors.append(abs(theory-float(ref))/max(1,abs(float(ref))))
    return max(errors)


if __name__=="__main__":
    out={}
    for foot in ["canonical","alt"]:
        gr=json.loads(GROW.read_text())["footings"][foot]
        masses={"turnaround":gr["turnaround"]["max_m_eV"],"cosmic":gr["epochs"]["1089"]["min_eV"],"heavy":1e-20}
        out[foot]={}
        for name,m in masses.items():
            c=Capped(foot,m)
            true=c.trajectory(100.,keep=True)
            sat=Capped(foot,m,True).trajectory(100.)
            true["mass"]=m
            true["C1_pressure"]=c.pressure_envelope(100.,0.)
            true["saturated_BBN_X"]=sat["BBN"]["X"]
            true["saturated_relative_BBN_discrepancy"]=abs(sat["BBN"]["X"]/true["BBN"]["X"]-1)
            true["tighter_BBN_X"]=c.trajectory(100.,tol=4e-11)["BBN"]["X"]
            true["derivative_check"]=derivative_test(c)
            assert true["derivative_check"]<1e-12 and true["max_charge_error"]<2e-6 and true["max_energy_error"]<2e-6
            out[foot][name]=true
        # A=20 is a separate boundary condition, used for an inexpensive search.
        threshold=brentq(lambda lm:Capped(foot,10**lm).trajectory(20.)["BBN"]["X"]-.067,-21.,-20.)
        atroot=Capped(foot,10**threshold).trajectory(100.)
        out[foot]["A20_BBN_crossing_eV"]=10**threshold
        out[foot]["A100_BBN_at_A20_crossing"]=atroot["BBN"]["X"]
    files=[Path(__file__),GROW,HERE.parent/"background/background.py"]
    result=dict(footings=out,sha256={str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files})
    name=Path(sys.argv[1]) if len(sys.argv)>1 else HERE/"results.json"
    name.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
