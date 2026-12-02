"""Finite-mu mixed Newtonian clock IVP with the operative one-sided gradient stiffness."""
import json
from math import pi
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve_banded
from scipy.optimize import brentq
from scipy.special import spherical_jn
import sympy as sp


HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
sys.path.insert(0,str(ROOT/"fable52_push/COL1_clock_collapse"))
import col1_lib as L
KD=json.loads((ROOT/"closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json").read_text())
FORM=json.loads((ROOT/"action_search_2026_11_05/AC21_smooth_3d/iter_6_fast_decay/form.json").read_text())
AI=1/11
R=2000.
C=299792.458
LSTAR=.0217


def stiffness_coefficients():
    q,t=sp.symbols("q t")
    prior=sp.Integer(0)
    pieces=[]
    for x,y,expr in FORM["pieces"]:
        left,right=sp.Rational(x),sp.Rational(y)
        second=sp.sympify(expr,locals={"q":q})
        first=prior+sp.integrate(second,(q,left,q))
        def shifted(poly):
            return [float(z) for z in sp.Poly(poly.subs(q,t+left),t).all_coeffs()]
        pieces.append((float(left),float(right),shifted(first),shifted(second)))
        prior=first.subs(q,right)
    assert prior==1
    return pieces


PIECES=stiffness_coefficients()


def blend(Pi,b):
    z=Pi/b
    f=np.maximum(Pi,0.)
    d=np.ones_like(Pi)
    d[z<=0]=0.
    for lo,hi,first,second in PIECES:
        sel=(z>lo)&(z<hi if hi==1 else z<=hi)
        if np.any(sel):
            s=z[sel]-lo
            f[sel]=b*np.polyval(first,s)
            d[sel]=np.polyval(second,s)
    return f,d


class Flow:
    def __init__(self,mu,n,lstar=LSTAR):
        s=KD["footings"]["canonical"]["setting"]
        self.cos=L.Cosmo(s["h"],s["omega_d"],s["omega_b"])
        self.a0=L.a0_of("canonical")
        self.b=4*self.a0**2/(C*C*L.G)
        self.mu=mu/1000.
        self.gamma=.5*L.K*lstar*lstar
        self.X=np.linspace(0,R,n+1)
        self.k=brentq(lambda z:spherical_jn(1,z),4.,5.)/R
        self.j1=spherical_jn(1,self.k*self.X)
        self.j1[[0,-1]]=0.
        self.m=(4*pi/3)*self.cos.nbar0*np.diff(self.X**3)
        self.M=(4*pi/3)*self.cos.nbar0*self.X**3
        self.q=np.zeros(n+1)
        self.max_constraint=0.
        self.max_y=0.
        self.max_weakness=0.
        self.min_local_dust=np.inf
        self.max_active=0.
        self.max_gradient_fraction=0.

    def field(self,a,x):
        r=a*x
        V=(4*pi/3)*np.diff(r**3)
        dr=.5*(r[2:]-r[:-2])
        rho=self.cos.nbar0/a**3
        delta=rho*(np.diff(self.X**3)/np.diff(x**3)-1.)
        beta=self.mu**2*self.gamma/L.K
        kappa=self.mu**2/L.K
        gface=L.G/r[1:-1]**2
        q=self.q
        for i in range(15):
            Pi=np.diff(q)/V
            f,d=blend(Pi,self.b)
            y=gface*q[1:-1]
            assert np.max(np.abs(y))<self.a0
            U=y/(1-np.abs(y)/self.a0)
            residual=np.diff(delta-Pi-beta*f)+kappa*dr*U
            scale=max(np.max(np.abs(delta)),1.e-6)
            error=np.max(np.abs(residual))/scale
            if error<4e-11: break
            inv=(1+beta*d)/V
            diag=inv[:-1]+inv[1:]+kappa*dr*gface/(1-np.abs(y)/self.a0)**2
            matrix=np.zeros((3,len(y)))
            matrix[0,1:]=-inv[1:-1]
            matrix[1]=diag
            matrix[2,:-1]=-inv[1:-1]
            step=solve_banded((1,1),matrix,-residual)
            scale_step=1.
            while np.max(np.abs((q[1:-1]+scale_step*step)*gface))>=.995*self.a0:
                scale_step*=.5
            q[1:-1]+=scale_step*step
        else:
            raise ArithmeticError("nonlinear field did not converge")
        self.max_constraint=max(self.max_constraint,error)
        self.max_y=max(self.max_y,np.max(np.abs(y))/self.a0)
        h=(rho+delta-Pi)/kappa
        self.max_weakness=max(self.max_weakness,np.max(abs(h))/C**2)
        self.min_local_dust=min(self.min_local_dust,np.min((rho+delta-Pi)/rho))
        self.max_active=max(self.max_active,float(np.max(Pi/self.b)))
        stiff=self.gamma*np.diff(f)/dr
        self.max_gradient_fraction=max(self.max_gradient_fraction,
                                     float(np.max(abs(stiff))/max(1e-30,np.max(abs(U)))))
        A=U-stiff
        excess=self.M[1:-1]*(1-(x[1:-1]/self.X[1:-1])**3)
        force=A-gface*excess
        return force,Pi,delta

    def run(self,amp,steps):
        X=self.X
        x=X.copy()
        p=-AI**2*self.cos.H_of_a(AI)*amp*self.j1/self.k
        a=AI
        force,Pi,density=self.field(a,x)
        j=len(X)//2
        record=[]
        epochs=np.array([10.,5.,2.,1.,.5,0.])
        aa=np.unique(np.r_[np.linspace(AI,1.,steps+1),1/(1+epochs)])
        aa.sort()
        min_gap=1.
        for index,a in enumerate(aa):
            if np.min(abs(epochs-(1/a-1)))<1e-9:
                excess=self.M[j]*(1-(x[j]/X[j])**3)
                disp=-self.k*np.sum((x-X)*self.j1*X**2)/np.sum(self.j1**2*X**2)
                record.append(dict(z=max(1/a-1,0.),displacement_mode=disp,
                                   central_density_contrast=density[0]/(self.cos.nbar0/a**3),
                                   excess_within_material_midpoint=excess,polarization_within_midpoint=self.q[j],
                                   mid_polar_fraction=self.q[j]/excess if abs(excess)>1e-3 else None,
                                   linear_polar_fraction=(self.k/a)**2/(self.mu**2+(self.k/a)**2),
                                   min_Pi_over_blend=float(np.min(Pi))/self.b,max_Pi_over_blend=float(np.max(Pi))/self.b))
            if index==len(aa)-1:break
            nxt=aa[index+1]
            da=nxt-a
            half=.5*(a+nxt)
            p[1:-1]+=.5*da*force/self.cos.H_of_a(a)
            x+=da*p/(half**3*self.cos.H_of_a(half))
            gap=float(np.min(np.diff(x)/np.diff(X)))
            min_gap=min(min_gap,gap)
            if gap<=0: raise ArithmeticError("fold")
            force,Pi,density=self.field(nxt,x)
            p[1:-1]+=.5*da*force/self.cos.H_of_a(nxt)
        def rhs(a,state):
            D,P=state
            H=self.cos.H_of_a(a)
            growth=L.K*self.cos.nbar0/a**3*self.mu**2/(self.mu**2+(self.k/a)**2)
            return [P/(a**3*H),a*growth*D/H]
        sol=solve_ivp(rhs,(AI,1.),[0.,AI**2*self.cos.H_of_a(AI)*amp],method="DOP853",
                      atol=1e-16,rtol=3e-12,dense_output=True)
        for row in record:
            row["independent_linear_mode"]=float(sol.sol(1/(1+row["z"]))[0])
        return dict(mu_per_Mpc=self.mu*1000,cells=len(self.m),base_steps=steps,amplitude=amp,history=record,
                    minimum_comoving_spacing_over_initial=min_gap,max_abs_y_over_a0=self.max_y,
                    max_constraint_residual_over_density=self.max_constraint,max_abs_h_over_c2=self.max_weakness,
                    max_Pi_over_blend=self.max_active,minimum_dust_density_over_mean=self.min_local_dust,
                    max_stiffness_force_over_U=self.max_gradient_fraction,total_cold_Msun=float(np.sum(self.m)),
                    net_polarization_Msun=float(np.sum(np.diff(self.q))))


def main():
    output=[]
    for mu in (3.71,198.25):
        for amp,n,steps in ((0.,80,128),(1e-5,96,256),(1e-5,192,512),(.2,96,256),(.2,192,512)):
            row=Flow(mu,n).run(amp,steps)
            if amp==0.:
                assert row["max_abs_y_over_a0"]==0. and row["minimum_comoving_spacing_over_initial"]==1.
            if amp==1e-5:
                last=row["history"][-1]
                assert abs(last["displacement_mode"]/last["independent_linear_mode"]-1)<1.e-3
            assert abs(row["net_polarization_Msun"])/row["total_cold_Msun"]<1.e-13
            output.append(row)
    return output


if __name__=="__main__":
    Path(sys.argv[1]).write_text(json.dumps(main(),indent=2,allow_nan=False)+"\n")
