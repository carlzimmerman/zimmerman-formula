"""Exact separate-universe homogeneous constraint and charge response, Mpc units."""
from hashlib import sha256
import json
import math
from pathlib import Path
import platform

import mpmath as mp
import numpy as np
import scipy
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, minimize_scalar

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
FIT=ROOT/"closure_2026_11_07/F1A_primary_cmb_audit/f1a.json"
KR1=ROOT/"closure_2026_11_08/KR1_running_k_mass/kr1.json"
C_KMS=299792.458
X=5.41
BP=2*(1+1/X)
MT=20.
NAMES=("dust","D0","product","perspective")


class Patch:
    def __init__(self,foot="canonical",radiation=True,tol=2.e-11):
        data=json.loads(FIT.read_text())[foot]["best_B2"]
        d=json.loads(KR1.read_text())["footings"][foot]["D0"]
        self.mu=d["mu"]; self.lam=d["lam"]; self.C=1/self.lam
        self.H=100*data["h"]/C_KMS
        hnorm=3*(100/C_KMS)**2
        self.I0=hnorm*data["oc"];self.B0=hnorm*data["ob"]
        self.rad=hnorm*2.47e-5*(1+.2271*3.046) if radiation else 0.
        z=self.I0/(2*self.mu**2)
        excess=self.I0*z/(1+np.hypot(1,np.sqrt(self.lam)*z))
        self.L=3*self.H**2-self.rad-self.I0-self.B0-excess
        self.tol=tol

    def thermo(self,I,R,model):
        z=I/(2*self.mu**2); rr=np.hypot(1,math.sqrt(self.lam)*z)
        B=2*self.L+BP*I; u=R/B; b=BP*I/B
        s=u**4/(1+u**4)
        ex=I*z/(1+rr); q0=z/rr
        d20=1/(2*self.mu**2*rr**3)
        p0=I*z/(rr*(1+rr))
        if model=="dust":ex=q0=d20=p0=0.
        g=qi=gr=gii=gir=grr=0.
        if model=="product":
            ds=4*u**3/(1+u**4)**2
            dds=4*u**2*(3-5*u**4)/(1+u**4)**3
            coef=1/(4*MT**2)
            g=coef*I**2*s
            qi=coef*I*(2*s-b*u*ds)
            gr=coef*I**2*ds/B
            gii=coef*(2*s+4*s*(1-s)*(-4*b+5*b*b-8*b*b*s))
            gir=coef*I/B*((2-b)*ds-b*u*dds)
            grr=coef*(I/B)**2*dds
        elif model=="perspective":
            w=math.log1p(u**4)
            F=math.expm1(w/4)
            fp=u**3*math.exp(-.75*w)
            fpp=3*u**2*math.exp(-1.75*w)
            g=self.C*B*F
            qi=self.C*BP*math.expm1(-.75*w)
            gr=self.C*fp
            grr=self.C*fpp/B
            gir=-BP*u*grr
            gii=(BP*u)**2*grr
        Q=1+q0+qi
        Eii=d20+gii
        P=p0+I*qi-g+2*R*gr/3
        dr=2*R/(3*I)
        path1=Q+dr*gr
        path2=Eii+2*dr*gir+dr*dr*grr-2*R*gr/(9*I**2)
        return dict(E=I+ex+g,ex=ex+g,Q=Q,P=P,Eii=Eii,Eg=g,ER=gr,EIR=gir,ERR=grr,
                    Q_gate=qi,gate_Hessian=gii,u=u,S=s,bulk_c2=I*path2/path1,chem_c2=I*Eii/Q)

    def val(self,x,k,model):
        I=self.I0/x**3;R=6*k*self.H**2/x**2
        return self.thermo(I,R,model)

    def drive(self,x,k,model):
        v=self.val(x,k,model)
        return (self.L*x*x+(self.I0+self.B0)/x+self.rad/x**2+x*x*v["ex"])/(3*self.H**2)-k

    def acceleration(self,x,k,model):
        v=self.val(x,k,model)
        return x*(2*self.L-v["E"]-3*v["P"]-self.B0/x**3-2*self.rad/x**4)/(6*self.H**2)

    def age(self,x,k,model):
        # Normalize integration interval for both early and late expansions.
        def func(t):
            return x/math.sqrt(self.drive(x*t,k,model))
        return quad(func,0,1,epsabs=1e-16,epsrel=self.tol,limit=120)[0]

    def bg_a(self,t,model):
        bg="dust" if model=="dust" else "D0"
        upper=1.
        while self.age(upper,0,bg)<t:upper*=2
        return brentq(lambda x:self.age(x,0,bg)-t,1e-14,upper,xtol=1e-14)

    def turning_x(self,k,model):
        if k<=0:return None
        mn=minimize_scalar(lambda x:self.drive(x,k,model),bounds=(.05,1.5),method="bounded")
        if mn.fun>=0:return None
        return brentq(lambda x:self.drive(x,k,model),1e-10,mn.x,xtol=1e-15)

    def turning_age(self,xt,k,model):
        ext=self.val(xt,k,model)["ex"]
        def integrand(t):
            # x=xt(1-t²), factor xt-x exactly out of the dust, radiation
            # and Lambda differences using the turning constraint itself.
            x=xt*(1-t*t)
            if t<1.e-5:ratio=-2*self.acceleration(xt,k,model)
            else:
                ex=self.val(x,k,model)["ex"]
                ratio=(-self.L*(x+xt)+(self.I0+self.B0)/(x*xt)
                       +self.rad*(x+xt)/(x*x*xt*xt)
                       +(x*x*ex-xt*xt*ext)/(xt*t*t))/(3*self.H**2)
            return 2*math.sqrt(xt/ratio)
        return quad(integrand,0,1,epsabs=1e-15,epsrel=self.tol,limit=120)[0]

    def gr_k(self,z):
        t=self.age(1/(1+z),0,"dust")
        def gap(x):
            k=self.drive(x,0,"dust")
            return self.turning_age(x,k,"dust")-t
        xt=brentq(gap,1e-5,.55,xtol=2e-15)
        return self.drive(xt,0,"dust")

    def snapshot(self,z,k,model):
        a=1/(1+z); bg="dust" if model=="dust" else "D0"
        t=self.age(a,0,bg);xt=self.turning_x(k,model); sign=1
        if xt:
            tt=self.turning_age(xt,k,model)
            if t>=2*tt:return dict(status="after formal crunch")
            if t>tt:t=2*tt-t;sign=-1
            def gap(x):return (tt if x==xt else self.age(x,k,model))-t
            x=brentq(gap,1e-10,xt)
        else:
            x=brentq(lambda v:self.age(v,k,model)-t,1e-10,max(4*a,2.))
        Hratio=sign*math.sqrt(max(0.,self.drive(x,k,model))/self.drive(a,0,bg))*a/x
        return dict(status="expanding" if sign>0 else "contracting",background_z=z,
                    contrast=(a/x)**3-1,Hpatch_over_Hflat=Hratio,local=self.observed(x,k,model))

    def curvature_from_z10_contrast(self,delta):
        a=1/11;xi=a/(1+delta)**(1/3);t=self.age(a,0,"dust")
        hi=.99999*self.drive(xi,0,"dust")
        return brentq(lambda k:self.age(xi,k,"dust")-t,-12.,hi)

    def observed(self,x,k,model):
        v=self.val(x,k,model);I=self.I0/x**3
        M=v["Q"]/math.sqrt(2*v["Eii"]) if v["Eii"]>0 else None
        return dict(patch_a=x,I_over_today=1/x**3,R_Mpc2=6*k*self.H**2/x**2,
                    Mchem_Mpc=M,length_2pi_Mpc=2*np.pi/M if M else None,
                    Q=v["Q"],S=v["S"],u=v["u"],Eii_Mpc2=v["Eii"],E_gate_over_I=v["Eg"]/I,
                    Q_gate=v["Q_gate"],E_R=v["ER"],w=v["P"]/v["E"],
                    chem_speed_squared_over_c2=v["chem_c2"],
                    chem_speed_kms=C_KMS*math.sqrt(v["chem_c2"]) if v["chem_c2"]>=0 else None,
                    bulk_derivative=v["bulk_c2"])

    def crossings(self,xend,k,model,key):
        xs=np.geomspace(min(xend*1e-6,1.e-5),xend,241)
        vals=[self.val(x,k,model)[key] for x in xs]
        return [brentq(lambda x:self.val(x,k,model)[key],a,b,xtol=1e-14)
                for a,b,fa,fb in zip(xs,xs[1:],vals,vals[1:]) if fa*fb<0]

    def history(self,k,model):
        xt=self.turning_x(k,model)
        bg="dust" if model=="dust" else "D0"
        ai=min(1/11,(xt/4 if xt else 1/11))
        ti=self.age(ai,0,bg)
        xi=brentq(lambda x:self.age(x,k,model)-ti,ai/4,min(2*ai,.98*xt) if xt else 2*ai)
        vi=math.sqrt(self.drive(xi,k,model));Hratio=(vi/xi)/(math.sqrt(self.drive(ai,0,bg))/ai)
        out=dict(k_over_H02=k,at_launch_background_z=1/ai-1,patch_dust_contrast=(ai/xi)**3-1,
                 Hpatch_over_Hbg=Hratio,initial_patch_a=xi)
        if xt:
            tt=self.turning_age(xt,k,model)
            a_t=self.bg_a(tt,model)
            out.update(turn=self.observed(xt,k,model),turn_z=1/a_t-1,crunch_z=1/self.bg_a(2*tt,model)-1,
                       time_H0=tt,turn_age_Gyr=.00326156378*tt/self.H,
                       turn_contrast=(a_t/xt)**3,acceleration_at_turn=self.acceleration(xt,k,model),
                       half_turn_radius_speed_kms=.234/xt*self.H*C_KMS*math.sqrt(self.drive(xt/2,k,model)))
            out["equal_charge_flat"]=self.observed(xt,0,bg)
        else:
            t=self.age(1.,0,bg)
            xmax=brentq(lambda x:self.age(x,k,model)-t,.001,3.)
            out["today"]=self.observed(xmax,k,model)
        xe=xt or xmax
        out["fixed_R_convexity_crossings"]=[]
        for x in self.crossings(xe,k,model,"Eii"):
            state=self.observed(x,k,model)
            state.update(Mchem_Mpc=None,length_2pi_Mpc=None,at_legendre_fold=True)
            te=self.age(x,k,model)
            out["fixed_R_convexity_crossings"].append(dict(state=state,
                       expansion_cosmic_z=1/self.bg_a(te,model)-1,
                       contraction_cosmic_z=1/self.bg_a(2*tt-te,model)-1 if xt else None))
        out["bulk_crossing_a"]=self.crossings(xe,k,model,"bulk_c2")
        xs=np.geomspace(xe*1e-7,xe,321)
        states=[self.val(x,k,model) for x in xs]
        out["sample_extrema"]={key:[min(v[key] for v in states),max(v[key] for v in states)]
                               for key in ("Q","chem_c2","bulk_c2","ER","Eii")}
        out["sample_extrema"]["P_over_E"]=[fun(v["P"]/v["E"] for v in states) for fun in (min,max)]
        cut=2*np.pi/.234
        def test(v):return v["Eii"]-v["Q"]**2/(2*cut**2)
        roots=[]
        for l,r,vl,vr in zip(xs,xs[1:],states,states[1:]):
            if test(vl)*test(vr)<0:
                x=brentq(lambda x:test(self.val(x,k,model)),l,r)
                age=self.age(x,k,model)
                roots.append(dict(x=x,expansion_z=1/self.bg_a(age,model)-1,
                                  contraction_z=1/self.bg_a(2*tt-age,model)-1 if xt else None))
        out["chem_length_cut_crossings"]=roots
        return out


def derivative_check(c):
    mp.mp.dps=65
    errors=[]
    for model in ("D0","product","perspective"):
        for mult,u0 in [(1.,0.),(150.,1.),(150.,-.7),(1e4,.2)]:
            i=mp.mpf(c.I0)*mult
            l=mp.mpf(c.L);bp=mp.mpf(BP);r=(2*l+bp*i)*u0
            mu=mp.mpf(c.mu);lam=mp.mpf(c.lam)
            def E(i,r):
                b=2*l+bp*i;u=r/b
                e=i+2*mu**2/lam*(mp.sqrt(1+lam*(i/(2*mu**2))**2)-1)
                if model=="product":e+=i*i/(4*MT**2)*u**4/(1+u**4)
                if model=="perspective":e+=b/lam*((1+u**4)**mp.mpf(".25")-1)
                return e
            v=c.thermo(float(i),float(r),model)
            for key,der in (("Q",(1,0)),("Eii",(2,0)),("ER",(0,1)),("EIR",(1,1)),("ERR",(0,2))):
                ref=float(mp.diff(E,(i,r),der))
                errors.append(abs(v[key]-ref)/max(1.e-16,abs(ref)))
    assert max(errors)<1e-12
    return dict(digits=mp.mp.dps,max_scaled_error=max(errors),points=12,derivatives_per_point=5)


def integration_check(c,k,model):
    z=c.history(k,model)
    start=z["initial_patch_a"];xt=z["turn"]["patch_a"];tt=z["time_H0"]
    ti=c.age(start,k,model)
    def rhs(t,y):return [y[1],c.acceleration(y[0],k,model)]
    def stop(t,y):return y[0]-start
    stop.direction=-1;stop.terminal=True
    def turn(t,y):return y[1]
    turn.direction=-1
    s=solve_ivp(rhs,(ti,2*tt),[start,math.sqrt(c.drive(start,k,model))],method="DOP853",
                rtol=2e-11,atol=1e-13,events=[turn,stop],max_step=tt/90)
    assert s.success and len(s.t_events[0])==1 and len(s.t_events[1])==1
    constraint=max(abs(v*v-c.drive(x,k,model)) for x,v in s.y.T)
    row=dict(time_relative=s.t_events[0][0]/tt-1,turn_x_relative=s.y_events[0][0,0]/xt-1,
             expansion_contraction_time_relative=(s.t_events[1][0]+ti)/(2*tt)-1,
             max_constraint_over_H02=constraint)
    assert max(abs(v) for v in row.values())<2e-8
    return row


def main():
    tables={}
    for foot in ("canonical","alt"):
        c=Patch(foot)
        target={}
        for z in (0.,.81,2.,4.31,6.,8.,20.,100.):
            k=c.gr_k(z)
            target[str(z)]={m:c.history(k,m) for m in NAMES}
        # Local-response cutoff along the growing family indexed by GR's turn epoch.
        def score(z):
            k=c.gr_k(z);xt=c.turning_x(k,"perspective")
            return c.observed(xt,k,"perspective")["Mchem_Mpc"]-2*np.pi/.234
        zstar=brentq(score,4.,8.,xtol=2e-12)
        threshold=c.history(c.gr_k(zstar),"perspective")
        fixed={str(k):{m:c.history(k,m) for m in NAMES} for k in (-1.5,.35,1.20,2.5)}
        selected={}
        for delta in (-.10,.05,.25,.50):
            kd=c.curvature_from_z10_contrast(delta)
            selected[str(delta)]={}
            for m in NAMES:
                h=c.history(kd,m)
                selected[str(delta)][m]=dict(k_over_H02=kd,z10=c.snapshot(10,kd,m),z2=c.snapshot(2,kd,m),
                                            turn_z=h.get("turn_z"),crunch_z=h.get("crunch_z"))
        mz=[]
        for z in np.expm1(np.linspace(0,np.log(101.),129)):
            k=c.gr_k(z);xt=c.turning_x(k,"perspective")
            mz.append(c.observed(xt,k,"perspective")["Mchem_Mpc"])
        assert min(np.diff(mz))>0
        ref=target["2.0"]["perspective"];xt=ref["turn"]["patch_a"];k2=c.gr_k(2.)
        probe={}
        for k in (-k2,0.,.35,k2):
            obs=c.observed(xt,k,"perspective")
            # For the turnaround trajectory the endpoint is integrably singular.
            t=c.turning_age(xt,k,"perspective") if k==k2 else c.age(xt,k,"perspective")
            probe[str(k)]=dict(at_cosmic_z=1/c.bg_a(t,"perspective")-1,state=obs)
        c0=Patch(foot,radiation=False)
        frozen=[]
        for mod in ("D0","product","perspective"):
            # Algebraic frozen benchmark at fixed I, on its own turning constraint.
            i=149.85*c.I0;x=149.85**(-1/3)
            kt=brentq(lambda kk:c.drive(x,kk,mod),.1,5.)
            frozen.append(dict(model=mod,at_fixed_I_and_turn=c.observed(x,kt,mod),
                               actual_cosmic_z=1/c.bg_a(c.turning_age(x,kt,mod),mod)-1))
        tables[foot]=dict(gr_target_turns=target,untuned_curvatures=fixed,z10_contrast_selected=selected,
                          nominal_z2_launch=c.snapshot(10,k2,"perspective"),
                          flat_and_curved_at_same_charge=probe,monotonic_mass_check=dict(points=129,
                          GR_redshift_domain=[0,100],minimum_adjacent_increment=min(np.diff(mz))),
                          model_cut_at_actual_turn_z=threshold["turn_z"],threshold=threshold,
                          frozen_149_85_rows=frozen,without_homogeneous_radiation_z2=
                          c0.history(c0.gr_k(2.),"perspective"),inputs=dict(I0=c.I0,Ib0=c.B0,rad0=c.rad,
                          Lambda=c.L,H0_Mpc=c.H,mu=c.mu,lambda_D=c.lam,X=X))
    c=Patch()
    checks={"65_digit_derivatives":derivative_check(c)}
    checks["acceleration_IVP"]={m:integration_check(c,c.gr_k(2.),m) for m in NAMES}
    ck=Patch(tol=2e-13)
    t=ck.history(ck.gr_k(2.),"perspective")
    checks["tighter_quadrature_dz"]=t["turn_z"]-tables["canonical"]["gr_target_turns"]["2.0"]["perspective"]["turn_z"]
    assert abs(checks["tighter_quadrature_dz"])<2.e-10
    eds=Patch(radiation=False);eds.L=0
    k=2.;x=eds.turning_x(k,"dust")
    tm=eds.turning_age(x,k,"dust");fa=eds.bg_a(tm,"dust")
    checks["EdS_dust_turn_contrast"]=(fa/x)**3
    assert abs(checks["EdS_dust_turn_contrast"]/(9*np.pi**2/16)-1)<1.e-12
    files=[Path(__file__),FIT,KR1]
    data=dict(footings=tables,checks=checks,sha256={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in files},
              software=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__))
    (HERE/"result.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":main()
