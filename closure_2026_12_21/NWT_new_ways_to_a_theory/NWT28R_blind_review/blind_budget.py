#!/usr/bin/env python3
"""NWT28R blind step 1: M_200/M_b by rank matching, own code. Every literature number here is from memory: PROVISIONAL.
Lumps: Eisenstein-Hu smooth power spectrum, Tinker 2008 at 200 critical (Sheth-Tormen as variant), z 0.1, sub-lumps by accreted mass (Jiang-van den Bosch
first order). Galaxies: Baldry 2012 stellar mass function, blue part given cold gas. Scatter 0.2 dex in M_b at fixed lump. Quoted: mean lg M_200 at fixed M_b."""
import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
import numpy as np, json, warnings; warnings.filterwarnings("ignore")
h=.674; Om=.315; Ob=.049; ns=.965; fc=(Om-Ob)/Om; rho_m=2.775e11*h*h*Om
def growth(z):
    a=np.linspace(1e-4,1/(1+z),4000); E=np.sqrt(Om/a**3+1-Om); return E[-1]*np.trapz(1/(a*E)**3,a)
def T(k):                                            # Eisenstein-Hu 1998 no-wiggle, k in 1/Mpc
    om=Om*h*h; ob=Ob*h*h; th=2.7255/2.7; s=44.5*np.log(9.83/om)/np.sqrt(1+10*ob**.75)
    al=1-.328*np.log(431*om)*Ob/Om+.38*np.log(22.3*om)*(Ob/Om)**2; G=Om*h*(al+(1-al)/(1+(.43*k*s)**4)); q=k/h*th**2/G
    L=np.log(2*np.e+1.8*q); return L/(L+(14.2+731/(1+62.5*q))*q*q)
k=np.geomspace(1e-5,1e3,6000); P0=k**ns*T(k)**2
def sig(R,P):
    x=k*R; W=3*(np.sin(x)-x*np.cos(x))/x**3; return np.sqrt(np.trapz(P*W*W*k**3/(2*np.pi**2),np.log(k)))
LM=np.arange(9.,15.8,.02); M=10**LM
def hmf(z=.1,s8=.811,kind="T"):                       # dn / dlg M, per Mpc^3
    P=P0*(s8/sig(8/h,P0))**2*(growth(z)/growth(0))**2; s=np.array([sig((3*m/(4*np.pi*rho_m))**(1/3),P) for m in M]); d=-np.gradient(np.log(s),np.log(M))
    if kind=="T":
        Omz=Om*(1+z)**3/(Om*(1+z)**3+1-Om); lD=np.log10(200/Omz); D=np.log10([200,300,400,600,800,1200,1600.])
        A=np.interp(lD,D,[.186,.2,.212,.218,.248,.255,.26])*(1+z)**-.14; a=np.interp(lD,D,[1.47,1.52,1.56,1.61,1.87,2.13,2.3])*(1+z)**-.06
        al=10**(-(.75/np.log10(10**lD/75))**1.2); b=np.interp(lD,D,[2.57,2.25,2.05,1.87,1.59,1.51,1.46])*(1+z)**-al; c=np.interp(lD,D,[1.19,1.27,1.34,1.45,1.58,1.8,1.97])
        f=A*((s/b)**-a+1)*np.exp(-c/s**2)
    else:
        nu=.707*(1.686/s)**2; f=.3222*np.sqrt(2*nu/np.pi)*(1+nu**-.3)*np.exp(-nu/2)
    return f*rho_m/M*d*np.log(10)
FS=.5   # half of the accreted sub-lumps still carry a galaxy: gives the observed satellite share, 0.25 to 0.3
def subs(n):                                         # accreted sub-lumps
    lp=LM[None,:]-LM[:,None]; p=10**np.minimum(lp,0); d=np.where(lp<=0,.22*p**-.91*np.exp(-6*p**3),0)*np.log(10); return np.trapz(n[:,None]*d,LM,axis=0)*FS
LS=np.arange(7.,12.8,.02)
def bmf(amp=1.,shift=0.,gas=1.):                       # baryonic mass function on LM_b grid
    x=10**(LS-10.66); phi=np.log(10)*np.exp(-x)*(3.96e-3*x**.65+.79e-3*x**-.47)*amp; red=1/(1+np.exp(-(LS-10.4)/.3))
    out=np.zeros(len(LB))
    for w,g in ((red,0.),(1-red,gas)):
        lb=np.log10(10**(LS+shift)*(1)+g*10**(LS)*10**(-.48*LS+4.39)); out+=np.interp(LB,lb,phi*w/np.gradient(lb,LS),left=0,right=0)
    return out
LB=np.arange(8.,12.6,.02)
def deconv(p,s,n=60):
    if s==0: return p
    K=np.exp(-.5*((LB[:,None]-LB[None,:])/s)**2); K/=K.sum(0); f=p.copy()
    for _ in range(n): f=f*(K.T@(p/np.maximum(K@f,1e-30)))
    return f
def match(nh,p,s=.2):
    f=deconv(p,s); cb=np.cumsum((f*.02)[::-1])[::-1]; ch=np.cumsum((nh*.02)[::-1])[::-1]
    lb=np.interp(np.log(ch),np.log(np.maximum(cb,1e-30))[::-1],LB[::-1])   # median lg M_b of a lump
    out=[]
    for l in GRID:
        w=nh*(np.exp(-.5*((lb-l)/max(s,1e-3))**2) if s else np.exp(-.5*((lb-l)/.01)**2)); out.append(np.sum(w*LM)/np.sum(w))
    return np.array(out)-GRID
GRID=np.arange(9.5,11.51,.25)
def go():
    H=hmf(); base=match(H+subs(H),bmf()); cen=match(H+subs(H),bmf()); V={}
    H8=hmf(s8=.79); HS=hmf(kind="S")
    V["no sub-lumps, not in err"]=match(H,bmf()); V["all accreted sub-lumps"]=match(H+2*subs(H),bmf()); V["Sheth-Tormen"]=match(HS+subs(HS),bmf()); V["sigma8 0.79"]=match(H8+subs(H8),bmf())
    V["counts x1.25"]=match(H+subs(H),bmf(1.25)); V["stellar mass +0.15 dex"]=match(H+subs(H),bmf(shift=.15)); V["gas x1.5"]=match(H+subs(H),bmf(gas=1.5)); V["scatter 0.3"]=match(H+subs(H),bmf(),.3); V["scatter 0.1"]=match(H+subs(H),bmf(),.1); V["z 0.3"]=match(hmf(.3)+subs(hmf(.3)),bmf())
    print("lg M_b          "+" ".join(f"{g:6.2f}" for g in GRID)); print("M200/M_b total  "+" ".join(f"{10**b:6.1f}" for b in base)); print("cold part /M_b  "+" ".join(f"{fc*10**b:6.1f}" for b in base))
    for n,v in V.items(): print(f"  {n:24s}"+" ".join(f"{x:+6.2f}" for x in v-base)+"  dex")
    e=np.sqrt(sum((V[n]-base)**2 for n in ("all accreted sub-lumps","Sheth-Tormen","sigma8 0.79","counts x1.25","stellar mass +0.15 dex","gas x1.5","scatter 0.3")))
    lo=base-2*e; lin=base-2*sum(np.abs(V[n]-base) for n in ("all accreted sub-lumps","Sheth-Tormen","sigma8 0.79","counts x1.25","stellar mass +0.15 dex","gas x1.5","scatter 0.3"))
    print("one sigma, quadrature (dex) "+" ".join(f"{x:.2f}" for x in e)); print("low, 2 sigma quadrature "+" ".join(f"{10**x:6.1f}" for x in lo)); print("low, 2 sigma all stacked "+" ".join(f"{10**x:6.1f}" for x in lin))
    json.dump(dict(grid=GRID.tolist(),lg_ratio=base.tolist(),err=e.tolist(),fc=fc),open("blind_budget.json","w"))
if __name__=="__main__": go()
