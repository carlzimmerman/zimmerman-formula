"""EMG: a0 from the growth of structure. python3 emg.py ; MUTATE=1 python3 emg.py (must exit 1)."""
import os, sys, numpy as np
from scipy.integrate import quad, cumulative_trapezoid, trapezoid
from scipy.optimize import brentq
from scipy.special import erfc, gammainc, i0e, i1e, k0e, k1e
MUT = os.environ.get('MUTATE') == '1'
G=6.6743e-11; c=2.99792458e8; Mpc=3.0856776e22; kpc=Mpc/1e3; Ms=1.98841e30; kB=1.380649e-23; mp=1.67262e-27; Gyr=3.15576e16
A0={'canonical':9.3603e-11,'alt':1.1312e-10}
LCK={'canonical':(0.456,0.053),'alt':(0.377,0.044)}
checks=[]
def check(name,ok,txt=''):
    checks.append(bool(ok)); print(f"  CHECK {'ok  ' if ok else 'FAIL'} {name} {txt}")

class Cosmo:
    """physical densities in units of 1.878e-26 h^2: om, ob, ov (ov = vacuum). 'today' = when T = 2.7255 K unless a_end is changed"""
    def __init__(s,om=0.315*0.674**2,ob=0.0224,ov=0.685*0.674**2,As=2.1e-9,ns=0.965,C=650.,f=0.02):
        s.om,s.ob,s.ov,s.As,s.ns,s.C,s.f=om,ob,ov,As,ns,C,f
        s.h=np.sqrt(om+ov); s.H100=100e3/Mpc
        s.rm=3*s.H100**2*om/(8*np.pi*G); s.rv=3*s.H100**2*ov/(8*np.pi*G); s.fb=ob/om
        a=np.logspace(-4,4,6000); E=np.sqrt(om/a**3+ov)
        I=cumulative_trapezoid(1/(a*E)**3*a,np.log(a),initial=0)+ 0.4*a[0]**2.5/om**1.5
        s.a=a; s.D=2.5*om*E*I                      # -> a at early times (matter only)
        s.lnk=np.log(np.logspace(-5,3,3000)); k=np.exp(s.lnk); s.k=k   # 1/Mpc
        # Eisenstein & Hu 1998 no-wiggle, k in 1/Mpc
        th=2.7255/2.7; ombom=ob/om
        sh=44.5*np.log(9.83/om)/np.sqrt(1+10*ob**0.75)
        al=1-0.328*np.log(431*om)*ombom+0.38*np.log(22.3*om)*ombom**2
        gam=om*(al+(1-al)/(1+(0.43*k*sh)**4))      # Gamma*h
        q=k*th**2/gam
        L0=np.log(2*np.e+1.8*q); C0=14.2+731/(1+62.5*q); s.T=L0/(L0+C0*q**2)
        # Delta^2 at D=a normalisation: (2/5 k^2 c^2 /(Om H0^2))^2 As (k/0.05)^(ns-1) T^2 D^2
        s.d2=(0.4*k**2*c**2/(om*(s.H100**2)*Mpc**2))**2*As*(k/0.05)**(ns-1)*s.T**2
        s.rhoM=s.rm*Mpc**3/Ms
        s.lM=np.linspace(4,17,400); s.sg=np.array([s._sig((3*10**x/(4*np.pi*s.rhoM))**(1/3)) for x in s.lM])
    def _sig(s,R):
        x=s.k*R; W=np.where(x<1e-2,1-x**2/10,3*(np.sin(x)-x*np.cos(x))/x**3); return np.sqrt(trapezoid(s.d2*W**2,s.lnk))
    def sig(s,M): return np.interp(np.log10(M),s.lM,s.sg)          # times D(a)
    def Da(s,a): return np.exp(np.interp(np.log(a),np.log(s.a),np.log(s.D)))
    def rhoc(s,a): return s.rm/a**3+s.rv
    def conc(s,M,a0=1.0,prof='einasto'):
        """solve Ludlow+16 eqs 6,7 for c200 at scale factor a0"""
        al=0.18
        mu=(lambda x:np.log(1+x)-x/(1+x)) if prof=='nfw' else (lambda x:gammainc(3/al,2/al*x**al))
        den=np.sqrt(2*(s.sig(s.f*M)**2-s.sig(M)**2))
        def F(lc):
            cc=np.exp(lc); fr=mu(1.0)/mu(cc); r2=200*cc**3*fr*s.rhoc(a0)
            t=r2/s.C-s.rv
            if t<=0: return 1.0
            af=(s.rm/t)**(1/3)
            if af>=a0: return fr-1.0
            return fr-erfc((1.686/s.Da(af)-1.686/s.Da(a0))/den)
        g=np.linspace(np.log(1.05),np.log(80),300); v=np.array([F(x) for x in g])
        i=np.where((v[:-1]<0)&(v[1:]>=0))[0]
        if len(i)==0: return np.nan
        return np.exp(brentq(F,g[i[0]],g[i[0]+1]))
    def halo(s,M,cc,a0=1.0):
        r2=(3*M*Ms/(4*np.pi*200*s.rhoc(a0)))**(1/3); rs=r2/cc; m=np.log(1+cc)-cc/(1+cc); ps=M*Ms/(4*np.pi*rs**3*m)
        return r2,rs,ps
    def age(s,a0=1.0):
        f=lambda x:1/np.sqrt(s.om/x**3+s.ov)/x; return quad(f,1e-6,a0)[0]/s.H100
mN=lambda x:np.log(1+x)-x/(1+x)
def gN(r,rs,ps): return 4*np.pi*G*ps*rs**3*mN(r/rs)/r**2
def gD(r,M,Rd):
    y=np.maximum(r/(2*Rd),1e-6); return G*M*Ms/(Rd**2)*y*(i0e(y)*k0e(y)-i1e(y)*k1e(y))   # Freeman: v^2/r with v^2=2GM/Rd y^2[...]
def lam_cool(T):
    """erg cm^3/s per n_H^2, H+He collisional equilibrium, rates of Katz, Weinberg & Hernquist 1996"""
    T=float(T); T5=T/1e5;T3=T/1e3;T6=T/1e6; q=1/(1+np.sqrt(T5)); y=0.24/(4*0.76)
    aH=8.4e-11/np.sqrt(T)*T3**-0.2/(1+T6**0.7); aHe=1.5e-10*T**-0.6353
    ad=1.9e-3*T**-1.5*np.exp(-470000/T)*(1+0.3*np.exp(-94000/T)); aHep=3.36e-10/np.sqrt(T)*T3**-0.2/(1+T6**0.7)
    gH=5.85e-11*np.sqrt(T)*np.exp(-157809.1/T)*q; gHe=2.38e-11*np.sqrt(T)*np.exp(-285335.4/T)*q; gHep=5.68e-12*np.sqrt(T)*np.exp(-631515/T)*q
    H0=aH/(aH+gH); Hp=1-H0; Hep=y/(1+(aHe+ad)/gHe+gHep/aHep); He0=Hep*(aHe+ad)/gHe; Hepp=Hep*gHep/aHep; ne=Hp+Hep+2*Hepp
    L=7.5e-19*np.exp(-118348/T)*q*ne*H0+5.54e-17*T**-0.397*np.exp(-473638/T)*q*ne*Hep
    L+=1.27e-21*np.sqrt(T)*np.exp(-157809.1/T)*q*ne*H0+9.38e-22*np.sqrt(T)*np.exp(-285335.4/T)*q*ne*He0+4.95e-22*np.sqrt(T)*np.exp(-631515/T)*q*ne*Hep
    L+=8.7e-27*np.sqrt(T)*T3**-0.2/(1+T6**0.7)*ne*Hp+1.55e-26*T**0.3647*ne*Hep+3.48e-26*np.sqrt(T)*T3**-0.2/(1+T6**0.7)*ne*Hepp+1.24e-13*T**-1.5*np.exp(-470000/T)*(1+0.3*np.exp(-94000/T))*ne*Hep
    L+=1.42e-27*(1.1+0.34*np.exp(-(5.5-np.log10(T))**2/3))*np.sqrt(T)*ne*(Hp+Hep+4*Hepp)
    return L,ne
def fcool(co,M,cc,a0=1.0):
    """share of the halo's gas with cooling time below the age"""
    r2,rs,ps=co.halo(M,cc,a0); V2=G*M*Ms/r2; T=0.59*mp*V2/(2*kB); L,ne=lam_cool(T); t=co.age(a0)
    ntot=1+0.0789+ne
    nH_min=1.5*ntot*kB*T*1e7/(L*t)*1e6           # per m^3: (3/2 n kT)/(nH^2 L)=t
    rho=nH_min*mp/0.76
    X=lambda x:co.fb*ps/(x*(1+x)**2)-rho
    if X(cc)>0: return 1.0,T
    x=brentq(X,1e-6,cc); return mN(x)/mN(cc),T
def readings(co,M,a0=1.0,cc=None,eps=None,lam=0.05,contr=0.0,Rd=None):
    cc=co.conc(M,a0) if cc is None else cc
    r2,rs,ps=co.halo(M,cc,a0)
    if eps is None: eps=fcool(co,M,cc,a0)[0]
    Mb=eps*co.fb*M; Rd=lam*r2/np.sqrt(2) if Rd is None else Rd
    left=1-eps*co.fb
    r=np.logspace(-2.5,1.6,1500)*Rd; gh=left*gN(r,rs,ps); gb=gD(r,Mb,Rd)
    if contr:                                     # adiabatic contraction, power contr (1 = Blumenthal)
        Mi=lambda x:4*np.pi*ps*rs**3*mN(x/rs); Mbf=gb*r**2/G; ri=r.copy()
        for _ in range(200):
            X=ri*0+1; new=r*((left*Mi(ri)+Mbf)/Mi(ri))**contr; ri=0.5*ri+0.5*new
        gh=G*left*Mi(ri)/r**2
    q=np.log(gh/gb); w=np.where((q[:-1]<0)&(q[1:]>=0))[0]
    E=np.nan; req=np.nan
    if len(w): j=w[-1]; u=-q[j]/(q[j+1]-q[j]); req=r[j]*(r[j+1]/r[j])**u; E=2*np.exp(np.interp(np.log(req),np.log(r),np.log(gh)))
    g5=np.exp(np.interp(np.log(5*Rd),np.log(r),np.log(gh+gb))); F=(g5*5*Rd)**2/(G*Mb*Ms)
    return dict(c=cc,eps=eps,E=E,F=F,C=left*2*np.pi*G*ps*rs,req=req,Rd=Rd,Mb=Mb,rs=rs,ps=ps,r2=r2)
MS=10**np.array([11,11.5,12,12.5,13])
def summ(co,key,**k):
    v=np.array([readings(co,M,**k)[key] for M in MS]); g=np.isfinite(v); s=np.polyfit(np.log10(MS[g]),np.log10(v[g]),1)[0] if g.sum()>1 else np.nan
    return 10**np.mean(np.log10(v[g])),s,v,g.sum()
def kap(a): return a/A0['canonical']/2,a/A0['alt']/2
if __name__=='__main__':
    ref=Cosmo()
    print('1. CONTROLS')
    s8=ref._sig(8/ref.h)*ref.Da(1.0); check('sigma8 near 0.826 (CAMB, same inputs, no neutrino mass)',abs(s8-0.826)<0.015,f'{s8:.4f}')
    check('growth D(a)=a early',abs(ref.Da(1e-3)/1e-3-1)<2e-3,f'{ref.Da(1e-3)/1e-3:.4f}; today {ref.Da(1.0):.4f}')
    a0b=0.5*c*np.sqrt(G*ref.rv); check('a0 of canonical at 1/2',abs(a0b/A0['canonical']-1)<5e-3,f'{a0b:.4e}')
    a0x=0.5*c*np.sqrt(G*(ref.rv+ref.rm)); check('a0 of alt at 1/2',abs(a0x/A0['alt']-1)<5e-3,f'{a0x:.4e}')
    try:
        from colossus.cosmology import cosmology; from colossus.halo import concentration
        cosmology.setCosmology('x',dict(flat=True,H0=67.4,Om0=0.315,Ob0=0.0224/0.674**2,sigma8=s8,ns=0.965,relspecies=False))
        for M in MS[::2]:
            a=ref.conc(M); b=float(concentration.concentration(M*ref.h,'200c',0.0,model='ludlow16')); d=float(concentration.concentration(M*ref.h,'200c',0.0,model='dutton14')); dj=float(concentration.concentration(M*ref.h,'200c',0.0,model='diemer19'))
            check(f'c at {M:.0e}',abs(a/b-1)<0.05,f'mine {a:.2f}, published code Ludlow16 {b:.2f}, Dutton14 {d:.2f}, Diemer19 {dj:.2f}')
        for mod in ('dutton14','diemer19'):   # second route to reading C: published concentrations
            q=[2*np.pi*G*np.prod(ref.halo(M,float(concentration.concentration(M*ref.h,'200c',0.0,model=mod)))[1:])*(1-readings(ref,M)['eps']*ref.fb) for M in MS]; m=10**np.mean(np.log10(q)); print(f'  second method, reading C with published {mod}: a0 {m:.3e} kappa {kap(m)[0]:.3f} / {kap(m)[1]:.3f} slope {np.polyfit(np.log10(MS),np.log10(q),1)[0]:+.3f}')
    except ImportError: print('  colossus not here')
    for T in (2e4,1e5,1e6,1e7): print(f'  cooling T={T:.0e}: log L = {np.log10(lam_cool(T)[0]):.2f}')
    y=3e20; Mt=5e10; r=np.array([2.2*3e19*1.0]); v=np.sqrt(gD(r,Mt,3e19)*r)[0]; vf=0.6216*np.sqrt(G*Mt*Ms/3e19); check('disc peak speed (Freeman 0.622)',abs(v/vf-1)<2e-3,f'{v/vf:.4f}')
    print('\n2. FIRST VERSION: ripples + cooling, no measured galaxy')
    print('  logM  sigma  c    T      share  Mb        Rd  r_eq kpc |  E        F        C')
    for M in MS:
        R=readings(ref,M); T=fcool(ref,M,R['c'])[1]
        print(f"  {np.log10(M):.1f} {ref.sig(M)*ref.Da(1):.2f} {R['c']:.2f} {T:.1e} {R['eps']:.3f} {R['Mb']:.2e} {R['Rd']/kpc:.1f} {R['req']/kpc:6.1f} | {R['E']:.2e} {R['F']:.2e} {R['C']:.2e}")
    for key in 'EFC':
        m,s,v,n=summ(ref,key); k=kap(m); z=[(k[i]-LCK[f][0])/LCK[f][1] for i,f in enumerate(LCK)]
        print(f"  {key}: a0 {m:.3e}  kappa {k[0]:.3f} / {k[1]:.3f}  errors from LCK3 {z[0]:+.1f} / {z[1]:+.1f}  slope {s:+.3f}  range {v[np.isfinite(v)].min():.2e}..{np.nanmax(v):.2e} ({n} of 5)")
    if MUT:   # control: put the ripples ten times stronger; sigma8 and the match must be lost
        bad=Cosmo(As=2.1e-8); s=bad._sig(8/bad.h)*bad.Da(1.0); check('MUTATE sigma8',abs(s-0.826)<0.015,f'{s:.3f}')
        k=kap(summ(bad,'C')[0])[0]; check('MUTATE ceiling in window',0.35<k<0.562,f'{k:.3f}')
    print('\nchecks',sum(checks),'of',len(checks)); sys.exit(0 if all(checks) else 1)
