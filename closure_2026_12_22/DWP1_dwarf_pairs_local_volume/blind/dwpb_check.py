"""Known-answer checks of the blind program's integrator and pulls."""
import numpy as np, time, ctypes
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from dwpb_pull import *
L=lib(); D=links(); c=ctypes.c_double
print('a. age today %.4f Gyr, start %.4f Gyr'%(T0*TGYR,TS*TGYR))
# timing pair: total mass, point pull, Lambda, no mean matter
for M,vt in((4.731e12,0.),(5.815e12,82.4)):
    f=G*M/RT**2*SOFT/RT
    def end(x,eta): return run(L,[np.exp(x)],[eta],f,mean=0,tol=1e-9)[0][0]
    def solve(eta):
        x=brentq(lambda x:end(x,eta)[0]-770,np.log(40),np.log(150),xtol=1e-9); return end(x,eta)
    if vt==0: o=solve(0.)
    else: e=brentq(lambda e:solve(e)[2]-vt,0.01,0.9,xtol=1e-6); o=solve(e)
    print('b. timing pair M %.3e: r %.2f, v_r %.2f (LGF1 -109.3), v_t %.2f, largest distance %.1f'%(M,o[0],o[1],o[2],o[3]))
# the same pair run backward by scipy with its sideways motion kept constant (not grown): how long ago was it closest?
for M,vt in((4.731e12,0.01),(5.815e12,82.4)):
    h=770*vt; ev=lambda t,s:s[0]-1.; ev.terminal=True
    so=solve_ivp(lambda t,s:[s[1],h*h/s[0]**3-G*M/s[0]**2+OL*H0**2*s[0]],(0,-15/TGYR),[770,-109.3],method='DOP853',rtol=1e-10,atol=1e-8,events=[ev]); j=np.argmin(so.y[0])
    print('b2. backward from 770 kpc at -109.3 km/s, constant sideways %.1f: closest (%.1f kpc) %.2f Gyr ago (age 13.80)'%(vt,so.y[0][j],-so.t[j]*TGYR))
i=0; a=(D['b1'][i],D['b2'][i],D['L1'][i],D['L2'][i])
def sci(f,ri,eta,rm,tm):
    from scipy.interpolate import CubicSpline
    sp=CubicSpline(X0+DX*np.arange(NT),f); por=lambda r2: sp(0.5*np.log(r2+EPS2))
    hf=eta*rm*rm*np.sqrt(por(rm*rm)); Hs=H0*np.sqrt(OM*21**3+OL)
    def rhs(t,s,hd):
        r2=s[0]**2+s[1]**2; a3=OM/OL*np.sinh(1.5*np.sqrt(OL)*H0*t)**2; k=-por(r2)-0.5*OM*H0**2/a3+OL*H0**2; q=hd/r2
        return [s[2],s[3],k*s[0]-q*s[1],k*s[1]+q*s[0]]
    s=[ri,0,Hs*ri,hf*TS/tm/ri]
    s=solve_ivp(rhs,(TS,tm),s,args=(hf/tm,),method='DOP853',rtol=1e-10,atol=1e-10).y[:,-1]
    if tm<T0: s=solve_ivp(rhs,(tm,T0),s,args=(0.,),method='DOP853',rtol=1e-10,atol=1e-10).y[:,-1]
    r=np.hypot(s[0],s[1]); return r,(s[0]*s[2]+s[1]*s[3])/r,abs(s[0]*s[3]-s[1]*s[2])/r
for m in('L0','L1','B','H','N'):
    f=table(m,'canonical',*a)
    for ri,eta in((18.,0.3),(9.,0.6)):
        o=run(L,[ri],[eta],f)[0][0]; s=sci(f,ri,eta,o[3],o[4])
        print('c. %-2s ri %4.1f eta %.1f  C r %8.3f vr %8.3f vt %7.3f | scipy %8.3f %8.3f %7.3f | rm %.1f tm %.2f Gyr, last change %.1e'%(m,ri,eta,*o[:3],*s,o[3],o[4]*TGYR,o[5]))
for m in('L0','L1','B','H','N'):
    f=table(m,'alt',*a); g=lambda r: np.interp(0.5*np.log(r*r+EPS2),X0+DX*np.arange(NT),f)*r
    s0=np.array([80.,0,0,5.]); s=np.zeros(4); worst=0
    from scipy.interpolate import CubicSpline
    x=X0+DX*np.arange(NT); I=CubicSpline(x,f*np.exp(2*x)).antiderivative(); phi=lambda r: I(0.5*np.log(r*r+EPS2))
    E0=0.5*25+phi(80.)
    for t in np.linspace(1,13.8,20)/TGYR:
        L.plain(ptr(s0),c(t),NT,c(X0),c(DX),c(EPS2),ptr(f),c(1e-6),ptr(s)); E=0.5*(s[2]**2+s[3]**2)+phi(np.hypot(s[0],s[1])); K=phi(80.)-phi(1.)
        worst=max(worst,abs(E-E0)/K)
    print('d. energy, no expansion, %-2s: worst change %.1e of the depth of the well'%(m,worst))
print('e. L0 far speed of a light companion: %.4f of (G M a0)^(1/4)'%((pull('L0','alt',1e9,1e4,1,1,1e6)*1e6)**.5/(G*1e9*A0['alt'])**.25))
print('f. L1 far pull over G_eff Newton: %.4f, nu_e %.3f'%(pull('L1','alt',1e9,1e4,1,1,1e5)/(G*1e9/1e10),nu((GEXT/A0['alt'])**2/(1+GEXT/A0['alt']))))
for l in(4.4668e8*.6,1e7*.6): M=moster(l); q=nfw(M,np.array([1e4])); print('g. halo: stars %.2e -> M200 %.3e, R200 %.1f, c %.2f'%(l,M,q[1],q[2]))
print('h. pulls at 10,30,100,300,1000 kpc for link 1, as speed sqrt(g r), km/s'); r=np.array([10,30,100,300,1000.])
for ft in('canonical','alt'):
    for m in('L0','L1','B','H','N'): print('   %-9s %-2s'%(ft,m),np.round(np.sqrt(pull(m,ft,*a,r)*r),1))
t=time.time(); n=2000; o,ns=run(L,np.exp(np.random.rand(n)*4),np.random.rand(n),table('L0','alt',*a)); print('i. wall %.2f s for %d orbits, %.0f steps each'%(time.time()-t,n,ns/n))
o2,_=run(L,np.exp(np.random.RandomState(1).rand(n)*4),np.random.RandomState(2).rand(n),table('L0','alt',*a)); print('   iteration not settled to 1e-3 in %.3f of orbits'%np.mean(o2[:,5]>1e-3))
