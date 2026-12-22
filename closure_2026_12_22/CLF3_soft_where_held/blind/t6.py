from core import *
from t1b import fam
from scipy.integrate import quad
import warnings;warnings.filterwarnings('ignore')
th,mu,ft=.8,.01,'can';k=Key(th);a0=A0[ft]
def Hu(u,S,k=k):return Jp(u)+k.all(u,S)[0]
def uinv(q,S,k=k):return brentq(lambda u:Hu(u,S,k)-q,0,q+sqrt(q)*2+1,xtol=1e-15) if q>0 else 0.
def etaS(u,S,k=k):return k.all(u,S)[3]
print('--- (a) spherical exponential galaxies, scale h; clock held throughout; V vs law')
for name,M,hs in(('dwarf LSB',3e8,1.0),('dwarf LSB',1e9,1.4),('LSB',1e10,3.2),('HSB',5e10,2.2)):
    H=halo(th,mu,M,ft);R,x0,SR=H['R'],H['x0'],H['SR']
    m=lambda r:1-exp(-r/hs)*(1+r/hs+(r/hs)**2/2)
    def shoot(S0,dense=False):
        def f(r,y):
            u=uinv((x0*m(r)+max(y[1],0))/r**2,y[0]);return[-mu*u,mu*r*r*etaS(u,y[0])]
        return solve_ivp(f,[1e-3*hs,R*.98],[S0,0.],rtol=1e-6,atol=1e-10,dense_output=dense)
    tgt=SR+mu*quad(lambda r:ulaw(x0*m(r)/r**2),.98*R,R)[0]
    S0=brentq(lambda s:shoot(s).y[0,-1]-tgt,tgt,tgt*20,xtol=1e-7);s=shoot(S0,True)
    print(name,'M %.0e h %.1f R %.1f S0 %.4f u1(S0) %.3f'%(M,hs,R,S0,k.u1(S0)),'peak law u %.3f'%max(ulaw(x0*m(r)/r**2) for r in np.geomspace(.01*hs,R,200)))
    rows=[];bad=[]
    for r in np.geomspace(.02*hs,R*.97,200):
        S,Y=s.sol(r);xN=x0*m(r)/r**2;u=uinv((x0*m(r)+max(Y,0))/r**2,S)
        if u<k.u1(S):bad.append(r)
    print('   law broken for r between %.2f and %.2f kpc'%(min(bad),max(bad)) if bad else '  never')
    for q in(.25,.5,1,2,3,4,6):
        r=q*hs;S,Y=s.sol(r);xN=x0*m(r)/r**2;u=uinv((x0*m(r)+max(Y,0))/r**2,S);ul=ulaw(xN)
        rho=lambda r:0
        # charge density sign: d/dr[r^2(u-Hu)]/r^2 - mu etaS
        def FF(r):
            S,Y=s.sol(r);u=uinv((x0*m(r)+max(Y,0))/r**2,S);return r*r*(u-Hu(u,S))
        rt=(FF(r*1.01)-FF(r*.99))/(.02*r)/r**2-mu*etaS(u,S)
        print('   r %.2f u %.3f law %.3f V/Vlaw %.3f V[km/s] %.1f  law %.1f charge %+.2e'%(r,u,ul,sqrt(u/ul),sqrt(u*a0*r*kpc)/1e3,sqrt(ul*a0*r*kpc)/1e3,rt))
print('--- (d) overfull halos: held charge beyond Rmax (u<u1), M=1e10')
def over(lnA,R2,tol=1e-9):
    s=outer(k,mu,lnA);
    if R2<=s.t[-1]:return None
    S,u=np.exp(s.sol(R2))
    # held inward: Y=r^2 Hu, dY/dr=mu r^2 etaS
    def f(r,y):
        u=uinv(y[1]/r**2,y[0]);return[-mu*u,mu*r*r*etaS(u,y[0])]
    def ev(r,y):return uinv(y[1]/r**2,y[0])-k.u1(y[0])*(1-1e-9)
    ev.terminal=True
    z=solve_ivp(f,[R2,R2/50],[S,R2**2*Hu(u,S)],rtol=1e-8,atol=1e-12,events=ev,dense_output=True)
    # charge density at the edge and minimum
    def FF(r):
        S,Y=z.sol(r);return r*r*uinv(Y/r**2,S)-Y
    mn=min((FF(r*1.0001)-FF(r*.9999))/(2e-4*r)/r**2 for r in np.linspace(z.t[-1]*1.001,R2*.999,40)) # total charge source = d(r^2 u - Y)/dr + ... see report
    return z.t[-1],z.y[1,-1],mn,u,S,R2**2*u
H=halo(th,mu,1e10,ft)
for fR in(1.02,1.1,1.3,1.6,2,3):
    R2=fR*H['R']
    try:
        g=lambda a:log(over(a,R2)[1]/H['x0'])
        a=brentq(g,H['lnA']-.3 if fR>1.3 else H['lnA']-.01,H['lnA']+3,xtol=1e-6);q=over(a,R2);print('R2/R %.2f law kept to %.1f kpc, u,S at edge %.4f %.4f, Mtot/Mb %.2f, min charge density %.2e, dlnA %.3f'%(fR,q[0],q[3],q[4],q[5]/H['x0'],q[2],a-H['lnA']))
    except Exception as e:print(fR,'fail',repr(e))
print('--- (c) small galaxy at depth S of a host')
hosts={}
for M in(1e11,):
    h=halo(th,mu,M,ft)
    for q in(1.05,1.3,2,3):
        S,u=np.exp(h['sol'].sol(q*h['R']));w=k.u1(S)
        for m in(1e8,1e9):
            iso=halo(th,mu,m,ft);xm=G*m*Ms/a0/kpc**2
            r=sqrt(xm/Jp(w));print('host %.0e at %.2fR=%.0fkpc S %.4f host pull %.3f u1 %.3f; sat %.0e law radius %.2f kpc vs isolated %.1f; Vflat radius lost beyond V=%.1f km/s'%(M,q,q*h['R'],S,u,w,m,r,iso['R'],(G*m*Ms*a0)**.25/1e3))
for nm,sig in(('group 300 km/s',3e5),('cluster 1000 km/s',1e6)):
    S=mu/kpc*3*sig**2/a0;w=k.u1(S);print(nm,'|Xi|=3 sigma^2, S %.2f u1 %.2f; 1e10 galaxy law radius %.2f kpc, 1e9 %.2f'%(S,w,sqrt(G*1e10*Ms/a0/kpc**2/Jp(w)),sqrt(G*1e9*Ms/a0/kpc**2/Jp(w))))
print('--- strict largest R for stiff/massive cases')
for mm,M in((.01,1e12),(.01,1e13),(.01,1e14),(.04,1e10),(.1,1e10),(1.,1e10)):
    x0=G*M*Ms/a0/kpc**2
    try:
        base=dict(k=k,mu=mm,x0=x0)
        best=None
        for a in np.linspace(-6,9,46):
            try:q=fam(base,a)
            except Exception:continue
            if q is None:continue
            if q[4]>=1:best=(a,q)
        a,q=best;print(mm,'%.0e'%M,'R>=%.4g uR %.3g SR %.3g (grid step .33 in lnA) r_M=%.3g'%(q[0],q[2],q[3],sqrt(x0)),flush=True)
    except Exception as e:print(mm,M,'fail',repr(e))
for D in(10,20,40):
    x=G*1e10*Ms/a0/kpc**2/D**2;u=ulaw(x);print('null point, two 1e10 each at d=%d kpc: u0 %.3f, z/d axis %.3f, perp %.3f'%(D,u,Jp(.13)/4/x,Jp(.13)/2/x))
