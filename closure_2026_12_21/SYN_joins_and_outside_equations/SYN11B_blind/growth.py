"""T4: growth, two fluids; web field derived here."""
import sys; import numpy as np
from scipy.integrate import solve_ivp, quad
from common11b import *
MUT='MUTATE' in sys.argv
# linear matter power (BBKS with Sugiyama shape), sigma8 0.811, ns 0.965
Gam=OM*h*np.exp(-OB*(1+np.sqrt(2*h)/OM))
def T(k):  # k in 1/Mpc
    q=k/h/Gam; return np.log(1+2.34*q)/(2.34*q)*(1+3.89*q+(16.1*q)**2+(5.46*q)**3+(6.71*q)**4)**-.25
def P(k): return k**0.965*T(k)**2
lk=np.linspace(np.log(1e-5),np.log(1e2),6001); k_=np.exp(lk)
W8=lambda y:3*(np.sin(y)-y*np.cos(y))/y**3
nrm=0.811**2/np.trapz(k_**3*P(k_)/(2*np.pi**2)*W8(k_*8/h)**2,lk)
disp=np.sqrt(nrm*np.trapz(k_*P(k_)/(2*np.pi**2),lk)) # 3D rms displacement today, Mpc comoving
E=lambda a:np.sqrt(OM/a**3+OL)
def D(a): return E(a)*quad(lambda x:1/(x*E(x))**3,0,a)[0]
D1=D(1.); aa=np.geomspace(5e-4,1,400); Dt=np.array([D(a) for a in aa])/D1
Df=lambda a:np.interp(np.log(a),np.log(aa),Dt)
def gweb(a): return 1.5*OM*H0**2/a**2*Df(a)*disp*MPC   # rms Newtonian pull of all matter
u=np.linspace(1e-3,5,2000); mw=np.sqrt(54/np.pi)*u**2*np.exp(-1.5*u**2); mw/=np.trapz(mw,u)
def Wm(x,a0,maxw=False):
    f=lambda x:dextra(x,a0)/3+2*extra(x,a0)/x/3
    return np.trapz(mw*f(u*x),u) if maxw else f(x)
def grow(k,a0,xi,n,mode='b',law=True,maxw=False,fac=1.,a_i=1e-3):
    """mode b: law reads and moves baryons; mode all: law reads and moves all"""
    lW=np.log(aa); share=FB if mode=='b' else 1.
    Wt=np.array([Wm(share*fac*gweb(a),a0,maxw) for a in aa]) if law else 0*aa
    def rhs(N,y):
        a=np.exp(N); Om=OM/a**3/E(a)**2; db,vb,dc,vc=y; fr=2-1.5*Om
        B=0.
        if law:
            W=np.interp(N,lW,Wt); kp2=(k/a)**2; B=kp2/(kp2/W+4.5*xi*(H0*MPC/C)**2*E(a)**n)
        dm=FB*db+(1-FB)*dc
        if mode=='b': sb,sc=dm+B*FB*db,dm
        else: sb=sc=(1+B)*dm
        return [vb,1.5*Om*sb-fr*vb,vc,1.5*Om*sc-fr*vc]
    N=np.log([a_i,1/4.,1/3.,1.])
    s=solve_ivp(rhs,(N[0],0),[0,0,1,1],t_eval=N[1:],rtol=1e-8,atol=1e-10)
    return s.y[0],FB*s.y[0]+(1-FB)*s.y[2]    # baryons, total at z=3,2,0
def selfc(a0,ai=1e-3):
    """law on all mass, range off; the web field carries the growth the law itself has added (DEPARTURES D1)"""
    def rhs(N,y):
        a=np.exp(N); Om=OM/a**3/E(a)**2; fr=2-1.5*Om; d,v,d0,v0=y
        return [v,1.5*Om*(1+Wm(d/d0*gweb(a),a0))*d-fr*v,v0,1.5*Om*d0-fr*v0]
    s=solve_ivp(rhs,(np.log(ai),0),[1,1,1,1],t_eval=np.log([.25,1/3,1]),rtol=1e-8); return (s.y[0]/s.y[2])[1]
if __name__=='__main__':
    print(f"rms displacement today {disp:.2f} Mpc (3D); web pull/a0 canonical today {gweb(1)/A0['canonical']:.2e}, z=2 {gweb(1/3)/A0['canonical']:.2e}")
    b0,m0=grow(.05,1e-10,0,2,law=False)
    ok=True; known={'canonical':4.76,'alt':5.40}; words={}
    for f,a0 in A0.items():
        for mx in (False,True):
            b,m=grow(.05,a0,0,8,mode='all',maxw=mx); r=m[1]/m0[1]
            print(f"known answer {f}: law on all mass, range off, z=2: {r:.2f} (want {known[f]}) {'Maxwell' if mx else 'rms field'}")
        r=selfc(a0); print(f"known answer {f}: same, web field self-consistent: {r:.2f} (want {known[f]})"); ok&=abs(r/known[f]-1)<.15
        b,m=grow(3,a0,1e16,8); e=max(abs(b/b0-1).max(),abs(m/m0-1).max()); print(f"  xi=1e16: largest change {e:.1e}"); ok&=e<1e-3
        for k in (.05,): 
            b,m=grow(k,a0,0,8); print(f"  baryon law, range off: total z=2 {m[1]/m0[1]:.3f} today {m[2]/m0[2]:.3f}; gas z=3 {b[0]/b0[0]:.2f}")
    for f,a0 in A0.items():
        best=[]
        for n in (6,8,10):
            for lab,kw in (('main',{}),('Maxwell',{'maxw':True}),('field/3',{'fac':1/3}),('field x3',{'fac':3.}),('all mass',{'mode':'all'})):
                if lab=='main' and MUT: kw={'mode':'all'}
                r=[]
                for k in (.05,.2):
                    b,m=grow(k,a0,XI[f][n],n,**kw); r+= [100*(m[1]/m0[1]-1),100*(m[2]/m0[2]-1)]
                b,m=grow(3,a0,XI[f][n],n,**kw); g=100*(b[0]/b0[0]-1)
                p=max(r)<2 and g<5
                if lab=='main': best.append((n,p))
                print(f"{f:9s} n={n:2d} {lab:9s} total %: k.05 z2 {r[0]:.3f} z0 {r[1]:.3f} | k.2 z2 {r[2]:.3f} z0 {r[3]:.3f} | gas k3 z3 {g:.3f}  {'PASS' if p else 'FAIL'}")
        words[f]='PASS at n='+','.join(str(n) for n,p in best if p) if any(p for _,p in best) else 'FAIL'
    print('KNOWN ANSWERS','MET' if ok else 'NOT MET'); print('T4 WORD',words)
    sys.exit(1 if (MUT and 'FAIL' in words.values()) or not ok else 0)
