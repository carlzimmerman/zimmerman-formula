"""Reader 2's own check of R1..R6, R5's miss, R7, C1. Metric from the words of the row; Christoffels by complex step /
central differences on the explicit metric (no closed forms from the Lean files)."""
import numpy as np
from scipy.integrate import solve_ivp
rng=np.random.default_rng(271227)
def met(q,M):   # PG, falling frame: ds2=-dT2+sum(dx+v n dT)^2
    x=q[1:]; r=np.sqrt(x@x); N=np.sqrt(2*M/r)*x/r
    g=np.zeros((4,4),dtype=q.dtype); g[1:,1:]=np.eye(3); g[0,1:]=N; g[1:,0]=N; g[0,0]=-1+N@N; return g
def dmet(q,M):  # complex step: exact to rounding
    d=np.zeros((4,4,4))
    for c in range(1,4):
        z=q.astype(complex); z[c]+=1e-30j; d[c]=met(z,M).imag/1e-30
    return d
def rhs(s,y,M):
    q,k=y[:4],y[4:]; g=met(q,M); d=dmet(q,M)     # d[c,a,b]=d_c g_ab
    low=np.einsum('bac,b,c->a',d,k,k)-0.5*np.einsum('abc,b,c->a',d,k,k)
    return np.concatenate([k,-np.linalg.solve(g,low)])
def cons(y,M):
    q,k=y[:4],y[4:]; p=met(q,M)@k; return -p[0],np.linalg.norm(np.cross(q[1:],p[1:])),k@p
def R(y): return np.linalg.norm(y[1:4])
def rdot(y): return y[1:4]@y[5:8]/R(y)
def follow(y0,M,span,rmin=2e-2):
    ev=lambda s,y,M:R(y)-rmin*M; ev.terminal=True
    return solve_ivp(rhs,(0,span),y0,args=(M,),method='DOP853',rtol=1e-11,atol=1e-13,events=ev)
def unit(): v=rng.normal(size=3); return v/np.linalg.norm(v)
def aim(M,r,rd_sign,mu=None):
    """random null future tangent at radius r: frame direction random; keep if dr/ds has the wanted sign"""
    while 1:
        n=unit(); x=r*n; e=unit()
        if mu is not None: t=np.cross(n,unit()); t/=np.linalg.norm(t); e=mu*n+np.sqrt(1-mu*mu)*t
        k0=np.exp(rng.uniform(-3,3)); k=k0*(e-np.sqrt(2*M/r)*n)
        if rd_sign==0 or np.sign(k@n)==rd_sign: return np.concatenate([[rng.normal()*5],x,[k0],k])
bc=3*np.sqrt(3)
def mu_for_b(b,M,r):  # ingoing frame cosine with impact b: r sqrt(1-mu^2)/(1-v mu)=b, inward branch
    from scipy.optimize import brentq
    v=np.sqrt(2*M/r); f=lambda m:r*np.sqrt(max(0,1-m*m))/(1-v*m)-b
    ms=np.linspace(-1,v,4001)   # inward: mu<v
    fv=np.array([f(m) for m in ms]); i=np.where(fv[:-1]*fv[1:]<0)[0]
    return brentq(f,ms[i[0]],ms[i[0]+1],xtol=1e-15) if len(i) else None
bad=[]; cnt={}; worst=dict(E=0,J=0,null=0,miss=0,rr=0)
def count(k): cnt[k]=cnt.get(k,0)+1
# --- from afar, all kinds
for it in range(140):
    M=np.exp(rng.uniform(-2,2)); r0=M*rng.choice([3.0005,3.05,3.5,5,12,60])
    kind=rng.integers(0,4)
    bmax=r0/np.sqrt(1-2*M/r0)/M
    if kind==0: b=rng.uniform(0,bc)
    elif kind==1: b=0.0
    elif kind==2: b=bc*(1+rng.choice([-1,1])*10**rng.uniform(-7,-2))
    else: b=rng.uniform(bc,max(bmax*.9999,bc*1.000001))
    if b>=bmax: b=0.5*(bc+bmax) if bmax>bc else bc*.9
    m=-1.0 if b==0 else mu_for_b(b*M,M,r0)
    if m is None: count('skipped'); continue
    y0=aim(M,r0,-1,m); E,J,nul=cons(y0,M); b=J/E/M
    if not(E>0 and rdot(y0)<0): bad.append(('start',b)); continue
    L=M/E
    f=follow(y0,M,4000*L*max(1,r0/M/10)); bk=follow(y0,M,-1e6*L)
    rf=np.array([R(y) for y in f.y.T]); rb=np.array([R(y) for y in bk.y.T])
    if not(np.all(np.diff(rb)>0) and rb[-1]>1e5*M): bad.append(('back',b,rb[-1]/M))
    ye=bk.y[:,-1]; k=ye[5:8]; miss=np.linalg.norm(np.cross(ye[1:4],k))/np.linalg.norm(k)
    worst['miss']=max(worst['miss'],abs(miss/(b*M)-1) if b>1e-6 else miss/M)
    for y in (f.y[:,len(rf)//2],ye):
        e,j,n=cons(y,M); worst['E']=max(worst['E'],abs(e/E-1)); worst['J']=max(worst['J'],abs(j-J)/(M*E)); worst['null']=max(worst['null'],abs(n)/y[4]**2)
        worst['rr']=max(worst['rr'],abs(rdot(y)**2-(E*E-(1-2*M/R(y))*J*J/R(y)**2))/y[4]**2)
    if b<bc:
        ok=len(f.t_events[0])==1 and np.all(np.diff(rf)<0); count('below: fell')
    else:
        i=rf.argmin(); ok=rf[i]>3*M and np.all(np.diff(rf[:i+1])<0) and np.all(np.diff(rf[i:])>0) and rf[-1]>50*M; count('above: turned')
    if not ok: bad.append(('fate',b,b-bc,rf.min()/M,rf[-1]/M))
# --- exactly at the edge: closeness while the instability allows
for it in range(6):
    M=1.; r0=rng.choice([4.,10.,40.]); y0=aim(M,r0,-1,mu_for_b(bc,M,r0)); E=cons(y0,M)[0]
    f=follow(y0,M,(r0+30)/E); rf=np.array([R(y) for y in f.y.T]); j=np.abs(rf-3).argmin(); print('edge: r falls steadily to within %.1e M of 3M, %s, then rounding wins'%(abs(rf[j]-3),bool(np.all(np.diff(rf[:j])<0))))
# --- close in, any energy
neg=0; zeroJ=0
for it in range(120):
    M=np.exp(rng.uniform(-2,2)); r0=M*rng.choice([3.0,2.999,2.5,2.0001,2.0,1.999,1.2,0.3])
    y0=aim(M,r0,-1,-1.0 if it%15==0 else None); E,J,_=cons(y0,M); neg+=E<0
    f=follow(y0,M,1e5*M/y0[4]); rf=np.array([R(y) for y in f.y.T])
    if not(len(f.t_events[0])==1 and np.all(np.diff(rf)<0)): bad.append(('close',r0/M,E,J,rf[-1]/M))
    count('close in: fell')
print(cnt,'negative energy starts',neg); print('worst',{k:float('%.2g'%v) for k,v in worst.items()}); print('BAD',bad)
# --- R7: circular null orbits, static metric f, by own Christoffels: need f>0 and d/dr(f/r^2)=0 and kT,kP !=0
def PG(r,M,L): return 2*M/r+L*r*r/3
def acc(r,M,L,kT,kP): # equator, PG metric in (T,r,ph): radial geodesic for constant tangent
    h=1e-6*r; g=lambda r:np.array([[-1+PG(r,M,L),np.sqrt(PG(r,M,L)),0],[np.sqrt(PG(r,M,L)),1,0],[0,0,r*r]])
    d=(g(r+h)-g(r-h))/(2*h); k=np.array([kT,0,kP]); return np.linalg.solve(g(r),-0.5*np.array([0,k@d@k,0])),k@g(r)@k
miss=0;n=0;first=None
for it in range(20000):
    M=np.exp(rng.uniform(-3,3)); q=rng.choice([rng.uniform(0,1),rng.uniform(1,5),0,1-1e-9,1.,1+1e-9]); L=q/(9*M*M)
    f3=1-PG(3*M,M,L); can=f3>1e-15
    if can:
        a,nn=acc(3*M,M,L,1,np.sqrt(f3)/(3*M)); 
        if abs(a).max()*M>1e-6 or abs(nn)>1e-9: miss+=1
    if q not in(1.,) and can!=(q<1): miss+=1
    r=M*np.exp(rng.uniform(-3,5)); f=1-PG(r,M,L)
    if f>0 and abs(r/M-3)>1e-2:
        a,_=acc(r,M,L,1,np.sqrt(f)/r)
        # exact: f'/2 - f/r = (3M-r)/r^2, no Lambda
        # expected on paper: radial part f (f'/2-f/r) = f (3M-r)/r^2 : not zero; compare
        if abs(a[1]-f*(3*M-r)/r**2)>1e-5*(abs(a).max()+1/r*(1+abs(f))): miss+=1; first=(r/M,L*M*M,a[1],f*(3*M-r)/r**2)
    n+=1
print('R7: %d cases, %d mismatches'%(n,miss), first)
# --- C1: clock T=E t+h(r) on SdS any M,Lam sign: solve unit rate for h', flow rate dr/dT
w=0
for it in range(20000):
    M=rng.normal()*2; L=rng.normal(); r=np.exp(rng.uniform(-2,2)); f=1-2*M/r-L*r*r/3; E=np.exp(rng.uniform(-1,1.5))
    if E*E<=f or abs(f)<1e-3: continue
    hp=rng.choice([-1,1])*np.sqrt((E*E-f))/f              # -E^2/f+f h'^2=-1
    uT=-(-E*E/f+f*hp*hp); ur=-(f*hp); w=max(w,abs((ur/uT)**2-(E*E-f))/(E*E+abs(f)))
print('C1: worst relative miss %.1e'%w)
