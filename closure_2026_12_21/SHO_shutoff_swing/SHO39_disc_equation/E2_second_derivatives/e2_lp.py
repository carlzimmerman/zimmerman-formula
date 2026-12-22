"""step 4, health: 104 forms with free coefficients, linear programme with cutting planes (fresh states are added until none breaks the limit by more than 10 per cent).
Limit: c*^2 = 2 pi G rho F_nn <= sigma^2. Smooth set: cells of nine discs (y0 = .03,.3,3; h = .05,.1,.2 Rd; Rd = 3 kpc), sigma = 10 km/s, random directions.
Cloud set: the same cells plus a sheet, filament or ball of gas, n_H 1 to 1e4 per cm3, random speed falling from 8 to 0.2 km/s (warm gas to cold cores), random orientation.   e2_lp.py smooth|clouds
(Goal G3, the largest shift at one radius, did not converge in 8 rounds and was dropped; its lines in the first run are void.)"""
import warnings; warnings.filterwarnings("ignore",category=RuntimeWarning)
import numpy as np, scipy.optimize as so, e2_lib as L, sho23_solver as S, sys, time
from e2_scan import disc,RR,Rd
D,out=np.load("scan.npy",allow_pickle=True); K=[(p,n) for p in L.PRE for n in L.NUM]; n=len(K); Y0=(.03,.3,3.); rng=np.random.default_rng(5); Sh={y:np.array([out[y,p,q][0] for p,q in K]).T for y in Y0}; mode=sys.argv[1]
CE=[]
for y in Y0:
    for h in (.05,.1,.2):
        g,o,m=disc(y,h); G,t=o.comps(g.newton(m)); rho=m/o.vol.clip(1e-30); k=(rho>.03*rho[:,-1:])&((g.rc>.3*Rd)&(g.rc<6*Rd))[:,None]; CE.append((np.array([x[k]/L.A0 for x in G]),np.array([x[k] for x in t]),rho[k]))
def allnn(g,t,d,rel=1e-3):
    """all forms at once: second derivative along d d"""
    s=rel*np.sqrt((t[:3]**2).sum(0)+2*(t[3:]**2).sum(0)); w=np.array([d[0]**2,d[1]**2,d[2]**2,d[0]*d[1],d[0]*d[2],d[1]*d[2]]); h=1e-20
    def f(q): v=L.inv(list(g+0j),list(t+(q+1j*h*s)*w)); a={p:L.PRE[p](v) for p in L.PRE}; b={q:L.NUM[q](v) for q in L.NUM}; return np.array([(a[p]*b[q]).imag for p,q in K])/(h*s)
    return ((f(s)-f(-s))/(2*s)).T
def states(N,cloud):
    r=[]
    for G,t,rho in CE:
        i=rng.integers(0,len(rho),N//9); d=rng.normal(size=(3,len(i))); j=rng.random(len(i))<.35; ax=rng.integers(0,3,len(i)); e=np.eye(3)[ax].T; d=np.where(j,e,d); d/=np.sqrt((d**2).sum(0)); tt=t[:,i].copy(); rr=rho[i].copy(); sg2=np.full(len(i),100.)
        if cloud:
            u=rng.uniform(0,4,len(i)); rc=10**u*.0336e9; sg2=(8*10**(-.4*u))**2; q=rng.normal(size=(3,3,len(i))); a=q[0]/np.sqrt((q[0]**2).sum(0)); b=q[1]-(q[1]*a).sum(0)*a; b/=np.sqrt((b**2).sum(0)); T=lambda x:np.array([x[0]**2,x[1]**2,x[2]**2,x[0]*x[1],x[0]*x[2],x[1]*x[2]]); I=np.array([1,1,1,0,0,0])[:,None]
            sh=rng.integers(0,3,len(i)); A=np.where(sh==0,T(a),np.where(sh==1,(I-T(a))/2,I/3)); tt=tt+4*np.pi*S.G*rc*A; rr=rr+rc; al=rng.random(len(i))<.4; d=np.where(al,a,d)
        r.append(allnn(G[:,i],tt,d)*(2*np.pi*S.G*rr*L.A0**2/sg2)[:,None])
    return np.concatenate(r)
def lp(obj,ex,C):
    sc=np.abs(C).max(0)/30; o=np.concatenate([1/sc,np.ones(4)]); A=np.vstack([np.hstack([C/sc,np.zeros((len(C),4))])]+[(a*o)[None,:] for a in ex]); r=so.linprog(-obj*o,A_ub=A,b_ub=np.concatenate([np.ones(len(C)),np.zeros(len(ex))]),bounds=[(-1e5,1e5)]*n+[(0,None)]+[(-3,3)]*3,method="highs-ds"); return (r.x[:n]/sc if r.x is not None else None),-(r.fun or np.nan)
def cut(obj,ex,C,rounds=14):
    for k in range(rounds):
        c,f=lp(obj,ex,C)
        if c is None: return np.zeros(n),np.nan,np.nan
        F=np.concatenate([p[k*3000%len(p):][:9000] for p in POOL]); v=F@c; w=v.max(); C=np.vstack([C,F[np.argsort(-v)[:250]]]) if w>1.1 else C
        if w<=1.1: break
    fr=np.concatenate([states(9000,m) for m in ((0,1) if mode=="clouds" else (0,))]); w=(fr@c).max(); return c/max(w,1),f/max(w,1),w
if __name__=="__main__":
    t0=time.time(); POOL=[states(45000,m) for m in ((0,1) if mode=="clouds" else (0,))]; C0=np.concatenate([p[rng.choice(len(p),2500,replace=False)] for p in POOL]); print(mode,"pool",[p.shape for p in POOL],f"{time.time()-t0:.0f} s; coefficients are divided at the end by the worst value on 9000 fresh states (w)",flush=True)
    ex=[]; u=np.zeros(n+4); u[n]=1
    for q,y in ((2,.3),(3,3.)):
        for i in range(len(RR)):
            for s in (1,-1): e=np.zeros(n+4); e[:n]=s*Sh[y][i]; e[n]=-s*(-D[y][i])-.1*abs(D[y]).max(); e[n+q-1]=-s; ex.append(e)
    c,f,w=cut(u,ex,C0); print(f"G1 toward the round relation, both discs within 10 per cent: A = {f:.4f}, w {w:.2f}; shift y0=.3",np.round(Sh[.3]@c,4),f"{time.time()-t0:.0f} s",flush=True)
    e2=[]
    for y in (.3,3.): e=np.zeros(n+4); e[:n]=-(Sh[y][5]-Sh[y][9]); e[n]=1; e2.append(e)
    c,f,w=cut(u,e2,C0); print(f"G2 extra fall of ln V from 2 to 5 Rd in both discs: {f:.4f}, w {w:.2f}; shift y0=.3",np.round(Sh[.3]@c,4),f"{time.time()-t0:.0f} s",flush=True)
    np.save(f"lp_{mode}_G2.npy",c)
    P=np.concatenate(POOL); r=[]
    for k,nm in enumerate(K):
        for s in (1,-1): q=1/(s*P[:,k]).max(); r.append((q*abs(Sh[.3][2:,k]).max(),nm,s*q))
    print("one form at a time, largest healthy |shift| from 1 Rd on, y0=.3:"); [print("  ",x[1],f"strength {x[2]:+.4f} shift {x[0]:.4f}") for x in sorted(r,key=lambda x:-x[0])[:6]]; print("   D and m alone:",[(x[1],round(x[2],4),round(x[0],4)) for x in r if x[1] in (("deep","D"),("deep","m"))])
