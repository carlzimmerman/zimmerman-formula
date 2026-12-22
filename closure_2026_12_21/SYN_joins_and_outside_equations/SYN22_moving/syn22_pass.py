"""SYN22 A: bodies passing and merging. python3 -B syn22_pass.py jump <k> | orbit <k> [MUTATE] | show -> syn22_pass.out. G = M = 1, ball width 0.2, start 10 apart; a0 = 1 (pull at the start 0.01 a0) and 0.01 (pull a0). No data; no footing enters."""
import sys,json,glob,os; arg=sys.argv[1:]
import numpy as np, syn22_few as F
from scipy.integrate import solve_ivp
w=.2
CASE=[(r,o,a) for a in (1.,.01) for r,o in ((1.,1),(.5,1),(.1,1),(.5,0))]+[("three",1,a) for a in (1.,.01)]
def make(k,L=0.):
    r,o,a=CASE[k]; m=[1.,.1,.1] if r=="three" else [1.,r]; return F.Bodies(m,[w*w]*len(m),range(len(m)),1.,a,L,far=30.),m,o,a
def start(k):
    B,m,o,a=make(k); X=np.zeros((B.n,3)); V=np.zeros((B.n,3)); X[1]=[10,0,0]; e0,e1=[B.solve(np.array([[0,0,0],[d,0,0]]+([[-60.,40.,0]] if B.n==3 else []),float))[0] for d in (10.,.3)]; mu=m[0]*m[1]/(m[0]+m[1]); vp=np.sqrt(2*max(e0-e1,1e-9)/mu); V[1]=[-.02*vp,o*w*vp/10,0]
    if B.n==3: X[2]=[-3,7,0]; V[2]=[.1*vp,0,.03*vp]
    X-=np.average(X,0,m); V-=np.average(V,0,m); return B,np.array(m),X,V,vp
if arg[0]=="jump":                                            # A1: move body 1 along a straight path past body 0, look at the largest change between neighbours, zoom in there
    k=int(arg[1]); o={}
    for L in (0.,.3):
        B,m,off,a=make(k,L); y=off*w; f=lambda x:B.solve(np.array([[0,0,0],[x,y,0]]+([[1.5,1.,0]] if B.n==3 else []),float))[1].ravel(); x=np.linspace(4.,-1.5,56); Y=np.array([f(q) for q in x]); top=abs(Y).max(); d=abs(np.diff(Y,axis=0)).max(1); st=[(x[0]-x[1],float(d.max()/top))]; i=np.argsort(-d)[:2]; J=[]
        for q in i:
            lo,hi=x[q],x[q+1]
            for z in range(2):
                u=np.linspace(lo,hi,11); W=np.array([f(v) for v in u]); e=abs(np.diff(W,axis=0)).max(1); p=int(np.argmax(e)); J.append((z,abs(u[1]-u[0]),float(e.max()/top))); lo,hi=u[p],u[p+1]
        b=max(j[2] for j in J if j[0]==1); o[str(L)]=dict(top=float(top),steps=st+J,power=float(np.log(st[0][1]/b)/np.log(100)))
    json.dump(o,open(f"{F.HERE}/parts/jump_{k}.json","w")); print(k,{q:round(v["power"],2) for q,v in o.items()})
if arg[0]=="orbit":
    k=int(arg[1]); MUT="MUTATE" in arg; F.SHIFT=not MUT; B,m,X,V,vp=start(k); n=B.n; T=600/vp; far=lambda t,y:(y[3:6]-y[:3])@(y[3*n+3:3*n+6]-y[3*n:3*n+3]); far.terminal=True; far.direction=-1; worst=[0.]; big=[0.]
    def rhs(t,y):
        U,f,_=B.solve(y[:3*n].reshape(n,3)); worst[0]=max(worst[0],float(abs(f.sum(0)).max())); big[0]=max(big[0],float(abs(f).max())); return np.concatenate([y[3*n:],(f/m[:,None]).ravel()])
    r=solve_ivp(rhs,(0,T),np.concatenate([X.ravel(),V.ravel()]),method="DOP853",rtol=1e-6,atol=1e-8,max_step=2/vp,events=far); E=[];K=[];A=[];D=[]
    for y in r.y.T: x,v=y[:3*n].reshape(n,3),y[3*n:].reshape(n,3); q=.5*(m[:,None]*v*v).sum(); K.append(q); E.append(q+B.solve(x)[0]); A.append((m[:,None]*np.cross(x,v)).sum(0)); D.append(np.sqrt(((x[1]-x[0])**2).sum()))
    E,K,A=np.array(E),np.array(K),np.array(A); O=dict(case=CASE[k],mutate=MUT,steps=len(K),closest=float(min(D)),last=float(D[-1]),force_sum=worst[0]/big[0],energy=float(abs(E-E[0]).max()/K.max()),spin=float(abs(A-A[0]).max()/max(np.abs(A).max(),(m[1]*max(D)*vp*.02)))); json.dump(O,open(f"{F.HERE}/parts/orbit_{k}{'_MUTATE' if MUT else ''}.json","w"),default=float); print(k,O)
if arg[0]=="show":
    O=open(F.HERE+"/syn22_pass.out","w"); p=lambda t:(print(t),print(t,file=O)); p("SYN22 A. Bodies through the birth and death of peaks. Rows: mass ratio, closest pass in ball widths, a0"); J=lambda f:json.load(open(f)); ok1=ok2=True
    for k,c in enumerate(CASE): o=J(f"{F.HERE}/parts/jump_{k}.json"); b=min(v["power"] for v in o.values()); ok1&=b>=.3; p(f"   A1 {str(c):18s} largest change between neighbours falls as step^{o['0.0']['power']:.2f}; with a size cut of 0.3: step^{o['0.3']['power']:.2f}")
    for k,c in enumerate(CASE): o=J(f"{F.HERE}/parts/orbit_{k}.json"); ok2&=o["force_sum"]<1e-3 and o["energy"]<1e-3 and o["spin"]<1e-3; p(f"   A2 {str(c):18s} closest {o['closest']:.3f}, last distance {o['last']:.2f}: sum of forces {o['force_sum']:.1e}, energy {o['energy']:.1e}, angular momentum {o['spin']:.1e}")
    p(f"A1 {'PASS' if ok1 else 'FAIL'} (line step^0.3); A2 {'PASS' if ok2 else 'FAIL'} (lines 1e-3)")
    for f in sorted(glob.glob(F.HERE+"/parts/orbit_*_MUTATE.json")): o=J(f); p(f"   control, shift of the peak left out {str(tuple(o['case'])):18s}: energy {o['energy']:.1e}, sum of forces {o['force_sum']:.1e} -> {'caught' if max(o['energy'],o['force_sum'])>1e-3 else 'NOT CAUGHT'}")
