# Q1 blind: second change of J round a resting round zone. Units a0=1, GM(ordinary)=1, 4 pi J.
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import solve_ivp
p=lambda E:E*E/(1+E)-E+np.log1p(E)
Rc=5.88; RIN=.02
def g(r): b=1/r**2; return .5*(b+np.sqrt(b*b+4*b))
def Mc(r):
    r=np.minimum(r,Rc); return r*r*g(r)/(1+g(r))
Q=Mc(Rc); print("cold charge/ordinary Q=%.4f"%Q)
def grid(R,h,L):   # fine near rim, coarse elsewhere
    a=np.linspace(0.02,R-1.5,1500); b=np.arange(R-1.5,R+1.5,h)[1:]; c=np.linspace(R+1.5,R+L,600)
    return np.concatenate([a,b,c])
def smooth(beta,e,h,ls=(0,1,2),bad=False):
    # resting xi by shooting inward from the outer tail; flux F=r^2 s/(1+s), dF/dr=r^2 K'(xi)+dMc/dr, dxi/dr=s
    E=brentq(lambda x:p(x)-beta,1e-6,50); R=np.sqrt(Q*(1+E)/E)
    K=lambda x:beta*x*x/(x*x+e*e)
    K1=lambda x:2*beta*e*e*x/(x*x+e*e)**2
    K2=lambda x:2*beta*e*e*(e*e-3*x*x)/(x*x+e*e)**3
    sg=np.concatenate([[0],np.logspace(-14,1,200001)]); pg=p(sg); pg[sg<1e-4]=sg[sg<1e-4]**2/2
    def rhs(r,y):
        f=np.clip(y[1]/r**2,0,.999999); return [f/(1-f),r*r*K1(y[0])]
    def shoot(r0,dense=False,rin=Rc):
        x0=-1e-5*e; s0=np.interp(K(x0),pg,sg)
        return solve_ivp(rhs,(r0,rin),[x0,r0*r0*s0/(1+s0)],method='LSODA',rtol=1e-9,atol=[1e-10*e,1e-10],dense_output=dense)
    r0=brentq(lambda q:shoot(q).y[1,-1]-Q,R-1,R+25*e/E*1.0+2,xtol=1e-9)
    so=shoot(r0,True)
    w=max(8*e/E,.05); rend=r0+2*e/E
    r=np.concatenate([np.linspace(RIN,Rc,1200),np.linspace(Rc,R-w,1200)[1:],np.arange(R-w,rend,h)[1:]]) if R-w>Rc else np.concatenate([np.linspace(RIN,Rc,1200),np.arange(Rc,rend,h)[1:]])
    n=len(r); m=.5*(r[1:]+r[:-1]); dr=np.diff(r)
    def X(q):
        o=np.zeros_like(q); k=(q<r0)&(q>=Rc); o[k]=so.sol(q[k])[0]
        k=q<Rc; rr=np.linspace(.02,Rc,20001); c=np.concatenate([[0],np.cumsum(.5*(g(rr[1:])+g(rr[:-1]))*np.diff(rr))]); o[k]=so.y[0,-1]-(c[-1]-np.interp(q[k],rr,c)); return o
    def S(q):
        o=np.zeros_like(q); k=(q<r0)&(q>=Rc); f=so.sol(q[k])[1]/q[k]**2; o[k]=f/(1-f); o[q<Rc]=g(q[q<Rc]); return o
    V=np.diff(np.concatenate([[r[0]],m,[r[-1]]])**3)/3
    # K'' averaged over each cell is dK'/dxi: use 5-point mean
    off=np.linspace(-.4,.4,5); ed=np.concatenate([[r[0]],m,[r[-1]]]); wd=np.diff(ed); mid=.5*(ed[1:]+ed[:-1])
    k2=np.mean([K2(X(mid+o*wd)) for o in off],0)
    if bad: k2=np.where(X(r)<-e,-abs(bad),k2)
    s=S(m); xs=X(r); rim=np.interp(-e,xs,r); out=[]
    for l in ls:
        a=m*m/(1+s)**2/dr; d=k2*V+l*(l+1)*V/r**2/(1+S(r)); d[:-1]+=a; d[1:]+=a
        W=np.sqrt(V); ww,v=eigh_tridiagonal(d/V,-a/(W[1:]*W[:-1]),select='i',select_range=(0,0)); out.append(ww[0])
    return E,R,rim,n,out
def sharp(beta,ls=(0,1,2)):   # sharp step: Robin edge B=2/(R(1+E)) (from p(E)=beta moving with the rim)
    E=brentq(lambda x:p(x)-beta,1e-6,50); R=np.sqrt(Q*(1+E)/E)
    r=np.linspace(RIN,R,6001); m=.5*(r[1:]+r[:-1]); dr=np.diff(r)
    V=np.diff(np.concatenate([[r[0]],m,[r[-1]]])**3)/3; s=np.where(m<Rc,g(m),Q/(m*m-Q)); o=[]
    for l in ls:
        a=m*m/(1+s)**2/dr; d=l*(l+1)*V/r**2/(1+np.interp(r,m,s)); d[:-1]+=a; d[1:]+=a; d[-1]+=R*R*2/(R*(1+E))
        w,v=eigh_tridiagonal(d/V,-a/np.sqrt(V[1:]*V[:-1]),select='i',select_range=(0,0)); o.append(w[0])
    return E,R,o
for beta in (7.834e-4,1e-4,3e-3,1e-2):
    E,R,o=sharp(beta); print("beta %.3e SHARP end pull %.5f rim %.4f eig l=0,1,2: %.5f %.5f %.5f"%(beta,E,R,*o))
    if R<Rc: continue
    for e in (.04,.01,.0025,.000625):
        for h in ((e/20),(e/40)):
            E,R,rim,it,o=smooth(beta,e,min(h/E,.02)); print("   e %.6f h %.5f n %d rim %.4f eig %.5f %.5f %.5f"%(e,min(h/E,.02),it,rim,*o))
print("inner cut varied (the l=0 number belongs to the point mass at the centre, not to the rim):")
for RIN in (.1,.5,1.): print("   cut %.2f sharp"%RIN,sharp(7.834e-4)[2]," smooth e=.0025",smooth(7.834e-4,.0025,.0025/20/.0407)[4])
RIN=.02
print("planted sick:",smooth(7.834e-4,.01,.005,bad=.05)[4])
