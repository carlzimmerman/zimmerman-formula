"""Real patches in units k = c = 4 pi G = 1, and the frequencies on them."""
from fieldeq import *
mp.mp.dps=260
G=mp.mpf("6.6743e-11"); c=mp.mpf(299792458); a0=mp.mpf("9.3603e-11"); Ms=mp.mpf("1.98892e30"); kpc=mp.mpf("3.0856776e19")
eps=mp.mpf("0.003"); D0=mp.mpf("0.08")/mp.mpf("1.08"); b=mp.mpf("0.0752216184"); e2=eps
def EofD(D):      # E/(1+E)+eps E = D
    B=1+eps-D; return (-B+mp.sqrt(B*B+4*eps*D))/(2*eps)
def DofE(E): return E/(1+E)+eps*E
def push(D):      # returns s(D) [push/a], ds/dD, and int s dD from 0 (energy W in units a^2/4piG)
    if D>D0:
        E=EofD(D); E0=EofD(D0)
        w=lambda E: E*E*(0) + (mp.log(1+E)+1/(1+E)) + eps*E*E/2     # int E dD
        return E,1/(1/(1+E)**2+eps),-b+w(E)-w(E0)
    if D>D0/2:
        t=2*D/D0-1
        return -b*6*t*(1-t)*2/D0, -b*(6-12*t)*4/D0**2, -b*(3*t**2-2*t**3)
    return mp.mpf(0),mp.mpf(0),mp.mpf(0)
def patch(lam_kpc,calm,ordi):
    """calm: list of (D, rho[Msun/kpc3], theta deg, phi deg); ordi: list of rho.  k=2pi/lambda"""
    k=2*mp.pi/(lam_kpc*kpc); ah=a0/c**2/k
    rr=lambda r: 4*mp.pi*G*r*Ms/kpc**3/c**2/k**2
    ks=[]
    for D,r,th,ph in calm:
        th=mp.radians(mp.mpf(th)); ph=mp.radians(mp.mpf(ph)); s,ds,w=push(D)
        cs=[mp.sin(th)*mp.cos(ph),mp.sin(th)*mp.sin(ph),mp.cos(th)]
        cs=[mp.mpf(0) if abs(x)<mp.mpf(10)**(-mp.mp.dps+20) else x for x in cs]
        ks.append(dict(rho=rr(r),P0=ah*D,n=cs,W0=ah**2*w,W1=ah*s,W2=ds,v=(0,0,0),D=D,s=s,ds=ds))
    return dict(k=k,a=ah,kinds=ks,ords=[dict(rho=rr(r)) for r in ordi],rt=sum(q["rho"] for q in ks)+sum(rr(r) for r in ordi))
def roots(form,lam,p,gauge="h",Y0=0,need=False):
    act,M,res,dr=build(MP,form,lam,p["kinds"],p["ords"],gauge,Y0)
    nd=len(p["kinds"])+len(p["ords"]); deg=2*(2+3*nd+(len(p["kinds"]) if form=="B" else 0))+2
    if nd==0: deg=6
    pol=charpoly(MP,M,deg); m=max(abs(x) for x in pol); tiny=m*mp.mpf(10)**(-170)
    pol=[x if abs(x)>tiny else mp.mpf(0) for x in pol]
    odd=max([abs(x) for x in pol[1::2]]+[mp.mpf(0)])
    q=pol[0::2]
    while q[-1]==0: q.pop()
    z=0
    while q[0]==0: q.pop(0); z+=1
    r=mp.polyroots(q[::-1],maxsteps=2000,extraprec=1200) if len(q)>1 else []
    r=sorted(r,key=lambda x:abs(x)); out=(2*(len(q)-1+z),z,r,odd/m)
    return out+((act,M),) if need else out
def f(x,n=8):
    x=mp.mpc(x); return mp.nstr(x.real,n) if abs(x.imag)<=abs(x)*mp.mpf(10)**-15 else mp.nstr(x,n)
P1=lambda:patch(10,[(DofE(mp.mpf("0.3")),mp.mpf("3e6"),45,0)],[mp.mpf("1e6")])
P2=lambda:patch(10,[(DofE(mp.mpf(3)),mp.mpf("3e6"),70,0)],[mp.mpf("1e6")])
P3=lambda:patch(10,[(mp.mpf("0.055"),mp.mpf("3e3"),45,0)],[mp.mpf("1e4")])
def newton(form,p):
    """slow-motion limit by hand: w^2/(4 pi G rho) matrix of the matter displacements along k"""
    ks,os=p["kinds"],p["ords"]; r=[q["rho"] for q in ks]+[q["rho"] for q in os]; n=len(r); A=mp.matrix(n,n)
    for i in range(n):
        for j in range(n): A[i,j]=-r[j]/p["rt"]
    for i,q in enumerate(ks):
        c2=q["n"][2]**2; s2=1-c2; el,et=q["ds"],q["s"]/q["D"]
        Qf=el*c2+et*s2 if form=="A" else (1/(c2/el+s2/et))
        A[i,i]+=q["rho"]/p["rt"]*Qf
    return sorted(mp.eig(A,left=False,right=False),key=lambda x:x.real)
