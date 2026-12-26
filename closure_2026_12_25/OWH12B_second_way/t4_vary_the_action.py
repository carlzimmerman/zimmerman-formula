"""Check of the field equations themselves, at full size (not linear): the action is summed on a periodic (t,z) grid with fields
of order-one ripples, one field value at a time is moved, and the change of the action is compared with the written equation.
The equations are the very ones of fieldeq.py: its number type is replaced by arrays on the grid."""
import numpy as np, fieldeq as fe
n=30; two=2*np.pi; k=np.fft.fftfreq(n,1/n); k[n//2]=0
def D(a,ax):
    f=np.fft.fft(a,axis=ax); s=[1,1]; s[ax]=n; return np.fft.ifft(f*1j*k.reshape(s),axis=ax).real
class A:                                     # array with the operations build() asks for
    def __init__(s,v): s.v=np.broadcast_to(np.asarray(v,float),(n,n)).copy()
    c=staticmethod(lambda x: x if isinstance(x,A) else A(float(x)))
    def __add__(s,o): return A(s.v+A.c(o).v)
    __radd__=__add__
    def __neg__(s): return A(-s.v)
    def __sub__(s,o): return A(s.v-A.c(o).v)
    def __rsub__(s,o): return A(A.c(o).v-s.v)
    def __mul__(s,o): return A(s.v*A.c(o).v)
    __rmul__=__mul__
    def __truediv__(s,o): return A(s.v/A.c(o).v)
    def __rtruediv__(s,o): return A(A.c(o).v/s.v)
    def inv(s): return A(1/s.v)
rng=np.random.default_rng(3); t,z=np.meshgrid(np.arange(n)*two/n,np.arange(n)*two/n,indexing="ij")
def rnd(e): return e*sum(rng.normal()*np.cos(a*t+b*z+rng.uniform(0,6)) for a in (0,1) for b in (-1,0,1))/2
R3=range(3); lam=0.3; kap=4.0; nu=0.21
def Wf(P): return 0.05*P**2+0.02*P**3+0.03, 0.1*P+0.06*P**2     # any smooth W will do
slopeY=[.3,.1,.2]; slopeX=[.4,-.3,.5]
F0={"N":1+rnd(.05)}
for m in R3: F0[f"B{m}"]=rnd(.05)
for i in R3:
    for j in range(i,3): F0[f"h{i}{j}"]=(1.0 if i==j else 0)+rnd(.04)
F0["Y"]=rnd(.05); F0["X"]=rnd(.05)
for m in R3: F0[f"P{m}"]=slopeX[m]+rnd(.05)
rs=.3+rnd(.03); v=[.1*(m-1)+rnd(.03) for m in R3]
def geom(Fd):
    h=[[A(Fd[f"h{min(i,j)}{max(i,j)}"]) for j in R3] for i in R3]; H=np.linalg.inv(np.array([[h[i][j].v for j in R3] for i in R3]).transpose(2,3,0,1)).transpose(2,3,0,1)
    dt=np.linalg.det(np.array([[h[i][j].v for j in R3] for i in R3]).transpose(2,3,0,1)); return h,H,np.sqrt(dt)
def action(Fd,form):
    h,H,rh=geom(Fd); hv=np.array([[h[i][j].v for j in R3] for i in R3]); N=Fd["N"]; B=[Fd[f"B{m}"] for m in R3]
    # R3 of a metric that depends on z only, by a route of its own: Christoffels then Riemann with first index up
    dh=np.zeros((3,3,3,n,n)); dh[2]=np.array([[D(hv[i,j],1) for j in R3] for i in R3])
    G=.5*(np.einsum("il...,klj...->ijk...",H,dh)+np.einsum("il...,jlk...->ijk...",H,dh)-np.einsum("il...,ljk...->ijk...",H,dh))
    dG=np.zeros((3,)+G.shape); dG[2]=np.array([[[D(G[a,b,c_],1) for c_ in R3] for b in R3] for a in R3])
    Riem=np.einsum("kiljab->ilkjab",dG)-np.einsum("jilkab->ilkjab",dG)+np.einsum("ikmab,mljab->ilkjab",G,G)-np.einsum("ijmab,mlkab->ilkjab",G,G)
    R=np.einsum("ljab,klkjab->ab",H,Riem)
    dB=np.zeros((3,3,n,n)); dB[2]=np.array([D(B[m],1) for m in R3])             # dB[i][k]=d_i N^k
    Lie=np.einsum("kab,kijab->ijab",np.array(B),dh)+np.einsum("kjab,ikab->ijab",hv,dB)+np.einsum("ikab,jkab->ijab",hv,dB)
    K=(np.array([[D(hv[i,j],0) for j in R3] for i in R3])-Lie)/(2*N); Ku=np.einsum("ik...,jl...,kl...->ij...",H,H,K); tr=np.einsum("ij...,ij...->...",H,K)
    L=N*rh/kap*(R+np.einsum("ij...,ij...->...",K,Ku)-(1+lam)*tr**2)
    dY=np.array([slopeY[m]+(D(Fd["Y"],1) if m==2 else 0*t) for m in R3])
    if form=="A":
        P=np.array([slopeX[m]+(D(Fd["X"],1) if m==2 else 0*t) for m in R3]); Pm=np.sqrt(np.einsum("ij...,i...,j...->...",H,P,P)); L=L+rh*np.einsum("ij...,i...,j...->...",H,P,dY)
    else:
        P=np.array([Fd[f"P{m}"] for m in R3]); Pm=np.sqrt(np.einsum("ij...,i...,j...->...",hv,P,P))/rh; L=L+np.einsum("i...,i...->...",P,dY)
    L=L-N*rh*Wf(Pm)[0]+rh*nu*Fd["Y"]-rs*Fd["Y"]
    w=np.array([v[m]+B[m] for m in R3]); return (L-rs*np.sqrt(N**2-np.einsum("ij...,i...,j...->...",hv,w,w))).sum()
def written(form):
    """the equations of fieldeq.build with arrays put in"""
    src=open(fe.__file__).read().split("def build(")[1].split("\ndef at(")[0]
    ns=dict(F=lambda a,b=1:a/b,R3=R3,Q=A,sqrt=lambda q:A(np.sqrt(q.v)),dt=lambda q:A(D(q.v,0)),dx=lambda q,m:A(D(q.v,1)) if m==2 else A(0))
    src="def build("+src.split("    act=[n for n in names if n not in drop]")[0]+"    return E,Eh\n"
    # hand the grid fields in place of 'background + ripple'
    src=src.replace("def fld(nm,bg=0): return Q(bg,{} if nm in drop else {(nm,0):one})","def fld(nm,bg=0): return GR(nm)")
    src=src.replace("Q.B=B","pass").replace("one=B.num(1)","pass").replace("dY=[Q(s[m])+dx(Y,m) for m in R3]","dY=[Q(SY[m])+dx(Y,m) for m in R3]")
    src=src.replace("rs=Q(u[\"rho\"])*(1-S(dx(xi[m],m) for m in R3))","rs=Q(RS)").replace("v=[Q(v0[m])+adv(xi[m]) for m in R3]","v=[Q(VV[m]) for m in R3]")
    src=src.replace('func(Pm,q["W0"],q["W1"])',"Q(WF(Pm.v)[0])").replace('func(Pm,q["W1"],q["W2"])',"Q(WF(Pm.v)[1])").replace('Q(q["P0"]*q["n"][m])','Q(SX[m])').replace('nu=q["rho"]','nu=NU')
    def GR(nm):
        if nm.startswith("x"): return A(0)
        if nm in ("Y0","X0"): return A(F0[nm[0]])
        return A(F0["P"+nm[2]] if nm.startswith("P0") else F0[nm])
    ns.update(GR=GR,SY=slopeY,SX=slopeX,RS=rs,VV=v,WF=Wf,NU=nu); exec(src,ns)
    return ns["build"](None,form,lam,[dict(rho=0,P0=0,n=(0,0,0),W0=0,W1=0,W2=0)],[],"none")
for form in "AB":
    E,Eh=written(form); worst=0
    for f in F0:
        if form=="A" and f[0]=="P" or form=="B" and f=="X": continue
        key={"Y":"Y0","X":"X0"}.get(f,f if f[0]!="P" else "P0"+f[1])
        w=(Eh[int(f[1])][int(f[2])]+(Eh[int(f[2])][int(f[1])] if f[1]!=f[2] else A(0))) if f[0]=="h" else E[key]
        for (i,j) in ((3,7),(20,11)):
            e=1e-4; r=[]
            for sg in (2,1,-1,-2):
                Fd={a:b.copy() for a,b in F0.items()}; Fd[f][i,j]+=sg*e; r.append(action(Fd,form))
            num=(-r[0]+8*r[1]-8*r[2]+r[3])/(12*e); d=abs(num-w.v[i,j]); worst=max(worst,d)
            if (i,j)==(3,7): print(f"form {form} {f:4s} moved action {num:+.9f}   written equation {w.v[i,j]:+.9f}   difference {d:.1e}")
    print(f"form {form}: worst difference {worst:.1e}")
