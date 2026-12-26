"""Checks of the new equations.  (1) var 'lam' gives fieldeq.py's matrix back.  (2) At full size, helper and multiplier:
move one field value in the summed action, compare with the written equation."""
from t10_equations import *
import numpy as np
from t1_count import kind,angles
for form in "AB":
    k_=[kind((F(2,7),F(3,7),F(6,7)))]; o=[dict(rho=F(1,9))]
    n1,M1=ripple(Exact,"lam",form,F(1,1000),k_,o); n2,M2,_,_=fe.build(Exact,form,F(1,1000),k_,o,"h")
    bad=sum(1 for a in n1 for b in n1 for t in (0,1,2) if not (M1[n1.index(a)][n1.index(b)].get(t,fe.GQ(0))-M2[n2.index(a)][n2.index(b)].get(t,fe.GQ(0))).zero())
    print("form",form,"var lam against fieldeq.py: entries that differ:",bad)
n=30; two=2*np.pi; kk=np.fft.fftfreq(n,1/n); kk[n//2]=0
def D(a,ax):
    s=[1,1]; s[ax]=n; return np.fft.ifft(np.fft.fft(a,axis=ax)*1j*kk.reshape(s),axis=ax).real
rng=np.random.default_rng(5); t,z=np.meshgrid(np.arange(n)*two/n,np.arange(n)*two/n,indexing="ij")
rnd=lambda e:e*sum(rng.normal()*np.cos(a*t+b*z+rng.uniform(0,6)) for a in (0,1) for b in (-1,0,1))/2
op=dict(dt=lambda q:D(q,0),dx=lambda q,m:D(q,1) if m==2 else 0*t,sqrt=np.sqrt,const=lambda x:x+0*t,exact=False)
Wf=lambda P:(0.05*P**2+0.02*P**3+0.03,0.1*P+0.06*P**2); sY,sX,nu=[.3,.1,.2],[.4,-.3,.5],.21
F0={"N":1+rnd(.05),"Y":rnd(.05),"X":rnd(.05)}
for m in R3: F0[f"B{m}"]=rnd(.05); F0[f"L{m}"]=rnd(.05); F0[f"Z{m}"]=rnd(.05); F0[f"P{m}"]=sX[m]+rnd(.05)
for i in R3:
    for j in range(i,3): F0[f"h{i}{j}"]=(1. if i==j else 0)+rnd(.04)
rs=.3+rnd(.03); v=[.1*(m-1)+rnd(.03) for m in R3]
def action(f,var,form):
    hv=np.array([[f[f"h{min(i,j)}{max(i,j)}"] for j in R3] for i in R3]); mv=hv.transpose(2,3,0,1); H=np.linalg.inv(mv).transpose(2,3,0,1); rh=np.sqrt(np.linalg.det(mv)); N=f["N"]; B=np.array([f[f"B{m}"] for m in R3])
    dh=np.zeros((3,3,3,n,n)); dh[2]=np.array([[D(hv[i,j],1) for j in R3] for i in R3])
    G=.5*(np.einsum("ilab,kljab->ijkab",H,dh)+np.einsum("ilab,jlkab->ijkab",H,dh)-np.einsum("ilab,ljkab->ijkab",H,dh))
    dG=np.zeros((3,)+G.shape); dG[2]=np.array([[[D(G[a,b,c],1) for c in R3] for b in R3] for a in R3])
    Rm=np.einsum("kiljab->ilkjab",dG)-np.einsum("jilkab->ilkjab",dG)+np.einsum("ikmab,mljab->ilkjab",G,G)-np.einsum("ijmab,mlkab->ilkjab",G,G); R=np.einsum("ljab,klkjab->ab",H,Rm)
    dB=np.zeros((3,3,n,n)); dB[2]=np.array([D(B[m],1) for m in R3])
    Lie=np.einsum("kab,kijab->ijab",B,dh)+np.einsum("kjab,ikab->ijab",hv,dB)+np.einsum("ikab,jkab->ijab",hv,dB)
    K=(np.array([[D(hv[i,j],0) for j in R3] for i in R3])-Lie)/(2*N)
    if var=="helper": K=K-hv*D(rh*f["L2"],1)/rh/N
    Ku=np.einsum("ikab,jlab,klab->ijab",H,H,K); tr=np.einsum("ijab,ijab->ab",H,K); L=N*rh/4*(R+np.einsum("ijab,ijab->ab",K,Ku)-tr**2)
    if var=="mult": L=L+N*rh*f["Z2"]*D(tr,1)
    e2=lambda A,x,y:np.einsum("ijab,iab,jab->ab",A,x,y); sl=lambda s,g:np.array([s[m]+(D(g,1) if m==2 else 0*t) for m in R3]); dY=sl(sY,f["Y"])
    if form=="A": P=sl(sX,f["X"]); Pm=np.sqrt(e2(H,P,P)); L=L+rh*e2(H,P,dY)
    else: P=np.array([f[f"P{m}"] for m in R3]); Pm=np.sqrt(e2(hv,P,P))/rh; L=L+(P*dY).sum(0)
    w=np.array([v[m]+B[m] for m in R3]); return (L-N*rh*Wf(Pm)[0]+rh*nu*f["Y"]-rs*f["Y"]-rs*np.sqrt(N**2-e2(hv,w,w))).sum()
for var in ("helper","mult"):
    for form in "AB":
        sl=lambda s,g:[s[m]+(D(g,1) if m==2 else 0*t) for m in R3]
        u=dict(Y=F0["Y"],dY=sl(sY,F0["Y"]),nu=nu,rs=rs,W=Wf,P=sl(sX,F0["X"]),p=[F0[f"P{m}"] for m in R3])
        E=equations(op,var,form,0,F0,[u],[dict(rs=rs,v=v)]); worst={}
        for nm in F0:
            if nm[0]==("P" if form=="A" else "X") or nm[0]==("Z" if var=="helper" else "L"): continue
            w=E[{"Y":"Y0","X":"X0"}.get(nm,nm if nm[0]!="P" else "P0"+nm[1])]; e=1e-4
            for (i,j) in ((3,7),(20,11)):
                r=[]
                for s in (2,1,-1,-2): fd=dict(F0); fd[nm]=F0[nm].copy(); fd[nm][i,j]+=s*e; r.append(action(fd,var,form))
                worst[nm]=max(worst.get(nm,0),abs((-r[0]+8*r[1]-8*r[2]+r[3])/(12*e)-w[i,j]))
        print(f"var {var:6s} form {form}: worst difference {max(worst.values()):.1e} over fields {' '.join(worst)};  size of the {'L2' if var=='helper' else 'Z2'} equation there {abs(E['L2' if var=='helper' else 'Z2']).max():.2f}")
