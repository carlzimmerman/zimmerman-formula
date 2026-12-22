"""E4 step 1 on set A's mass models (no speeds): cold dark energy needed inside R, per baryon mass, reading (a) exact; reading (b) first order (round cloud: extra Newton pull = (g_want/g_action)^(1/slope) - 1). Stars 0.5/0.7.
nice -n 10 python3 -B e4_need.py > e4_need.out"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H); sys.path.insert(0,L); sys.dont_write_bytecode=True
import numpy as np, s39_try as Y, s39_fit as F, sho23_solver as S
C=F.C; AN=np.array([.4,.6,.9,1.35,2.025]); G=S.G; X=np.array([0,.5,1,1.5,2,3,4,5,8,20]); xc=[]
for foot,a in (("canonical",.93603),("alt",1.1312)):
    rows=[]; end=[]
    for n in F.names("A"):
        x=F.NM[n]; z=np.load(os.path.join(L,"cache","e4_"+n+".npz")); k=C.used(x); w=np.interp(np.log(a),np.log(AN),np.arange(5)); j=min(int(w),3); u=w-j; at=lambda q:((1-u)*q[2,j]+u*q[2,j+1]); a0=a*1e-10/S.ACC
        R=x["R"]; gN=at(z["gN"]); M=float(at(z["Mb"])); r=S.nu_s(gN/a0)*gN; T=np.log(at(z["act"])/r); y=gN/a0; s=1-(1/y)/(2*np.sqrt(.25+1/y)*S.nu_s(y)); N=[]
        for A in (0.,-.9): D=r*np.exp(A*T)-r*np.exp(T); N+= [R*R*D/G/M,R*R*gN*(np.exp((A-1)*T/s)-1)/G/M]
        for i in np.flatnonzero(k): rows.append((R[i]/x["Rd"],y[i],*(q[i] for q in N),R[i],T[i]))
        i=np.flatnonzero(k); q=N[0][i]; end.append((n,q.max(),q[-1],(R/x["Rd"])[i][q.argmax()],(R/x["Rd"])[i][-1]))
    Q=np.array(rows); print(f"{foot}: median [16, 84 per cent] over points; columns: (a) to A=0, (a) to A=-0.9, (b) to A=0, (b) to A=-0.9")
    f=lambda v:f"{np.median(v):+.3f} [{np.percentile(v,16):+.3f},{np.percentile(v,84):+.3f}]"
    for lo,hi in zip(X[:-1],X[1:]):
        for nm,c in (("g_N<0.1a0",Q[:,1]<.1),("0.1-1",(Q[:,1]>=.1)&(Q[:,1]<1)),(">1",Q[:,1]>=1)):
            i=(Q[:,0]>=lo)&(Q[:,0]<hi)&c
            if i.sum()>7: print(f"  R/Rd {lo:>4g}-{hi:<4g} {nm:10s} {i.sum():4d} pts  "+"  ".join(f(Q[i,c_]) for c_ in (2,4,3,5)))
    E=np.array([e[1:] for e in end]); print(f"  per galaxy, (a) to A=0: largest need {f(E[:,0])} at R/Rd {np.median(E[:,2]):.1f}; at the last point (median R/Rd {np.median(E[:,3]):.1f}) {f(E[:,1])}; the need falls outward to under half its peak in {np.sum((E[:,1]<.5*E[:,0]))} of {len(E)}, below zero in {np.sum(E[:,1]<0)}")
