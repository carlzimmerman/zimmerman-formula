from rays1 import *
import time; t0=time.time(); bad=[]; cnt={}; worst=[0,0,0]
i=0
while time.time()-t0<50:
    i+=1; M=10**rng.uniform(-1,1); far=rng.random()<.45
    r0=M*(3+10**rng.uniform(-3,1.3)) if far else M*rng.uniform(.2,3)
    # choose b near and away from the edge for the far rays
    x,k=aim(M,1,r0,rng.uniform(-1,1),1.)
    if far and rng.random()<.7:
        bt=3*np.sqrt(3)*M*(1+rng.choice([-1,1])*10**rng.uniform(-4,-.3))
        for _ in range(300):
            lo=rng.uniform(-1,np.sqrt(2*M/r0)); y,h=aim(M,1,r0,lo,1.); 
            z=q(y,h,M,1); 
            if abs(z[2]/z[1]-bt)<.02*bt: x,k=y,h; break
    if x[1:]@k[1:]>=0: continue
    Q,E,L,m=q(x,k,M,1); sc=10**rng.uniform(-2,2); k=k*sc; E*=sc; L*=sc
    b=L/E if E else np.inf; edge=3*np.sqrt(3)*M
    S=run(x,k,M,1,1e7*M/sc,.05*M,60*M+2*r0); R=np.sqrt((S.y[1:4]**2).sum(0))
    fell=len(S.t_events[0])>0; out=len(S.t_events[1])>0; T=turns(R)
    if far:
        B=run(x,k,M,1,-1e7*M/sc,.05*M,3e3*M); Rb=np.sqrt((B.y[1:4]**2).sum(0))
        z=q(B.y[:4,-1],B.y[4:,-1],M,1); kind='far below' if b<edge else 'far above'
        ok=len(B.t_events[1])>0 and turns(Rb)==0 and abs(z[3]/b-1)<.02 and abs(z[2]/z[1]/b-1)<1e-5 and E>0
        ok&= (fell and T==0) if b<edge else (out and T==1 and R.min()>3*M)
        worst[0]=max(worst[0],abs(z[3]/b-1)); worst[1]=max(worst[1],abs(z[2]/z[1]/b-1))
    else:
        kind='near E>0 b>edge' if E>0 and b>edge else 'near E>0' if E>0 else 'near E<=0'
        ok=fell and T==0
    cnt[kind]=cnt.get(kind,0)+1
    if not ok: bad.append((kind,r0/M,b/M,E,fell,out,T,S.status))
print(cnt,'worst miss, drift',worst,'bad',len(bad)); print(bad[:5])
