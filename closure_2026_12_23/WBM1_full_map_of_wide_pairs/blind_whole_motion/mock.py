import sys,time,json; from model import *
# usage: mock.py kind which seed0 n
kind,which,s0,n=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]); lib=wobble_lib(); D_=load(which); a0=FOOT['canonical']
def make_boost(B,a0):
    ye=ye_(a0)
    def fn(sub,al,rng,R=40):
        N=len(sub['s']); M=(sub['M1']+sub['M2']); rM=np.sqrt(1.32712e20*M/a0)/1.495979e11; rho=(rM/np.sqrt(ye)/sub['s'])[:,None] # unit s=1, GM=1
        e=np.clip(rng.random((N,R))**(1/(al[:,None]+1)),1e-3,.9995); E=rng.uniform(0,2*np.pi,(N,R)); rr=1-e*np.cos(E); ct=rng.uniform(-1,1,(N,R)); st=np.sqrt(1-ct**2)
        x=rr*st; a=1/x; r=a*rr
        Phi=lambda r:-1/r+2*B/rho*np.arctan(r/rho)+B*B*(np.arctan(r/rho)/(2*rho)-r/(2*(r*r+rho*rho)))
        rp=a*(1-e);ra=a*(1+e); L2=2*(Phi(ra)-Phi(rp))/(1/rp**2-1/ra**2); En=Phi(ra)+L2/(2*ra**2)
        vr2=np.maximum(2*(En-Phi(r))-L2/r**2,1e-9); dt=e*abs(np.sin(E))/np.sqrt(vr2)*a/ a**1.5  # relative to the period ~a^1.5
        w=x**PW*dt; cw=np.cumsum(w,1); k=(cw>rng.random((N,1))*cw[:,-1:]).argmax(1);I=np.arange(N); g=lambda q:q[I,k]
        vr=np.sqrt(g(vr2))*rng.choice([-1,1],N); vt=np.sqrt(g(L2))/g(r); ph=rng.uniform(0,2*np.pi,N); c,s=g(ct),g(st)
        return np.stack([vr*s+vt*np.cos(ph)*c,vt*np.sin(ph)],1), g(r)*c
    return fn
x0=np.array([0.,.03,1.,1.3,.1,.1,.003,.05,0]); boost=None; L2=lib
if kind=='B16': x0[0]=.16
if kind=='orb16': boost=make_boost(.16,a0); x0[0]=.16
if kind=='orb0': boost=make_boost(1e-6,a0)
if kind=='many16': x0[0]=.16;x0[4]=.15;x0[5]=.3
if kind=='many0': x0[4]=.15;x0[5]=.3
if kind=='heavy0': L2=wobble_lib('heavy',seed=9); x0[5]=.2
if __name__=='__main__':
  for sd in range(s0,s0+n):
    t=time.time(); rng=np.random.default_rng([sd,hash(which)%7 if 0 else (1 if which=='near' else 2),len(kind)*31+ord(kind[-1])])
    E,ty=simulate(D_,x0,a0,rng,L2,boost); T=tables(E,lib,seed=1000+sd); F=Fit(E,T,a0); x,v,e=F.profile()
    r=dict(kind=kind,which=which,seed=sd,x=x.round(4).tolist(),e=np.round(e,4).tolist(),v=v)
    Fo=Fit(E,T,a0,fix=dict(hf=0.,hs=0.)); r['Bnohid']=Fo.run()[0][0]; r['Bsame']=Fit(E,T,a0,same=True).run()[0][0]; r['Ba1']=Fit(E,T,a0,fix=dict(ac=1.,aw=1.)).run()[0][0]
    r['t']=time.time()-t; open('mocks.jsonl','a').write(json.dumps(r)+'\n'); print(r,flush=True)
