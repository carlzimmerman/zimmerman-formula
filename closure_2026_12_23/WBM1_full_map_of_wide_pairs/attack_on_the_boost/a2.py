from mock import *
from c1 import close
import a1
from a1 import cos2,job
def jobt(a):
    s,seed,al,tr=a; z=ZZ[s]; sep,v,M,dE=z.obs(seed,full=True,elaw=lin(al,al),trip=tr); q=cos2(z,dE); x=np.log(z.D['sep']/6)
    return [q.mean(),np.polyfit(x,q,1)[0]]
if __name__=="__main__":
    init(); P=mp.get_context("fork").Pool(2)
    B=a1.BI; als=[0.,.5,1.,1.5,2.,3.]; r=np.random.default_rng(2)
    for s in("near","far"):
        # close pairs, noise-free template approx = pool value
        S=close(s); D=derive(S); import t1geom as T; dm=D['dm']-T.geom(S,D)[0]
        a1_,d1,a2_,d2=(np.radians(S[q]) for q in('ra1','dec1','ra2','dec2')); dx=(a2_-a1_+np.pi)%(2*np.pi)-np.pi
        class Q: pass
        w=Q(); w.pa=np.arctan2(dx*np.cos((d1+d2)/2),d2-d1); q=cos2(w,dm)
        for x,y in((.3,.55),(.55,1),(1,2)):
            m=(D['sep']>=x)&(D['sep']<y); print(s,"close %g-%g n=%d A %.3f+-%.3f"%(x,y,m.sum(),q[m].mean(),q[m].std()/m.sum()**.5))
        z=ZZ[s]; q=cos2(z,z.D['dm']); lx=np.log(z.D['sep']/6); p,c=np.polyfit(lx,q,1,cov=True); print(s,"wide: dA/dlns = %.4f+-%.4f (%.1f sd)"%(p[0],c[0,0]**.5,p[0]/c[0,0]**.5))
        for tr in(.179,.46):
            X=[np.mean(P.map(jobt,[(s,5000+k,al,tr) for k in range(8)]),0) for al in(1.,1.35,1.7)]; print("   const alpha 1,1.35,1.7 with hidden share %.2f: slopes"%tr,[round(float(x[1]),4) for x in X],"mean A",[round(float(x[0]),3) for x in X])
        T_=np.array([np.mean(P.map(job,[(s,3000+k,a) for k in range(12)]),0) for a in als]); A=[];e=[];lc=[]
        for x,y in zip(B[:-1],B[1:]): m=(z.D['sep']>=x)&(z.D['sep']<y); A.append(q[m].mean()); e.append(q[m].std()/m.sum()**.5); lc.append(np.log(np.median(z.D['sep'][m])/2)/np.log(15))
        A,e,lc=map(np.array,(A,e,lc)); th=lambda ab: np.array([np.interp(ab[0]+(ab[1]-ab[0])*l,als,T_[:,j]) for j,l in enumerate(lc)])
        ga=np.arange(.2,2.61,.05); chi=np.array([[(((A-th((a,b)))/e)**2).sum() for b in ga] for a in ga]); i=np.unravel_index(chi.argmin(),chi.shape); L=np.exp(-.5*(chi-chi.min())); L/=L.sum()
        cst=min((((A-th((a,a)))/e)**2).sum() for a in ga)
        print(s,"best alpha(2k)=%.2f alpha(30k)=%.2f chi2 %.2f; constant alpha chi2 %.2f"%(ga[i[0]],ga[i[1]],chi.min(),cst))
        pk=r.choice(L.size,24,p=L.ravel()); b=run(P,s,{},n=32); x=run(P,s,dict(elaw=lin(ga[i[0]],ga[i[1]])),n=48); print("  base"); line("  base",b); line("  best e(s)",x)
        sh=[]
        for t in pk: u=np.unravel_index(t,L.shape); w=run(P,s,dict(elaw=lin(ga[u[0]],ga[u[1]])),n=32); sh.append(w[:,:,0].mean(0)-b[:,:,0].mean(0))
        sh=np.array(sh); print("  posterior shift of Newton value",sh.mean(0).round(3),"sd",sh.std(0).round(3),flush=True)
