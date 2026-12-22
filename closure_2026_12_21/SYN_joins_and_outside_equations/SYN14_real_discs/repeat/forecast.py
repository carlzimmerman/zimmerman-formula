"""dA of every disc from its real neighbours. usage: forecast.py footing part nparts ndraw [limit]"""
from pull import *; import sys,time
from scipy.spatial import cKDTree
from astropy.io import fits
foot,part,npart,ND=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]); lim=int(sys.argv[5]) if len(sys.argv)>5 else 10**9
OUT=os.environ["SYN14R_OUT"]; H0=70.; CL=299792.458
s=np.load(DATA+"/sources.npz"); own,rows,dD,z,Mb,gid,cnt,gz,gc,gM,Rg=(s[k] for k in "own rows dD z Mb gid cnt gz gc gM Rg".split())
ra,de=np.radians(s["ra"]),np.radians(s["dec"]); X=np.stack([np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)],-1)
m=np.load(DATA+"/measurement/measurement/new_w1.npz"); PA=np.radians(np.asarray(fits.open(DATA+"/catalogue/catalogue/warp_match.fits")[1].data["SERSIC_PHI"],float)[m["warp_match_row"][rows]])
np.seterr(all="ignore"); T=cKDTree(X); law=Law(foot,nth=12,nph=24); LOS=np.sinh(np.linspace(-7.5,7.5,601))*0.02
def draw(rng,p,n):
    """n draws from each row of p, sampled on the LOS grid"""
    q=p*np.gradient(LOS); c=np.cumsum(q,1); c/=c[:,-1:]; u=rng.random((len(p),n)); k=np.arange(601)
    return np.stack([np.interp(u[i],c[i],LOS) for i in range(len(p))]) if len(p) else np.zeros((0,n))
def field(R,dv): 
    r=np.sqrt(R[:,None]**2+LOS**2+0.01**2)
    return (1+(r/7)**-1.8)*np.exp(-0.5*((H0*LOS-dv[:,None])/280.)**2)
def group(R,rg):
    rc=max(0.05,0.25*rg); return (R[:,None]**2+LOS**2+rc**2)**-1.4*(np.abs(LOS)<3*max(rg,0.3))
idx=np.arange(3968)[part::npart][:lim]; res=np.zeros((len(idx),ND,3)); nn=np.zeros(len(idx),int); t0=time.time()
for a,i in enumerate(idx):
    rng=np.random.default_rng([14,i]); o=own[i]; D=dD[i]; e3=X[o]; r0,d0=ra[o],de[o]
    E=np.array([-np.sin(r0),np.cos(r0),0]); N=np.array([-np.sin(d0)*np.cos(r0),-np.sin(d0)*np.sin(r0),np.cos(d0)])
    v=N*np.sin(PA[i])-E*np.cos(PA[i]); u=N*np.cos(PA[i])+E*np.sin(PA[i])
    g=gid[o]; big=cnt[g]>=5; zr=gz[g] if big else z[o]
    j=np.array(T.query_ball_point(e3,5/D)); xy=np.stack([X[j]@u,X[j]@v],-1)*D; R=np.hypot(*xy.T)
    ing=gid[j]==g; dvg=CL*(np.where(ing,zr,gz[gid[j]])-zr)/(1+zr)
    keep=(j!=o)&(R>0.005)&(np.abs(dvg)<1500); j,xy,R,ing=j[keep],xy[keep],R[keep],ing[keep]
    P=[];Ma=[];S=[]                                # positions on the sky, masses, depths[n,ND]
    if ing.any():
        if big:
            cxy=np.array([gc[g]@u,gc[g]@v])*D; sd=draw(rng,group(np.array([np.hypot(*cxy)]),Rg[g]),ND)[0]
            S.append(draw(rng,group(np.hypot(*(xy[ing]-cxy).T),Rg[g]),ND)-sd)
        else: sd=np.zeros(ND); S.append(draw(rng,field(R[ing],CL*(z[j[ing]]-zr)/(1+zr)),ND))
        P.append(xy[ing]); Ma.append(Mb[j[ing]])
    else: sd=np.zeros(ND)
    f=~ing
    if f.any():
        ug,inv=np.unique(gid[j[f]],return_inverse=True); cg=np.stack([gc[ug]@u,gc[ug]@v],-1)*D; Rc=np.hypot(*cg.T)
        sg=draw(rng,field(Rc,CL*(gz[ug]-zr)/(1+zr)),ND)-sd
        far=(Rc>3*Rg[ug]+0.3)|(cnt[ug]==1); P.append(cg[far]); Ma.append(gM[ug][far]); S.append(sg[far])
        nr=~far[inv]
        if nr.any(): P.append(xy[f][nr]); Ma.append(Mb[j[f]][nr]); S.append(sg[inv[nr]]+rng.normal(size=(nr.sum(),ND))*Rg[ug][inv[nr]][:,None])
    if not P: continue
    P=np.concatenate([[[0,0]]]+P); Ma=np.concatenate([[Mb[o]]]+Ma); S=np.concatenate([np.zeros((1,ND))]+S); nn[a]=len(Ma)-1
    for k in range(ND):
        q=np.column_stack([P,S[:,k]]); near=(np.abs(q[:,2])<13); q=q[near]; M=Ma[near]
        if len(M)<2: continue
        d2=((q[:,None]-q[None])**2).sum(-1); Ml=(M/(1+(d2/1.5**2)**2)).sum(1)
        ge=(GM*M[1:,None]*q[1:]/((q[1:]**2).sum(1)[:,None]+4e-6)**1.5).sum(0); R1=np.sqrt(GM*M[0]/np.linalg.norm(ge))
        res[a,k]=law.h(q,M,Ml,rng,np.clip(0.04*R1,5e-4,0.02),8.,dl=0.1)
    if a%100==0: print(a,len(idx),"%.0f s"%(time.time()-t0),flush=True)
np.savez(OUT+"/dA%s_%s_%d.npz"%("" if NREACH==8 else "_n%d"%NREACH,foot,part),idx=idx,h=res,nn=nn)     # columns: along u (major axis), along v, line of sight
print("done %.0f s"%(time.time()-t0))
assert np.isfinite(res).all()
