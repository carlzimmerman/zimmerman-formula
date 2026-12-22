"""SYN16's blind second program (repeat/cover.py, another author) with CLF2's tail: neighbours inside R_3 pull by the law, neighbours further out (to 6 Mpc) by the clock field that their own charge holds up, screened beyond 1/mu_K. Changed only: this line, the output folder, the reading (own alone), the search radius and the lines marked TAIL. usage: cover2.py <SYN14 repeat folder> footing part nparts"""
import sys,time; sys.path.insert(0,sys.argv[1]); from pull import *
from scipy.spatial import cKDTree
from astropy.io import fits
foot,part,npart=sys.argv[2],int(sys.argv[3]),int(sys.argv[4]); lim=int(sys.argv[5]) if len(sys.argv)>5 else 10**9; FR=float(sys.argv[6]) if len(sys.argv)>6 else 1.
ND=24; H0=70.; CL=299792.458; VST={"canonical":668.5e3,"alt":807.9e3}[foot]; GSI=G*MSUN
OUT=os.environ["CLF2_SCRATCH"]
s=np.load(DATA+"/sources.npz"); own,rows,dD,z,Mb,gid,cnt,gz,gc,gM,Rg=(s[k] for k in "own rows dD z Mb gid cnt gz gc gM Rg".split())
ra,de=np.radians(s["ra"]),np.radians(s["dec"]); X=np.stack([np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)],-1)
m=np.load(DATA+"/measurement/measurement/new_w1.npz"); PA=np.radians(np.asarray(fits.open(DATA+"/catalogue/catalogue/warp_match.fits")[1].data["SERSIC_PHI"],float)[m["warp_match_row"][rows]])
np.seterr(all="ignore"); T=cKDTree(X); law=Law(foot,screen=False,nth=12,nph=24); LOS=np.sinh(np.linspace(-7.5,7.5,1201))*0.02
R3=lambda M:0.0527*(np.asarray(M)/1e10)**(1/3)*FR
order=np.argsort(gid,kind="stable"); st=np.searchsorted(gid[order],np.arange(len(cnt)+1)); mem=lambda g:order[st[g]:st[g+1]]
def draw(rng,p,n):
    q=p*np.gradient(LOS); c=np.cumsum(q,1); c/=c[:,-1:]; u=rng.random((len(p),n)); return np.stack([np.interp(u[i],c[i],LOS) for i in range(len(p))])
def field(R,dv): r=np.sqrt(R[:,None]**2+LOS**2+0.01**2); return (1+(r/7)**-1.8)*np.exp(-0.5*((H0*LOS-dv[:,None])/280.)**2)
def group(R,rg): rc=max(0.05,0.25*rg); return (R[:,None]**2+LOS**2+rc**2)**-1.4*(np.abs(LOS)<3*max(rg,0.3))
idx=np.arange(len(own))[part::npart][:lim]; H=np.zeros((len(idx),3,ND,3)); NC=np.zeros((len(idx),3,ND),int); t0=time.time(); RP=6.0; MUS=(0.,2.,6.3); TL=np.zeros((len(idx),ND,3,3)); a0_=A0[foot];   # TAIL
for a,i in enumerate(idx):
    rng=np.random.default_rng([16,i]); o=own[i]; D=dD[i]; e3=X[o]; r0,d0=ra[o],de[o]
    E=np.array([-np.sin(r0),np.cos(r0),0]); N=np.array([-np.sin(d0)*np.cos(r0),-np.sin(d0)*np.sin(r0),np.cos(d0)])
    v=N*np.sin(PA[i])-E*np.cos(PA[i]); u=N*np.cos(PA[i])+E*np.sin(PA[i]); UV=np.stack([u,v],1)
    g=gid[o]; big=cnt[g]>=5; zr=gz[g] if big else z[o]
    j=np.array(T.query_ball_point(e3,RP/D)); gs=np.unique(gid[j]); gs=gs[np.abs(CL*(gz[gs]-zr)/(1+zr))<1500]
    P=[];Ma=[];S=[];Gi=[]                                 # sky place, mass, depths, group
    me=mem(g); me=me[me!=o]; sd=np.zeros(ND)
    if len(me):
        xy=X[me]@UV*D
        if big:
            cxy=gc[g]@UV*D; sd=draw(rng,group(np.array([np.hypot(*cxy)]),Rg[g]),ND)[0]; S.append(draw(rng,group(np.hypot(*(xy-cxy).T),Rg[g]),ND)-sd)
        else: S.append(draw(rng,field(np.hypot(*xy.T),CL*(z[me]-zr)/(1+zr)),ND))
        P.append(xy);Ma.append(Mb[me]);Gi.append(np.full(len(me),g))
    for k in gs[gs!=g]:                                    # other groups: centre depth, then members about it
        q=mem(k); xy=X[q]@UV*D; cxy=gc[k]@UV*D; sg=draw(rng,field(np.array([np.hypot(*cxy)]),np.array([CL*(gz[k]-zr)/(1+zr)])),ND)[0]-sd
        if len(q)==1: dz=np.zeros((1,ND))
        elif len(q)>=5: dz=draw(rng,group(np.hypot(*(xy-cxy).T),Rg[k]),ND)
        else: dz=rng.normal(size=(len(q),ND))*Rg[k]; dz-=dz.mean(0)
        P.append(xy);Ma.append(Mb[q]);S.append(sg+dz);Gi.append(np.full(len(q),k))
    if not P: continue
    P=np.concatenate(P);Ma=np.concatenate(Ma);S=np.concatenate(S);Gi=np.concatenate(Gi); ok=np.hypot(*P.T)>0.005
    r3=R3(Ma); GMt=np.sqrt((GM*Ma/2)**2+GM*Ma*a0_*r3**2)-GM*Ma/2;                # TAIL: G M_tau = r^2 g - G M_b at r3, g the root of g^2/(a0+g) = G M_b/r^2
    r3o=R3(Mb[o]); ug,inv=np.unique(Gi,return_inverse=True); ng=len(ug)
    nm=np.bincount(inv,minlength=ng)+(ug==g); gm=np.bincount(inv,Ma,ng)+(ug==g)*Mb[o]; halo=(nm>=2)&((GSI*gm*A0[foot])**.25<=VST); r3g=R3(gm)
    for k in range(ND):
        q=np.column_stack([P,S[:,k]]); d=np.sqrt((q**2).sum(1)); c1=(d<r3)&ok; c2=c1|((d<r3o)&ok)
        cm=np.stack([np.bincount(inv,Ma*q[:,x],ng) for x in range(3)],1)/gm[:,None]           # the disc itself sits at 0
        inn=halo&(np.linalg.norm(cm,axis=1)<r3g); c3=c2|(ok&inn[inv]&(np.linalg.norm(q-cm[inv],axis=1)<r3g[inv]))
        fa=ok&~c1&(d<6.0)                                                     # TAIL: potential -G M_tau exp(-m d)/d, its gradient by the chain rule
        for im,mm in enumerate(MUS): TL[a,k,im]=((GMt[fa]*np.exp(-mm*d[fa])*(1/d[fa]**2+mm/d[fa]))[:,None]*q[fa]/d[fa][:,None]).sum(0)
        last=None
        for b,c in enumerate((c1,)):
            NC[a,b,k]=c.sum()
            if not c.any(): continue
            if last is not None and (c==last).all(): H[a,b,k]=H[a,b-1,k]; continue
            pos=np.concatenate([[[0,0,0]],q[c]]); M=np.r_[Mb[o],Ma[c]]; ge=(GM*M[1:,None]*pos[1:]/((pos[1:]**2).sum(1)[:,None]+4e-6)**1.5).sum(0); R1=np.sqrt(GM*M[0]/np.linalg.norm(ge))
            H[a,b,k]=law.h(pos,M,M,np.random.default_rng([161,i,k]),np.clip(0.04*R1,5e-4,0.02),12.,dl=0.1); last=c
    if a%200==0: print(a,len(idx),"%.0f s"%(time.time()-t0),flush=True)
assert np.isfinite(H).all(); np.savez(OUT+"/cov2_%s_%d.npz"%(foot,part),idx=idx,h=H,nc=NC,tail=TL); print("done %.0f s"%(time.time()-t0))
