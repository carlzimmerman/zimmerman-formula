import numpy as np
from scipy.spatial import cKDTree
S=np.load('sim.npz');O=S['O'];host=S['host'].copy();up=S['up'];pos=S['pos'];m=S['m'].astype(float);rv=S['r'].astype(float);lms=S['lms']
h=.678;a=.842842;L=250.;ph=a/h*1000
edges=np.geomspace(60,630,12)
g=np.where(host<0)[0];host[g]=g
def cfun(M,mode): return np.full(M.shape,9.) if mode=='c9' else 9*(M/1e12)**-.1
# tables: DS in units of M/(rs^2), as function of x, c
xg=np.geomspace(1e-3,300,500)
def mu(c): return np.log(1+c)-c/(1+c)
def F(x):  # Sigma/(2 rhos rs)
    o=np.empty_like(x);l=x<.9999;u=x>1.0001;e=~l&~u
    y=x[l];o[l]=(1-2/np.sqrt(1-y*y)*np.arctanh(np.sqrt((1-y)/(1+y))))/(y*y-1)
    y=x[u];o[u]=(1-2/np.sqrt(y*y-1)*np.arctan(np.sqrt((y-1)/(1+y))))/(y*y-1);o[e]=1/3;return o
def Gm(x):
    o=np.empty_like(x);l=x<1;y=x[l];o[l]=np.arccosh(1/y)/np.sqrt(1-y*y);y=x[~l];o[~l]=np.arccos(1/y)/np.sqrt(np.maximum(y*y-1,1e-12));return np.log(x/2)+o
DSu=(4*Gm(xg)/xg**2-2*F(xg))/(4*np.pi)    # M/(rs^2 mu(c)) units: rhos rs^3 = M/(4 pi mu)
cg=np.linspace(3.5,14,43);DSt=[]
for c in cg:
    x=np.geomspace(1e-4,300,3000);Sg=np.zeros_like(x);k=x<c
    t=np.linspace(0,1,400)**2;zz=np.sqrt(c*c-x[k]**2)[:,None]*t;rr=np.sqrt(zz**2+x[k][:,None]**2)
    Sg[k]=2*np.trapz(1/(rr*(1+rr)**2),zz,axis=1)
    I=np.concatenate([[0],np.cumsum(np.pi*(x[1:]**2-x[:-1]**2)*(Sg[1:]+Sg[:-1])/2)])+np.pi*x[0]**2*Sg[0]
    DSt.append(np.interp(xg,x,(I/(np.pi*x*x)-Sg)/(4*np.pi)))
DSt=np.array(DSt);dlx=np.log(xg[1]/xg[0])
def dsig(R,M,rvir,mode,trunc):
    """R kpc; returns Msun/pc^2"""
    c=cfun(M,mode);rs=rvir/c;x=np.clip(R/rs,1.001e-3,299);u=np.log(x/xg[0])/dlx;i=np.minimum(u.astype(int),498);f=u-i
    if trunc:
        v=np.clip((c-cg[0])/(cg[1]-cg[0]),0,41.999);j=v.astype(int);e=v-j
        t=(DSt[j,i]*(1-f)+DSt[j,i+1]*f)*(1-e)+(DSt[j+1,i]*(1-f)+DSt[j+1,i+1]*f)*e
    else: t=DSu[i]*(1-f)+DSu[i+1]*f
    return t*M/mu(c)/rs**2/1e6
if __name__=='__main__':
    # self check of a single halo: enclosed mass in projection
    print('check trunc at 10 rvir: ', float(dsig(np.array([3000.]),np.array([1e13]),np.array([300.]),'',1)[0]*np.pi*3000**2*1e6/1e13))
    cen=np.where(up==-1)[0];rng=np.random.default_rng(3)
    nsub=3;fr=(np.arange(nsub)+.5)/nsub
    Rr=np.sqrt(edges[:-1,None]**2+(edges[1:,None]**2-edges[:-1,None]**2)*fr).ravel()
    na=32;per=lambda d:(d+L/2)%L-L/2
    P=len(O);LST=[];  # rows: memberindex, dx,dy (kpc), M, rvir, kind(0 hosts,1 own sub,2 other), and stars
    for ax in range(3):
        pr=[i for i in range(3) if i!=ax];T=cKDTree(pos[cen][:,pr]%L,boxsize=L);k=np.where(O[:,0]==ax)[0]
        for p in k:
            A,B=int(O[p,1]),int(O[p,2]);hs={host[A]:0.,host[B]:0.};subs=[]
            for q in (A,B):
                if host[q]!=q: hs[host[q]]+=min(m[q],.9*m[host[q]]);subs.append(q)
            for s_,q in enumerate((A,B)):
                x0=pos[q][pr];n=cen[T.query_ball_point(x0%L,2000/ph)];n=n[abs(per(pos[n,ax]-pos[q,ax]))*ph<15000]
                n=np.array([y for y in n if y not in hs],int)
                ids=np.concatenate([np.array(list(hs),int),np.array(subs,int),n]).astype(int)
                M=np.concatenate([[m[y]-hs[y] for y in hs],m[subs] if subs else [],m[n]]);kd=np.r_[np.zeros(len(hs)),np.ones(len(subs)),np.full(len(n),2)]
                d=per(pos[ids][:,pr]-x0)*ph
                LST.append(np.c_[np.full(len(ids),2*p+s_),d,M,rv[ids],kd,ids])
    H=np.concatenate(LST);np.save('halos.npy',H);print('halo entries',len(H))
    def run(mode,trunc,kinds=(0,1,2),H=H,Mfac=None):
        Q=H[np.isin(H[:,5],kinds)];out=np.zeros((2*P,len(Rr)))
        for s in range(0,len(Q),5000):
            q=Q[s:s+5000];ph0=rng.random(len(q))[:,None]*2*np.pi/na+2*np.pi*np.arange(na)/na
            for j,R in enumerate(Rr):
                x=R*np.cos(ph0)-q[:,1:2];y=R*np.sin(ph0)-q[:,2:3];rho=np.hypot(x,y)
                cs=np.cos(2*(np.arctan2(y,x)-ph0))
                v=(dsig(rho,np.broadcast_to(q[:,3:4],rho.shape),np.broadcast_to(q[:,4:5],rho.shape),mode,trunc)*cs).mean(1)
                np.add.at(out[:,j],q[:,0].astype(int),v)
        return out.reshape(2*P,11,nsub).mean(2)
    Qs=H.copy();d=np.hypot(Qs[:,1],Qs[:,2]);star=np.zeros((2*P,len(Rr)));
    sg=[]
    for p in range(P):
        for s_,(q,o) in enumerate(((1,2),(2,1))): 
            star[2*p+s_]=(10**lms[int(O[p,q])]+(O[p,3]<Rr)*10**lms[int(O[p,o])])/(np.pi*Rr**2)/1e6
    star=star.reshape(2*P,11,nsub).mean(2)
    ownl=[]
    for p in range(P):
        for s_,(q,o) in enumerate(((1,2),(2,1))):
            for t,dd in ((int(O[p,q]),0.),(int(O[p,o]),O[p,3])): ownl.append([2*p+s_,dd,0,m[t],rv[t],0,t])
    ownl=np.array(ownl)
    D=dict(main=run('',0)+star,trunc=run('',1)+star,c9=run('c9',0)+star,hosts=run('',0,(0,1))+star,own=run('',0,(0,),ownl)+star,star=star)
    np.savez('esd.npz',edges=edges,**D)
    for k in D: print(k,D[k].mean(0).round(2))
