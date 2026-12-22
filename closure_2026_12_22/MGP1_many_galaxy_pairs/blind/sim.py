import numpy as np
from scipy.spatial import cKDTree
from astropy.cosmology import FlatLambdaCDM
L=250.;h=.678;a=.842842;H=100*h*np.sqrt(.307/a**3+.693);PH=a/h  # cMpc/h -> phys Mpc
def match():
    d=np.load('desi.npz');c=FlatLambdaCDM(70,.3);fl=d['Z_ASSIGNED_FLAG'];z=d['Z']
    k=((fl==0)|(fl==-1))&(z>.02)&(z<.13);f=((fl==0)|(fl==-1)).mean()
    V=3833*(np.pi/180)**2/3*(c.comoving_distance(.13).value**3-c.comoving_distance(.02).value**3)
    lm=np.sort(d['LOGMSTAR'][k].astype(float))[::-1]; n=np.arange(1,len(lm)+1)/V/f
    s=np.load('sim.npy'); o=np.argsort(-s['obs_sm'],kind='stable'); ns=np.arange(1,len(s)+1)/(L/h)**3
    out=np.empty(len(s)); out[o]=np.interp(ns,n,lm,left=lm[0],right=-9)
    return s,out
def load():
    s,lm=match(); k=lm>9.95; s=s[k];lm=lm[k]
    pos=np.mod(s['pos'][:,:3].astype(float),L);pos[pos>=L]=0
    return s,lm,pos,s['pos'][:,3:].astype(float)
def wrap(x): return x-L*np.round(x/L)
def sim_pairs(third=.4,vcut=1000.,seed=1,fun=.196,err=15.):
    s,lm,pos,vel=load(); rng=np.random.default_rng(seed); O=[]
    for ax in range(3):
        o=[i for i in range(3) if i!=ax]; P=pos[:,o]; sz=vel[:,ax]+H*PH*pos[:,ax]; W=H*PH*L
        dvf=lambda i,j:(sz[i]-sz[j])-W*np.round((sz[i]-sz[j])/W)
        meas=rng.random(len(s))>fun; e=rng.normal(size=len(s))*err/np.sqrt(2)
        p=np.where(meas&(lm>=10.6)&(lm<=11.4))[0]
        pr=cKDTree(P[p],boxsize=L).query_pairs(.5/PH,output_type='ndarray'); i,j=p[pr[:,0]],p[pr[:,1]]
        R=np.hypot(*wrap(P[i]-P[j]).T)*PH*1e3; dv=dvf(i,j)+e[i]-e[j]
        k=(R>=50)&(R<500)&(abs(dv)<vcut)&(abs(lm[i]-lm[j])<=.5); i,j,R,dv=i[k],j[k],R[k],dv[k]
        M=np.where(meas)[0];U=np.where(~meas)[0];tm=cKDTree(P[M],boxsize=L);tu=cKDTree(P[U],boxsize=L)
        lo=np.minimum(lm[i],lm[j]); ok=np.ones(len(i),bool)
        for g in (i,j):
            n1=tm.query_ball_point(P[g],1/PH);n3=tu.query_ball_point(P[g],.3/PH)
            for q in range(len(i)):
                n=M[n1[q]]; n=n[(n!=i[q])&(n!=j[q])&(lm[n]>lo[q]-third)]
                if len(n) and np.any(abs(dvf(n,g[q]))<1500): ok[q]=False;continue
                if np.any(lm[U[n3[q]]]>=lo[q]): ok[q]=False
        print('axis',ax,len(i),ok.sum(),flush=True)
        i,j,R,dv=i[ok],j[ok],R[ok],dv[ok]
        d3=np.linalg.norm(wrap(pos[i]-pos[j]),axis=1)*PH
        O.append(np.c_[R,dv,np.log10(10**lm[i]+10**lm[j]),lm[i],lm[j],d3,i,j,np.full(len(i),ax)])
    return np.concatenate(O)
if __name__=='__main__':
    s,lm,pos,vel=load();print('N',len(s),'match shift',[(x,np.round(np.median((np.log10(s['obs_sm'])-lm)[abs(lm-x)<.05]),3)) for x in (10.2,10.6,11,11.4)])
    for n,k in {'main':{},'main2':dict(seed=2),'v1500':dict(vcut=1500.),'t06':dict(third=.6)}.items():
        o=sim_pairs(**k);np.save('sp_%s.npy'%n,o);print(n,len(o),np.histogram(o[:,0],[50,100,200,350,500])[0]/3)
        for r in range(4):
            q=(o[:,0]>=[50,100,200,350][r])&(o[:,0]<[100,200,350,500][r]);print('   true d<1,<2,<4 Mpc',[(o[q,5]<x).mean().round(2) for x in (.5,1,2,4)])
