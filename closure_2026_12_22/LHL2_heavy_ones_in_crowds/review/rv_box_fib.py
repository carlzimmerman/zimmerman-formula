"""LHL2 review: the box seen by own code. Companion tables (|dv|, ring, class, room, weight) for t 0, .5, 1, 1.5, 2 and four numbers of lost galaxies. Nothing of the lane imported; reads only its um.npz (galaxies, marks, recipe factor)."""
import os,sys,numpy as np
from scipy.spatial import cKDTree
R=os.path.abspath(__file__).split('/closure_')[0]; X=R+'/_external_data/'; O=X+'lhl2_review/'
KS=np.array([60.,100,150,250]);QM=np.array([.32,.55,.75,.92,1.])
L=250.; h=.678; a=1/(1+.1865); a=.842842; Ez=np.sqrt(.307/a**3+.693); kpc=1e3*a/h; Hz=100*Ez*a   # km/s per comoving Mpc/h
RE=np.array([50,100,200,350,400,800.]); TT=(0,.5,1,1.5,2)
def hist(q,miss,nd,seed0=1000,lo=10.6,ntype=0):
    u=np.load(X+'lhl2/um.npz'); s=u['lm']>=lo; P,V,lm,orp,d,f,rel=[u[k][s] for k in ('P','V','lm','orp','d','f','rel')]; host=u['host'][s]
    P=P%L; T=cKDTree(P,boxsize=L); near=T.query_pairs(45.,output_type='ndarray') if False else None
    room=(P//(L/3)).astype(int).clip(0,2)@np.array([1,3,9]); H=np.zeros((len(TT),27,4,4,100)); mv=np.where((orp&(host>=0))[:,None],f[:,None]*rel,0.)
    for n in range(nd):
        g=np.random.default_rng(seed0+n); w=g.normal(size=3); w/=np.linalg.norm(w)
        e1=np.cross(w,[.3,.5,.8]); e1/=np.linalg.norm(e1); e2=np.cross(w,e1)
        keep=g.random(len(P))>miss
        if ntype:   # fibres: two galaxies closer than ntype kpc on the sky and 40 Mpc/h in depth: one of them goes unmeasured in 3 of 10 cases
            tr0=cKDTree(P,boxsize=L); rp0=ntype/kpc
            for c in np.arange(0,39,3.):
                nb=tr0.query_ball_point((P+c*w)%L,np.sqrt(1.5**2+rp0**2)); m=np.array([len(x) for x in nb]); ii=np.repeat(np.arange(len(P)),m); jj=np.concatenate([np.array(x,dtype=int) for x in nb]); D=P[jj]-P[ii]; D-=L*np.round(D/L); zz=D@w; k=(ii!=jj)&((D**2).sum(1)-zz**2<rp0**2)&(zz>max(c-1.5,0))&(zz<c+1.5); ii,jj=ii[k],jj[k]; x=g.random(len(ii)); keep[ii[x<.15]]=False; keep[jj[x>.85]]=False
        if q!='one':
            p=np.zeros(len(P)) if q=='none' else QM[np.searchsorted(KS,d,'right')]*(.5 if q=='half' else 1); keep&=~orp|(g.random(len(P))<p)
        i=np.flatnonzero(keep); Q=P[i]
        # replicate: tile the cube by periodic images so the cylinder of half length 40 is full; pairs by 3D tree in stretched coordinates
        tr=cKDTree(Q,boxsize=L); cen=np.arange(-39,39.1,3.)  # spheres of radius sqrt(1.5^2+rp^2) along the line
        rp=1000/kpc; rad=np.sqrt(1.5**2+rp**2); I=[];J=[]
        for c in cen:
            nb=tr.query_ball_point((Q+c*w)%L,rad); m=np.array([len(x) for x in nb]); ii=np.repeat(np.arange(len(Q)),m); jj=np.concatenate([np.array(x,dtype=int) for x in nb]); D=Q[jj]-Q[ii]; D-=L*np.round(D/L)
            # nearest image fits since 39+ < L/2
            z=D@w; k=(ii!=jj)&(z>=c-1.5)&(z<c+1.5); I.append(ii[k]);J.append(jj[k])
        I=np.concatenate(I);J=np.concatenate(J);D=Q[J]-Q[I];D-=L*np.round(D/L);z=D@w;r=np.sqrt(np.maximum((D**2).sum(1)-z*z,0))*kpc;k=r<1000;I,J,z,r=I[k],J[k],z[k],r[k]
        ge=g.normal(0,15/2**.5,len(Q)); l=lm[i]
        for it,t in enumerate(TT):
            v=(V[i]+t*mv[i])@w+ge; dv=v[J]-v[I]+Hz*z; H[it]+=count(I,J,r,dv,l,room[i],27)
    return H/nd
def count(I,J,r,dv,l,room,nr):
    n=len(l); c=np.abs(dv)<1500; hv=np.zeros(n,bool); hv[I[c&(l[J]>=l[I])]]=True; N=np.bincount(I[c],minlength=n)
    k=~hv[I]&(N[I]>=2)&(l[I]<12)&(l[J]>=l[I]-.5)&(np.abs(dv)<2000)&(r>=50)&(r<800)&~((r>=350)&(r<400)); I,r,dv=I[k],r[k],dv[k]
    ring=np.array([0,1,2,-1,3])[np.searchsorted(RE,r,'right')-1]; cl=np.searchsorted([2,3,5,9],N[I],'right')-1
    H=np.zeros((nr,4,4,100)); np.add.at(H,(room[I],ring,cl,np.minimum(np.abs(dv)//20,99).astype(int)),1); return H
if __name__=='__main__':
    nm,q,miss,nd=sys.argv[1],sys.argv[2],float(sys.argv[3]),int(sys.argv[4]); lo=float(sys.argv[5]) if len(sys.argv)>5 else 10.6; nt=float(sys.argv[6]) if len(sys.argv)>6 else 0
    np.save(O+'box_'+nm+'.npy',hist(q,miss,nd,lo=lo,ntype=nt)); print(nm,'done')
