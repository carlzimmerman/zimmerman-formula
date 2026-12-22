import numpy as np
import shear as sh, model as md
from an import *
H=np.load('halos.npy');o=np.argsort(H[:,0],kind='stable');H=H[o];st=np.searchsorted(H[:,0],np.arange(2*len(O)+1))
rng=np.random.default_rng(9);ra=np.r_[p['raA'],p['raB']];de=np.r_[p['deA'],p['deB']];z=np.r_[p['z'],p['z']];Dl=sh.Dc(z)*1e3/(1+z)
nb=sh.T.query_ball_point(np.c_[ra,de],np.degrees(630/Dl)*1.004,workers=3)
s=sh.s;ND=6;out=np.zeros((ND,2*n,11));TT=np.zeros((ND,2*n,11));simp=np.zeros((2*n,11))
Wd=[simw(G==g) for g in range(3)];Tg=[T(G==g) for g in range(3)]
rf=np.sqrt(edges[:-1]**2/2+edges[1:]**2/2)
draw=np.zeros((ND,n),int)
for g in range(3):
    k=np.where(G==g)[0];draw[:,k]=rng.choice(len(O),p=Wd[g],size=(ND,len(k)))
Em=E['main']
for i in range(2*n):
    j=np.array(nb[i],int);j=j[s[5][j]>z[i]+.2]
    x=np.radians(s[0][j]-ra[i])*sh.cd[j]*Dl[i];y=np.radians(s[1][j]-de[i])*Dl[i];r=np.hypot(x,y);b=np.searchsorted(edges,r,'right')-1;k=(b>=0)&(b<11);j,x,y,r,b=[q[k] for q in (j,x,y,r,b)]
    chl=Dl[i]*(1+z[i]);iS=sh.G4*Dl[i]*(sh.chi[j]-chl)/sh.chi[j]*1e6;w=s[4][j]*iS*iS
    for d in range(ND):
        q=2*draw[d,i%n]+i//n;h=H[st[q]:st[q+1]];a=rng.random()*2*np.pi;hx=h[:,1]*np.cos(a)-h[:,2]*np.sin(a);hy=h[:,1]*np.sin(a)+h[:,2]*np.cos(a)
        dx=x[:,None]-hx;dy=y[:,None]-hy;rho=np.hypot(dx,dy);c2=np.cos(2*(np.arctan2(dy,dx)-np.arctan2(y,x)[:,None]))
        v=(md.dsig(rho,np.broadcast_to(h[:,3],rho.shape),np.broadcast_to(h[:,4],rho.shape),'',0)*c2).sum(1)
        v+=np.interp(np.log(r),np.log(mid),E['star'][q])
        out[d,i]=np.bincount(b,w*v,11);TT[d,i]=Em[q]
    simp[i]=np.bincount(b,w*np.exp(np.interp(np.log(r),np.log(rf),np.log(Tg[G[i%n]]))),11)
fsave=list(FAC);W0=alpha(ALL,retw=True,c=1)[2];FAC[:]=[1,1,1]
zero=Q.copy();zero[0]=0
def al(o):
    P1=P.copy();P1[0]=fold(o[None])[0];return alpha(ALL,P=P1,Q=zero,boost=False,weights=W0)[0]
print('simple plant alpha',al(simp).round(4))
r1=[al(out[d]) for d in range(ND)];r2=[]
for d in range(ND):
    num=den=0
    for g in range(3):
        k=np.where(G==g)[0];kk=np.r_[k,k+n];w=W0[g]
        num+=(w*out[d][kk].sum(0)/P[2][k].sum(0)).sum();den+=(w*TT[d][kk].mean(0)).sum()
    r2.append(num/den)
f=lambda r:(np.round(r,3),'mean',np.mean(r).round(4),'+-',(np.std(r,ddof=1)/ND**.5).round(4))
print('full plant alpha per draw',*f(r1));print('vs drawn halos own model',*f(r2))
print('scatter from halo variety, one draw',np.std(r1,ddof=1).round(3))
