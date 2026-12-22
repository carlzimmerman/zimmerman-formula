import numpy as np, sys
import an, model as md
from an import *
from pairs import Dc,R as RP
from scipy.spatial import cKDTree
z_=np.load(RP+'fsk1/sky.npz');U=np.unpackbits(z_['U'])[:12500*1400].reshape(12500,1400).astype(bool)
u=lambda ra,de:U[np.floor((ra-120)*100).astype(int),np.floor((de+7)*100).astype(int)]
OK=u(p['raA'],p['deA'])&u(p['raB'],p['deB'])
S0=sm;pos=S0['pos'];m=S0['m'].astype(float);rv=S0['r'].astype(float);up=S0['up'];lms0=S0['lms'];host=S0['host'].copy();k=host<0;host[k]=np.where(k)[0]
a=.842842;h=.678;L=250.;ph=a/h*1000;H=100*np.sqrt(.307/a**3+.693);per=lambda d:(d+L/2)%L-L/2
nsub=2;fr=(np.arange(nsub)+.5)/nsub;Rr=np.sqrt(edges[:-1,None]**2+(edges[1:,None]**2-edges[:-1,None]**2)*fr).ravel()
def select(lms,det=None,fun=.196,seed=1,third=.4,unm=True):
    rng=np.random.default_rng(seed);out=[]
    for ax in range(3):
        pr=[i for i in range(3) if i!=ax];xy=pos[:,pr]%L;s=(pos[:,ax]+pos[:,3+ax]/(a*H))%L
        un=rng.random(len(m))<fun;see=np.ones(len(m),bool) if det is None else rng.random(len(m))<det(lms)
        G_=np.where(~un&see&(lms>10.0))[0];T_=cKDTree(xy[G_],boxsize=L);C=np.where(~un&see&(lms>=10.6)&(lms<=11.4))[0]
        q=cKDTree(xy[C],boxsize=L).query_pairs(500/ph,output_type='ndarray');A,B=C[q[:,0]],C[q[:,1]]
        dv=per(s[A]-s[B])*a*H+rng.normal(0,15,len(A));Rp=np.hypot(*(per(xy[A]-xy[B]).T))*ph
        k=(abs(dv)<1000)&(Rp>50)&(abs(lms[A]-lms[B])<=.5);A,B,dv,Rp=A[k],B[k],dv[k],Rp[k];good=np.ones(len(A),bool)
        V=np.where(un&see&(lms>10.5))[0];TU=cKDTree(xy[V],boxsize=L);lo=np.minimum(lms[A],lms[B])
        for M in (A,B):
            for kind,(tr,ids,rad) in enumerate(((T_,G_,1000),(TU,V,300))):
                if kind and not unm: continue
                nb=tr.query_ball_point(xy[M],rad/ph);rr=np.repeat(np.arange(len(M)),[len(x) for x in nb]);nn=ids[np.concatenate(nb).astype(int)]
                bad=(nn!=A[rr])&(nn!=B[rr])&(lms[nn]>lo[rr]-third)&(abs(per(s[nn]-s[M][rr])*a*H)<1500) if kind==0 else lms[nn]>=lo[rr]
                good[rr[bad]]=0
        out.append(np.c_[np.full(good.sum(),ax),A[good],B[good],Rp[good],dv[good]])
    return np.concatenate(out)
def esd(O,lms):
    P_=len(O);out=np.zeros((2*P_,len(Rr)));na=32
    rows=[]
    for i in range(P_):
        ax,A,B=int(O[i,0]),int(O[i,1]),int(O[i,2]);pr=[j for j in range(3) if j!=ax];hs={host[A]:0.,host[B]:0.};subs=[]
        for q in (A,B):
            if host[q]!=q: hs[host[q]]+=min(m[q],.9*m[host[q]]);subs.append(q)
        for s_,q in enumerate((A,B)):
            for y in hs: rows.append((2*i+s_,*(per(pos[y][pr]-pos[q][pr])*ph),max(m[y]-hs[y],.05*m[y]),rv[y]))
            for y in subs: rows.append((2*i+s_,*(per(pos[y][pr]-pos[q][pr])*ph),m[y],rv[y]))
    Q_=np.array(rows);p0=np.random.default_rng(3).random(len(Q_))[:,None]*2*np.pi/na+2*np.pi*np.arange(na)/na
    for j,R in enumerate(Rr):
        x=R*np.cos(p0)-Q_[:,1:2];y=R*np.sin(p0)-Q_[:,2:3];rho=np.hypot(x,y)
        v=(md.dsig(rho,np.broadcast_to(Q_[:,3:4],rho.shape),np.broadcast_to(Q_[:,4:5],rho.shape),'',0)*np.cos(2*(np.arctan2(y,x)-p0))).mean(1)
        out[:,j]=np.bincount(Q_[:,0].astype(int),v,2*P_)
    A,B=O[:,1].astype(int),O[:,2].astype(int);mA,mB=10**lms[A],10**lms[B]
    st=np.zeros_like(out);st[0::2]=(mA[:,None]+(O[:,3:4]<Rr)*mB[:,None])/(np.pi*Rr**2)/1e6;st[1::2]=(mB[:,None]+(O[:,3:4]<Rr)*mA[:,None])/(np.pi*Rr**2)/1e6
    return (out+st).reshape(2*P_,11,nsub).mean(2)
def setm(O,lms,keep=None,dvw=None):
    e=esd(O,lms);A,B=O[:,1].astype(int),O[:,2].astype(int)
    an.O=O;an.cs=cell(O[:,3],np.log10(10**lms[A]+10**lms[B]));an.E={'main':e}
    return e
def rep(nm,groups=((0,1,2),(0,),(1,),(2,))):
    print('%-44s sim pairs %5d same host %.2f  alpha all/near/mid/far'%(nm,len(an.O),(host[an.O[:,1].astype(int)]==host[an.O[:,2].astype(int)]).mean()),*[np.round(alpha(OK,groups=g)[0],3) for g in groups],flush=True)
if __name__=='__main__':
    O1=select(lms0);setm(O1,lms0);rep('baseline (fast code)')
    # dv distribution
    for lo,hi in ((0,150),(150,300),(300,600),(600,1000)):
        f=lambda d:((abs(d)>=lo)&(abs(d)<hi))
        w=simw(OK);print('share |dv| %d-%d: DESI near %.3f mid %.3f far %.3f  sim %.3f'%(lo,hi,*[f(p['dv'][OK&(G==g)]).mean() for g in range(3)],(w*f(O1[:,4])).sum()))
    for lo,hi in ((0,200),(200,1000)):
        k=(abs(O1[:,4])>=lo)&(abs(O1[:,4])<hi);o=O1[k];setm(o,lms0);s_=OK&(abs(p['dv'])>=lo)&(abs(p['dv'])<hi);a_,e_=alpha(s_)
        print('  dv %d-%d: n DESI %d alpha %.3f +- %.3f, model at rings 1,6,11:'%(lo,hi,s_.sum(),a_,e_),T(s_)[[0,5,10]].round(1))
    for sd in (2,3): setm(select(lms0,seed=sd),lms0);rep('other random draw %d'%sd)
    for d in (-.1,.1): setm(select(lms0+d),lms0+d);rep('star mass scale of sim %+.1f dex'%d)
    rng=np.random.default_rng(4);l=lms0+rng.normal(0,.1,len(m)).astype('f4');so=np.argsort(-l);l2=np.empty_like(l);l2[so]=np.sort(lms0)[::-1];setm(select(l2),l2);rep('0.1 dex more scatter, same numbers')
    setm(select(lms0,third=.6),lms0);rep('third-galaxy line 0.6 in sim only');setm(select(lms0,third=.2),lms0);rep('third-galaxy line 0.2 in sim only')
    setm(select(lms0,unm=False),lms0);rep('no unmeasured-target rule in sim')
    # flux limit: detection share from DESI number densities, far and mid
    from astropy.io import fits
    t=fits.open(RP+'desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits')[1].data;zz=np.array(t['Z']).astype(float);fl=np.array(t['Z_ASSIGNED_FLAG']);lm=np.load(RP+'mss1_blind/lm_cor.npy');g_=(fl==0)|(fl==-1)
    b=np.arange(10,11.61,.1);nd=[]
    for lo,hi in ((.02,.13),(.13,.2),(.2,.25),(.25,.3)): nd.append(np.histogram(lm[g_&(zz>lo)&(zz<hi)],b)[0]/(Dc(hi)**3-Dc(lo)**3))
    for i,nm in ((1,'mid'),(2,'z .20-.25'),(3,'z .25-.30')):
        r=nd[i]/nd[0];print('number density against near,',nm,'from 10.0 by 0.1:',r.round(2))
        det=lambda x,r=np.clip(r,0,1):np.interp(x,b[:-1]+.05,r);setm(select(lms0,det=det),lms0);rep('flux limit of '+nm+' in sim')
