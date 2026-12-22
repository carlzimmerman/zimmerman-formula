"""WFI3 second program, step 1: the sky's 18 numbers. No simulation speed is used here."""
from sp_lib import *
import sys, pickle
from astropy.cosmology import FlatLambdaCDM
C=sys.argv[1]; s=np.load(C+'/sky.npz'); co=FlatLambdaCDM(70,.3); rng=np.random.default_rng(1)
z,m,q,mag=s['z'],s['m'],s['q'],s['mag']; me=(s['flag']==0)|(s['flag']==-1); ra,de=np.radians(s['ra']),np.radians(s['dec'])
U=np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]; AS=np.pi/180/3600
# planted widths
for W in (120,200,350):
    h=np.array([np.histogram(abs(np.r_[rng.normal(0,W,1700),rng.uniform(-1500,1500,300)]),VB)[0] for _ in range(200)],float); r=fit(h)
    print('planted %d on a 15 per cent floor: mean width %.1f, scatter of ln %.3f, floor %.3f'%(W,np.exp(np.nanmean(r[:,0])),r[:,0].std(),r[:,1].mean()))
# crowding and share measured
T=cKDTree(U); 
cf=C+'/crowd.npy'
if os.path.exists(cf): cr=np.load(cf)
else:
    cr=np.concatenate([T.query_ball_point(U[i:i+100000],100*AS,return_length=True) for i in range(0,len(U),100000)])-1; np.save(cf,cr)
TB=np.array([0,10,20,30,40,50,60,70,80,90,100,120,150,200,300,600,1200,2600.]); NB=np.array([0,1,2,3,4,5,7,10,1000])
num=np.zeros((len(TB)-1,len(NB)-1));den=num.copy(); M=np.where(me)[0]
def add(cen,r0,r1):
    for i in range(0,len(cen),50000):
        c=cen[i:i+50000]; l=T.query_ball_point(U[c],r1*AS,return_sorted=False); n=np.array([len(x) for x in l]); j=np.concatenate(l).astype(int); ci=np.repeat(c,n)
        k=j!=ci; j,ci=j[k],ci[k]; th=np.sqrt(((U[j]-U[ci])**2).sum(1))/AS; k=(th>=r0)&(th<r1); j,th=j[k],th[k]
        a=np.digitize(th,TB)-1; b=np.digitize(cr[j],NB)-1; np.add.at(den,(a,b),1); np.add.at(num,(a,b),me[j])
add(rng.choice(M,600000,False),0,200); add(rng.choice(M,60000,False),200,600); add(rng.choice(M,6000,False),600,2600)
with np.errstate(all='ignore'): share=num/den
print('share measured overall %.4f'%me.mean()); print('share by separation (rows, arcsec) and crowding of the companion (columns',NB[:-1],')')
for a in range(len(TB)-1): print('%5d-%5d'%(TB[a],TB[a+1]),np.round(share[a],3),'all %.3f'%(num[a].sum()/den[a].sum()))
share=np.where(den>30,share,(num.sum(1)/den.sum(1))[:,None])
# number per volume for the mass scale, blue share
out={}; mg=np.arange(9.0,12.6,.02)
Tm=cKDTree(U[M]); X=np.where(~me)[0]; Tx=cKDTree(U[X])
tabs={}
for name,z0,z1,mc in SAMPLES:
    V=(co.comoving_volume(z1)-co.comoving_volume(z0)).value*3833/41252.96
    k=me&(z>z0)&(z<=z1); srt=np.sort(m[k]); n=(len(srt)-np.searchsorted(srt,mg,side='right'))/V/me.mean()
    bb=np.arange(9.0,12.01,.1); bs=np.array([np.mean(~q[k&(m>a)&(m<=a+.1)]) if (k&(m>a)&(m<=a+.1)).sum()>20 else np.nan for a in bb]); 
    g=np.isfinite(bs); out[name]=dict(V=V,grid=mg,n=n,bm=bb[g]+.05,bs=bs[g])
    h=np.where(k&(m>10.3)&(m<=11.7))[0]; DA=co.angular_diameter_distance(z[h]).value
    def pairs(tree,ids,rad):
        A=[];B=[];R=[]
        for i in range(0,len(h),20000):
            hh=h[i:i+20000]; l=tree.query_ball_point(U[hh],rad/DA[i:i+20000],return_sorted=False); nn=np.array([len(x) for x in l]); j=ids[np.concatenate(l).astype(int)]; a=np.repeat(np.arange(i,i+len(hh)),nn)
            r=np.sqrt(((U[j]-U[h[a]])**2).sum(1))*DA[a]*1000; dv=(z[j]-z[h[a]])/(1+z[h[a]])*299792.458
            kk=(j!=h[a]); 
            if ids is M: kk&=abs(dv)<1500
            A.append(a[kk]);B.append(j[kk]);R.append(r[kk])
        return np.concatenate(A),np.concatenate(B),np.concatenate(R)
    a,j,R=pairs(Tm,M,1.0); ax,jx,Rx=pairs(Tx,X,.3)
    dv=(z[j]-z[h[a]])/(1+z[h[a]])*299792.458
    for iso in (.15,0.,.3):
        good=np.ones(len(h),bool); good[a[m[j]>m[h[a]]-iso]]=False; good[ax[mag[jx]<mag[h[ax]]]]=False
        k=good[a]&(m[j]>mc); new=np.cumsum(good)-1; hg=h[good]; pi=new[a[k]]
        th=R[k]/1000/DA[a[k]]/AS; c=share[np.digitize(th,TB)-1,np.digitize(cr[j[k]],NB)-1]
        tabs[name,iso]=dict(hm=m[hg],blue=~q[hg],pi=pi,R=R[k],dv=dv[k],w=me.mean()/c,gr=s['gr'][hg])
pickle.dump((out,tabs),open(C+'/sky_tabs.pkl','wb'))
# numbers
def draws(t,nd,seed):
    r=np.random.default_rng(seed); return [np.bincount(r.integers(0,t.n,t.n),minlength=t.n).astype(float) for _ in range(nd)]
res={}
for lab,iso,wt,rin in (('weighted',.15,1,150.),('unweighted',.15,0,150.),('margin0',0.,1,150.),('in100',.15,1,100.),('in200',.15,1,200.)):
    TT=[make_tab(tabs[n[0],iso]['hm'],tabs[n[0],iso]['blue'],tabs[n[0],iso]['pi'],tabs[n[0],iso]['R'],tabs[n[0],iso]['dv'],tabs[n[0],iso]['w'] if wt else np.ones(len(tabs[n[0],iso]['w'])),rin=rin) for n in SAMPLES]
    v=three(TT)[0]; nd=300; D=three(TT,lambda t:draws(t,nd,7+int(t.n)))
    res[lab]=(v,D)
    print('\n==',lab); 
    if lab in('weighted','unweighted'):
        for t,n in zip(TT,SAMPLES):
            o,S_,co_,H_,det=numbers(t,full=True)
            print(n[0],'blue hosts',det[0][0][2][:3].astype(int),'net company',np.round(co_[0][:3],3),'red same mass',np.round(det[0][1][0],3),'speeds blue',np.round(np.exp(S_[0,:3,0])).astype(int),'| red classes company',np.round(co_[0][3:],3),'speeds',np.round(np.exp(S_[0,3:,0])).astype(int))
    e=D.std(0)
    for nm,i in (('speed offset y',0),('place p',9),('ln company ratio',18)): print('%-17s'%nm,' '.join('%+.3f(%.3f)'%(v[i+j],e[i+j]) for j in range(9)))
    Cv,_=cov(D); 
    for nm,i in (('speed',0),('place',9)):
        o=np.ones(9); I=np.linalg.inv(Cv[i:i+9,i:i+9]); print('  weighted mean',nm,'%+.4f +- %.4f'%((o@I@v[i:i+9])/(o@I@o),(o@I@o)**-.5))
pickle.dump(res,open(C+'/sky_num.pkl','wb'))
