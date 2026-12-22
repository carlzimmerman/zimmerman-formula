# written after the first output was read: what is missing in the test itself
import sys, time
from lib import *
import main
from main import show, sky_run, sim_run, colours, SN
from astropy.io import fits
from scipy.spatial import cKDTree
from sky_build import F
import os
if not os.path.exists('hostw.npz'):
    d=fits.open(F,memmap=True)[1].data; a=np.radians(np.asarray(d['RA'],float)); b=np.radians(np.asarray(d['DEC'],float)); X=np.c_[np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)]
    T=cKDTree(X); cr=T.query_ball_point(X,2*np.sin(np.radians(100/3600)/2),return_length=True)-1; m=_all_meas=np.load('sky_all.npz')['meas']; mag=np.load('sky_all.npz')['mag']
    k=np.minimum(cr,15); mb=np.clip(np.digitize(mag,[17.5,18.5])  ,0,2); out={}
    n=np.zeros((16,3)); q=n.copy(); np.add.at(n,(k,mb),1); np.add.at(q,(k,mb),m); c=q/np.maximum(n,1); np.set_printoptions(precision=3,suppress=True); print('share measured by own crowding (rows 0..15+) and magnitude (<17.5, 17.5-18.5, >18.5)'); print(np.c_[np.arange(16),c])
    g=np.load('sky_pairs.npz')
    for s in SAMP: h=g[s+'_hi']; out[s]=.804/c[k[h],mb[h]]; out[s+'_crowd']=cr[h]
    np.savez('hostw.npz',**out)
HW=np.load('hostw.npz')
def sky_h(rmin=30,rmax=300,col=None,pairw='w1',**kw):
    H=np.zeros((201,9,NB)); N=np.zeros((201,9)); nh=np.zeros(9)
    for sa in SN:
        d=sky(sa,weights=pairw,**kw); hw=HW[sa]; c=d['c'].copy()
        if col is not None: c=np.where(d['q']==col,c,-1)
        pc=c[d['I']]; w=d['w']*hw[d['I']]; k=(d['R']>=rmin)&(d['R']<rmax)&(pc>=0); H+=hists(d['dv'][k],w[k],pc[k],d['I'][k],d['mult'],9)
        q=c>=0; Nh=np.array([np.bincount(c[q],(m*hw)[q],9) for m in d['mult']]); nh+=Nh[0]; N+=company(d['R'],w,pc,d['I'],d['mult'],np.maximum(Nh,1e-9),9)
    s,sh=fitall(H); return dict(y=np.log(s),N=N,nh=nh,sh=sh[0],np=H[0].sum(1))
def mean_w(name,y): pass
which=sys.argv[1]; t0=time.time()
if which=='h':
    S=Sim(2720); M=S.mult(40); b=sim_run(S,M); sk=sky_run(); 
    show('hosts weighted for their own chance of being measured (crowding, magnitude)',sky_h(),b)
    show('same, no pair weights',sky_h(pairw=None),b,False)
    for r in ((30,150),(150,300)): show(f'same with both weights, {r}',sky_h(*r),sim_run(S,M,*r),False)
    # thin out companions near ALL hosts, by the all-galaxy shares, three ways, read in three apertures
    A=sk['A'][0]/b['A'][0]; print('\nshares sky/simulation, all hosts, annuli 30-60-100-150-250-500'); print(np.round(A,3))
    for how in ('random','most stripped first','slowest first (|dv| on the sky)'):
        keep={}
        for si,sa in enumerate(SN):
            d=S.data[sa]; an=np.digitize(d['R'],ANN)-1; k=(an>=0)&(an<5)&(d['r3']<1000); p=np.ones(len(an)); p[k]=np.clip(A[d['c'][k],an[k]],0,1); rng=np.random.default_rng(5+si); u=rng.random(len(p))
            if how!='random':
                x=S.strip[d['J']] if 'stripped' in how else np.abs(d['dv'])
                for c in range(3*si,3*si+3):
                    for a in range(5):
                        q=np.where(k&(d['c']==c)&(an==a))[0]; o=q[np.argsort(-x[q]+1e-7*rng.normal(size=len(q)))]; u[o]=(np.arange(len(o))+.5)/max(len(o),1)
            keep[sa]=u<=p
        for r in ((30,300),(30,150),(150,300)): show(f'simulation against itself, companions removed: {how}; read at {r}',sim_run(S,M,*r,keep=keep),sim_run(S,M,*r),False)
if which=='r':
    # everything put right that can be put right
    for area in (2720,2600,3000):
        for sc in (0.,.2):
            S=Sim(area,seeds=(1,2),hubble=True,scat=sc,file='sim_pairs_lo.npz',hostmin=9.85)
            for sa in SN: d=S.data[sa]; d['dv']=d['dv']+np.random.default_rng(3).normal(0,21.,len(d['dv'])).astype('f4')
            show(f'area {area}: hosts and pairs weighted, H0 = 70 observer, 15 km/s errors, extra star-mass scatter {sc}',sky_h(),sim_run(S,S.mult(40)),area==2720)
if which=='s':
    # red and blue apart: star-mass scatter, and host weights
    sb=sky_run(col=False); sr=sky_run(col=True); hb=sky_h(col=False); hr=sky_h(col=True)
    for sc in (0.,.2):
        S=Sim(2720,seeds=(1,2),scat=sc,file='sim_pairs_lo.npz',hostmin=9.85); M=S.mult(40)
        for how,m in (('link',.45),('sfr',0)):
            C=colours(S,how,m); a=sim_run(S,M,colour=C,want=1); b=sim_run(S,M,colour=C,want=0)
            print('\nscatter',sc,how,m,'ln company blue/red sky',np.round(np.log(sb['N'][0]/sr['N'][0]),2),'sim',np.round(np.log(a['N'][0]/b['N'][0]),2))
            show(f'blue, scatter {sc}, {how} {m}',sb,a,False); show(f'red, scatter {sc}, {how} {m}',sr,b,False)
            if sc==0: show(f'blue, hosts weighted, {how} {m}',hb,a,False); show(f'red, hosts weighted, {how} {m}',hr,b,False)
print('time',time.time()-t0)
