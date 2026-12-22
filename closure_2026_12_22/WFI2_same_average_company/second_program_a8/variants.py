# item 3: how f depends on star mass, and rows. Area 2720.
import sys, time, pickle
from lib import *
from main import show, sky_run, sim_run, SN
t0=time.time(); area=2720
which=sys.argv[1]
def gsky(edges,rmin=30,rmax=300,pw=False,**kw):
    nb=len(edges)-1; nc=3*nb; H=np.zeros((201,nc,NB))
    for sa in SN:
        d=sky(sa,edges=edges,**kw); pc=d['c'][d['I']]; k=(d['R']>=rmin)&(d['R']<rmax)&(pc>=0); w=d['w'][k]; I=d['I'][k]
        if pw: w=w/np.bincount(I,w)[I]
        H+=hists(d['dv'][k],w,pc[k],I,d['mult'],nc)
    return np.log(fitall(H)[0]),H[0].sum(1)
def gsim(S,M,rmin=30,rmax=300,pw=False,verr=0):
    nc=3*(len(S.edges)-1); H=np.zeros((len(M),nc,NB))
    for sa in SN:
        d=S.data[sa]; k=(d['R']>=rmin)&(d['R']<rmax)&(d['c']>=0); I=d['I'][k]; w=np.ones(k.sum()); dv=d['dv'][k]
        if pw: u=d['run'][k].astype('i8')*S.n+I; _,iv=np.unique(u,return_inverse=True); w=1/np.bincount(iv)[iv]
        if verr: dv=dv+np.random.default_rng(3).normal(0,verr,len(dv))
        H+=hists(dv,w,d['c'][k],I,M,nc)
    return np.log(fitall(H)[0]),H[0].sum(1)
if which=='a':
    S=Sim(area); M=S.mult(40); sk=sky_run(); b=sim_run(S,M); show('base',sk,b,False)
    show('no weights for missed neighbours',sky_run(weights=None),b,False)
    show('weights by the crowding of the host',sky_run(weights='w2'),b,False)
    show('weights measured round measured galaxies only',sky_run(weights='w3'),b,False)
    for r in ((30,150),(150,300)): show(f'companions {r[0]}-{r[1]} kpc',sky_run(*r),sim_run(S,M,*r),False)
    # same star-mass distribution inside every class: simulated hosts weighted to the sky's histogram, 0.02 dex
    hw={}; e=np.arange(10.6,11.7001,.02)
    for sa in SN:
        d=sky(sa,B=0); hs=np.histogram(d['lm'][d['c']>=0],e)[0]; x=S.data[sa]; hm=np.histogram(S.lmD[sa][x['hid']],e)[0]; r=hs/np.maximum(hm,1)
        print(sa,'mean star mass of hosts by class: sky',[round(d['lm'][d['c']%3==i][d['c'][d['c']%3==i]>=0].mean(),4) for i in range(3)],'sim',[round(float(S.lmD[sa][x['hid']][x['hc']%3==i].mean()),4) for i in range(3)])
        hw[sa]=(lambda r:lambda L:r[np.clip(((L-10.6)/.02).astype(int),0,len(r)-1)])(r)
    show('simulated hosts weighted to the sky star-mass distribution (0.02 dex)',sk,sim_run(S,M,hw=hw),False)
    ys,_=gsky(MB,pw=True); y2,_=gsim(S,M,pw=True); show('every host one vote (pairs weighted 1/N of the host)',dict(y=ys),dict(y=y2),False)
    y2,_=gsim(S,M,verr=21.); show('simulation with 15 km/s redshift errors per galaxy',sk,dict(y=y2),False)
    show('sky hosts with >=95% of the 1 Mpc circle covered',sky_run(cover=.95),b,False)
    show('sky hosts with full cover',sky_run(cover=.999),b,False)
    show('lower half of every redshift range',sky_run(zr=dict(near=(.02,.065),far=(.09,.125),deep=(.15,.178))),b,False)
    show('upper half of every redshift range',sky_run(zr=dict(near=(.065,.09),far=(.125,.15),deep=(.178,.2))),b,False)
if which=='b':
    sk=sky_run()
    for mar in (0.,.3):
        S=Sim(area,margin=mar,seeds=(1,2)); show(f'isolation margin {mar}',sky_run(margin=mar),sim_run(S,S.mult(40)),mar==0)
    ed=np.round(np.arange(10.6,11.701,.1),2); S=Sim(area,edges=ed); M=S.mult(40); a,na=gsky(ed); b,nb=gsim(S,M); nb_=11
    print('\nnarrow host bins 0.1 dex: f by bin (rows samples)'); np.set_printoptions(precision=3,suppress=True,linewidth=170)
    se=np.sqrt(a[1:].var(0)+b[1:].var(0)); print(ed[:-1]); print(np.exp(2*(a[0]-b[0])).reshape(3,11)); print('err'); print((2*se*np.exp(2*(a[0]-b[0]))).reshape(3,11))
    G=np.zeros((9,33)); big=np.digitize(ed[:-1]+.05,MB)-1
    for s in range(3):
        for i in range(3):
            q=s*11+np.where(big==i)[0]; G[3*s+i,q]=na[q]/na[q].sum()
    show('narrow host bins (0.1 dex), averaged into the nine classes by sky pairs',dict(y=a@G.T),dict(y=b@G.T),False)
    S=Sim(area,hubble=True,seeds=(1,2)); show('simulated box seen by an observer with H0 = 70 (distances and volume)',sk,sim_run(S,S.mult(40)),False)
    S=Sim(area,bright=.15,seeds=(1,2)); show('brightness of unmeasured targets scatters by 0.15 dex round star mass',sk,sim_run(S,S.mult(40)),False)
if which=='c':
    sk=sky_run(); 
    for s in (0.,.05,.1,.15,.2,.25):
        S=Sim(area,seeds=(1,2),scat=s,file='sim_pairs_lo.npz',hostmin=9.85); b=sim_run(S,S.mult(40)); show(f'extra star-mass scatter in the simulation {s} dex, then matched by number again',sk,b,s in (0.,.15,.2))
if which=='d':
    # controls: made-up skies of the real size cut from the simulation, f=1 and f=1.2
    S=Sim(area); M=S.mult(40); b=sim_run(S,M); S2=Sim(area,seeds=(21,22)); rng=np.random.default_rng(8); sk=sky_run(); C=np.cov(sk['y'][1:].T)+np.cov(b['y'][1:].T); W=np.linalg.inv(C); wt=W.sum(0)/W.sum()
    for ft in (1.,1.2):
        out=[]
        for k in range(100):
            H=np.zeros((9,NB))
            for sa in SN:
                d=S2.data[sa]; nh=len(d['hid']); 
                for c in np.unique(d['hc']):
                    q=np.where(d['hc']==c)[0]; q=rng.choice(q,int(sk['nh'][c]),replace=len(q)<sk['nh'][c]); key=np.zeros((S2.nrun,S.n),'f4'); np.add.at(key,(d['hrun'][q],d['hid'][q]),1)
                    w=key[d['run'],d['I']]; r=(w>0)&(d['R']<300); dv=d['dv'][r]*np.where(d['r3'][r]<1000,np.sqrt(ft),1); H[c]+=np.histogram(np.abs(dv),ED,weights=w[r])[0]
            out.append(np.log(fit(H)[0])-b['y'][0])
        out=np.array(out); m=out@wt; print(f'made-up skies, true f {ft}: f_all mean {np.exp(2*m).mean():.3f} scatter {np.exp(2*m).std():.3f}; chi2 mean',np.mean([(o-x)@W@(o-x) for o,x in zip(out,m)]),'by class',np.exp(2*out.mean(0)).round(3),flush=True)
print('time',time.time()-t0)
