# Lead's own check of SYN13's deciding numbers. Another stack (KSY1's per-lens sums, random points subtracted), own masks for the sample, own level fit, own chi2, own neighbour excess. python3 -B check13.py [MUTATE]
import os,sys
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
import numpy as np; np.seterr(all='ignore')      # this Mac's matmul raises false warnings; the chi2 checks below would catch a real nan
from astropy.io import fits
from astropy.cosmology import FlatLambdaCDM
MUT='MUTATE' in sys.argv; here=os.path.dirname(os.path.abspath(__file__)); repo=os.path.abspath(os.path.join(here,*['..']*4)); D=os.path.join(repo,'real_research','data','lensing_rar'); X=os.path.join(repo,'_external_data','syn13'); bad=[]
def ck(n,ok,t): print('PASS' if ok else 'FAIL',n+':',t); bad.extend([] if ok else [n])
L=np.load(os.path.join(D,'lr_lenses.npz')); S=np.load(os.path.join(D,'ksy1_perlens_R.npz')); K=np.load(os.path.join(X,'masks.npz')); leak=np.load(os.path.join(repo,'_external_data','gap1','lr_lenses_missed_neighbour.npy')).astype(bool)
ck('clean list = lenses without a missed neighbour',(K['clean']==~leak).all(),f"{K['clean'].sum()} kept, sham {K['sham'].sum()}")
b=np.digitize(L['logM'],[8.5,10.3,10.6,10.8,11.0])-1; R=np.sqrt(S['R_edges'][1:]*S['R_edges'][:-1]); inn=(R>=.08)&(R<=.45); g1=(R>=.5)&(R<=1.1); g3=(R>=1.3)&(R<=2.7); NP=int(S['patch'].max())+1; KG=float(S['KG2SUN'])
def reps(m):
    o=np.zeros((NP+1,4,15)); rx=S['ridx']
    for k in range(4):
        i=np.flatnonzero(m&(b==k)); j=np.flatnonzero(b==k)               # signal: this list; randoms: all of the mass bin (same for every list)
        f=lambda a,p,ix: np.array([np.bincount(p[ix],weights=a[ix,c],minlength=NP) for c in range(15)]).T
        G,W=f(S['WGt'],S['patch'],i),f(S['WW'],S['patch'],i); r=(S['RWGt'][j].sum(0)/S['RWW'][j].sum(0))
        o[0,k]=G.sum(0)/W.sum(0)-r; o[1:,k]=(G.sum(0)-G)/(W.sum(0)-W)-r
    return o*KG
P={q:reps(K[q] if q!='all' else np.ones(len(b),bool)) for q in ('all','clean','sham')}
if MUT: P['clean'][:,:,~inn]*=.5
V={q:((NP-1)/NP*((P[q][1:]-P[q][1:].mean(0))**2).sum(0)) for q in P}
mod={}; [mod.update(dict(np.load(os.path.join(X,f)))) for f in os.listdir(X) if f.startswith('model_A')]
def A(q,m,sel,i):                                                       # outer data over model, each mass bin first put on its own inner level
    d=P[q][i]; w=1/V[q]; lev=(d*m*w)[:,inn].sum(1)/(m*m*w)[:,inn].sum(1); mm=m*lev[:,None]; return np.log10((d*mm*w)[:,sel].sum()/(mm*mm*w)[:,sel].sum())
for f in ('canonical','alt'):
    M={q:mod[f'{q}|fill_{"W10" if q=="all" else q}|{f}'].reshape(4,15) for q in P}
    for tag,sel in (('0.5 to 1.1 Mpc',g1),('1.3 to 2.7 Mpc',g3)):
        x=np.array([A('clean',M['clean'],sel,i)-A('sham',M['sham'],sel,i) for i in range(NP+1)]); e=np.sqrt((NP-1)/NP*((x[1:]-x[1:].mean())**2).sum()); y=A('clean',M['all'],sel,0)-A('sham',M['all'],sel,0)
        print(f'  {f} {tag}: clean minus sham {x[0]:+.4f} +- {e:.4f} dex ({x[0]/e:+.1f}); same model for both lists {y:+.4f}; all {A("all",M["all"],sel,0):+.3f} clean {A("clean",M["clean"],sel,0):+.3f} sham {A("sham",M["sham"],sel,0):+.3f}')
        if sel is g1: ck(f'does not matter [{f}]',abs(x[0])<2*e and e<=.05,'below two errors, error at most 0.05')
# Part B: own chi2 from the stored curves, on the published points
Z=np.load(os.path.join(X,'model_B_c.npz')); C=Z['COV']; d=Z['dvec'].reshape(60); ix=np.flatnonzero(np.tile(Z['RR']>=.08,4))
for f,w in (('canonical',(199.1,200.9,127.0,131.3)),('alt',(195.8,197.9,95.1,100.8))):
    c=[]
    for k in ('B|c|old_W10','B|c|fill_W10','LAW|c|old_W10','LAW|c|fill_W10'): r=(d-Z[f'{k}|ex230|{f}'])[ix]; c.append(float(r@np.linalg.inv(C[np.ix_(ix,ix)])@r))
    ck(f'chi2 [{f}]',max(abs(p-q) for p,q in zip(c,w))<.06 and c[1]>73.68,'form B %.1f -> %.1f, law alone %.1f -> %.1f (line 73.68, %d points)'%(*c,len(ix)))
# Own neighbour excess: star mass of the blank and of the counted galaxies within 3 Mpc and 230 Mpc of a lens, over the mean of the same pool at positions 2 to 3 degrees away
B=fits.open(os.path.join(D,'KiDS_DR4_brightsample.fits'),memmap=True)[1].data; Q=fits.open(os.path.join(D,'KiDS_DR4_brightsample_LePhare.fits'),memmap=True)[1].data; col=lambda t,n: np.asarray(t[n],float)
ra,de,z=col(B,'RAJ2000'),col(B,'DECJ2000'),col(B,'zphot_ANNz2'); med,best=col(Q,'MASS_MED')+.15,col(Q,'MASS_BEST')+.15; base=(np.asarray(B['masked'])==0)&(col(B,'MAG_AUTO_CALIB')<20)&(z>.1)&(z<.5)
has=base&(med>7); blank=base&~(med>7)&(best>7); gr=np.linspace(0,.6,3000); chi=np.interp(z,gr,FlatLambdaCDM(H0=70,Om0=.3).comoving_distance(gr).value)
s=np.random.default_rng(131).choice(len(b),8000,replace=False); print('  own neighbour excess per lens within 3 Mpc comoving and 230 Mpc along the line of sight, 8000 lenses (star mass, 1e10 Msun)')
for nm,pool,mass in (('counted',has,med),('blank',blank,best)):
    k=np.flatnonzero(pool); k=k[np.argsort(de[k])]; dd,rr,cc,mm=de[k],ra[k],chi[k],10**np.minimum(mass[k],11.8)/1e10; ex=np.zeros(len(s))
    for j,i in enumerate(s):
        th=np.degrees(3/L['chi'][i]); O=max(3*th,1.); a,e=np.searchsorted(dd,(L['dec'][i]-O,L['dec'][i]+O)); q=slice(a,e); sep=np.hypot(((rr[q]-L['ra'][i]+180)%360-180)*np.cos(np.radians(L['dec'][i])),dd[q]-L['dec'][i]); near=(np.abs(cc[q]-L['chi'][i])<230)&(sep>1e-5)
        u=(sep<th)&near; o=(sep>=2*th)&(sep<O)&near if O>2*th else u&False; ar=(O*O-4*th*th)/(th*th); ex[j]=mm[q][u].sum()-(mm[q][o].sum()/ar)
    print(f'    {nm}: {ex.mean():+.2f} +- {ex.std()/len(s)**.5:.2f}')
print('failed:',bad); sys.exit(1 if bad else 0)
