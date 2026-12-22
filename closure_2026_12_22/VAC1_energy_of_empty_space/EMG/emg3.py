"""EMG part 3 (measured version): halos given to real SPARC baryon maps by counts of galaxies; no speed is used to build the halos.
Speeds enter only when the result is compared. python3 emg3.py ; MUTATE=1 shuffles halos among galaxies (must exit 1)."""
from emg import *
import glob
from scipy.optimize import minimize_scalar
rng=np.random.default_rng(7); ref=Cosmo(); ROOT='../../../real_research/data/'
gx=np.linspace(8.5,14.5,61); gc=np.array([ref.conc(10**x) for x in gx]); lc=lambda x:np.interp(x,gx,np.log10(gc))
def mos(lM,z=0.):
    w=z/(1+z); M1=11.590+1.195*w; N=0.0351-0.0247*w; b=1.376-0.826*w; g=0.608+0.329*w; x=10**(lM-M1); return lM+np.log10(2*N/(x**-b+x**g))
def hi(lM): x=10**lM/4.58e11; return lM+np.log10(2*9.89e-3/(x**-0.90+x**0.74))
tab={}
for l in open(ROOT+'SPARC_Lelli2016c.mrt'):
    w=l.split()
    if len(w)>=18 and w[1].lstrip('-').isdigit():
        try: tab[w[0]]=dict(inc=float(w[5]),L=float(w[7]),Rd=float(w[11]),MHI=float(w[13]),Vf=float(w[15]),Q=int(w[17]))
        except ValueError: pass
gal=[]
for f in sorted(glob.glob(ROOT+'sparc_data/*_rotmod.dat')):
    n=os.path.basename(f)[:-11]
    if n not in tab or tab[n]['Q']>2 or tab[n]['inc']<30: continue
    d=np.loadtxt(f,ndmin=2); r,v,e,vg,vd,vb=d[:,:6].T; ok=(e/v<0.1)&(r>0)
    if ok.sum()<5: continue
    gb=(vg*np.abs(vg)+0.5*vd**2+0.7*vb**2)*1e6/(r*kpc); ok&=gb>0
    Lb=tab[n]['L']; Mst=0.5*Lb*1e9*(1.0) ; gal.append(dict(n=n,r=r[ok]*kpc,gb=gb[ok],gobs=(v[ok]*1e3)**2/(r[ok]*kpc),lms=np.log10(Mst),Mb=Mst+1.33e9*tab[n]['MHI'],ev=2*e[ok]/v[ok]/2.303))
print(len(gal),'galaxies',sum(len(g['r']) for g in gal),'points')
# halo mass given star mass: mass function dn/dlogM ~ M^-0.9, scatter 0.15 dex in star mass (Moster+13)
lMh=rng.uniform(9.,14.5,4000000); wt=10**(-0.9*(lMh-9)); lms=mos(lMh)+0.15*rng.normal(size=lMh.size)
o=np.argsort(lms); lms=lms[o]; lMh=lMh[o]; wt=wt[o]
def draw(x,med=False):
    i,j=np.searchsorted(lms,[x-0.05,x+0.05]); w=wt[i:j]; w=w/w.sum(); return (w*lMh[i:j]).sum() if med else rng.choice(lMh[i:j],p=w)
def fb(gb,a0): return (gb+np.sqrt(gb**2+4*gb*a0))/2   # form B: g^2 = b(g+a0)
def fit(gb,g,free=None):
    s=lambda la:np.mean((np.log10(g/fb(gb,10**la)))**2); q=minimize_scalar(s,bounds=(-12,-8.5),method='bounded'); return 10**q.x,q.fun**.5
def halo_g(g,lM,dc=0.,co=ref):
    r2,rs,ps=co.halo(10**lM,10**(lc(lM)+dc)); return (1-co.fb)*gN(g['r'],rs,ps)
def world(sc=0.11,rand=True,shuf=False,fac=1.0):
    ls=[draw(g['lms'],not rand) for g in gal]
    if shuf: ls=list(rng.permutation(ls))
    return [g['gb']+fac*halo_g(g,l,sc*rng.normal()) for g,l in zip(gal,ls)]
GB=np.concatenate([g['gb'] for g in gal]); GO=np.concatenate([g['gobs'] for g in gal]); idx=np.concatenate([[i]*len(g['r']) for i,g in enumerate(gal)])
def own(gb,g):   # scatter about the sample's own mean line
    x=np.log10(gb); y=np.log10(g); return (y-np.polyval(np.polyfit(x+10.5,y,4),x+10.5)).std()   # smooth line of its own (quartic)
def pergal(W): 
    a=np.array([fit(g['gb'],w)[0] for g,w in zip(gal,W)]); return np.log10(a)
def show(n,W):
    g=np.concatenate(W); a,s=fit(GB,g); lo=GB<1e-11; a2,s2=fit(GB[lo],g[lo]); hi_=GB>3e-11; pg=pergal(W); lm=np.log10([x['Mb'] for x in gal]); sl=np.polyfit(lm,pg,1)[0]
    print(f'  {n:34s} a0 {a:.2e} kappa {kap(a)[0]:.3f}/{kap(a)[1]:.3f} | rms about form B {s:.3f}, own line {own(GB,g):.3f} | low-pull points only a0 {a2:.2e} | per galaxy: slope with mass {sl:+.3f}, spread {1.4826*np.median(np.abs(pg-np.median(pg))):.2f} dex')
    return a,s,own(GB,g),sl
print('1. ALL GALAXIES')
D=show('measured speeds',[g['gobs'] for g in gal])
print(f'  typical error of log g from speeds {np.sqrt(np.mean(np.concatenate([g["ev"] for g in gal])**2)):.3f} dex')
A=[show(f'halos by counts, draw {i+1}',world()) for i in range(4)]
show('  no scatter at all (medians)',world(0,False)); show('  spread of c only',world(0.11,False)); show('  spread of halo mass only',world(0.0,True))
print('2. AS IF FIT TO THE DATA: rms of measured log g about each prediction, no free number in the halos')
W=world(0,False); print(f'  halos (medians) {np.std(np.log10(GO/np.concatenate(W))):.3f} spread, mean offset {np.mean(np.log10(GO/np.concatenate(W))):+.3f}; form B at best a0 {fit(GB,GO)[1]:.3f}')
aa=[];ss=[]
for i in range(40): g=np.concatenate(world()); a,s=fit(GB,g); aa.append(np.log10(a)); ss.append(own(GB,g))
print(f'3. 40 DRAWS: a0 {10**np.mean(aa):.3e} (+- {np.std(aa):.3f} dex), kappa {kap(10**np.mean(aa))[0]:.3f} / {kap(10**np.mean(aa))[1]:.3f}; intrinsic scatter {np.mean(ss):.3f} +- {np.std(ss):.3f} dex')
sysd=[]
for nme,dx in [('star masses +0.1 dex',0.1),('star masses -0.1 dex',-0.1)]:
    sv=[g['lms'] for g in gal]
    for g in gal: g['lms']+=dx
    a=fit(GB,np.concatenate(world(0,False)))[0]; sysd.append(np.log10(a)); print('  halo assigned with',nme,f'{a:.2e}')
    for g,s in zip(gal,sv): g['lms']=s
print('4. DWARFS, version 2 (halo mass, stars + 1.33 HI by counts), disc 0.05 r200/sqrt2')
for lM in (10,10.5,11,11.5,12,12.5,13):
    Mb=10**mos(lM)+1.33*10**hi(lM); R=readings(ref,10**lM,eps=Mb/ref.fb/10**lM); print(f'  1e{lM}: stars 1e{mos(lM):.2f} HI 1e{hi(lM):.2f} share {R["eps"]:.3f} E {R["E"]:.2e} F {R["F"]:.2e} C {R["C"]:.2e}')
v=np.array([[readings(ref,10**l,eps=(10**mos(l)+1.33*10**hi(l))/ref.fb/10**l)[k] for k in 'EFC'] for l in (11,11.5,12,12.5,13)])
for i,k in enumerate('EFC'):
    q=v[:,i]; ok=np.isfinite(q); m=10**np.mean(np.log10(q[ok])) if ok.any() else np.nan; print(f'  mean 1e11..1e13 reading {k}: {m:.2e} kappa {kap(m)[0]:.3f}/{kap(m)[1]:.3f} ({ok.sum()} of 5)')
print('5. PAST, version 2 with stars(z) of Moster+13 and the gas mass per halo kept')
for z in (0,1,2):
    for lM in (11.5,12.):
        Mb=10**mos(lM,z)+1.33*10**hi(lM); R=readings(ref,10**lM,1/(1+z),eps=Mb/ref.fb/10**lM); print(f'  z {z} 1e{lM}: E {R["E"]:.2e} F {R["F"]:.2e} C {R["C"]:.2e}')
if MUT:
    g=np.concatenate(world(shuf=True)); check('MUTATE: shuffled halos keep the small scatter',own(GB,g)<np.mean(ss)+3*np.std(ss),f'{own(GB,g):.3f}')
else:
  print('6. TOTAL SCATTER with the same errors put on both worlds: ordinary mass 0.11 dex per galaxy, distance 0.08 dex, inclination 4 deg, speeds as listed')
  incl={g['n']:tab[g['n']]['inc'] for g in gal}
  def noisy(kind,ml=0.11,dd=0.08):
    x=[];y=[];pg=[];lm=[]
    for g,w in zip(gal,world() if kind=='halo' else [fb(q['gb'],1.2e-10) for q in gal]):
        i=np.radians(incl[g['n']]); di=np.radians(4)*rng.normal(); eta=np.clip(np.sin(i)/np.sin(np.clip(i+di,.35,np.pi/2)),.6,1.6); D=dd*rng.normal()
        xb=g['gb']*10**(ml*rng.normal()); yy=w*eta**2*10**(-D)*10**(g['ev']*rng.normal(size=len(w))); x.append(xb); y.append(yy); pg.append(np.log10(fit(xb,yy)[0])); lm.append(np.log10(g['Mb']))
    X=np.concatenate(x);Y=np.concatenate(y); a,s=fit(X,Y); pg=np.array(pg); ok=(pg>-11.9)&(pg<-8.6)
    return s,own(X,Y),np.polyfit(np.array(lm)[ok],pg[ok],1)[0],1.4826*np.median(np.abs(pg-np.median(pg)))
  pgD=pergal([g['gobs'] for g in gal]); lmD=np.log10([g['Mb'] for g in gal]); ok=(pgD>-11.9)&(pgD<-8.6); bs=[np.polyfit(lmD[ok][j],pgD[ok][j],1)[0] for j in rng.integers(0,ok.sum(),(500,ok.sum()))]
  print(f'  measured: rms about form B {fit(GB,GO)[1]:.3f}, own line {own(GB,GO):.3f}, slope of a0 with mass {np.polyfit(lmD[ok],pgD[ok],1)[0]:+.3f} +- {np.std(bs):.3f}, spread {1.4826*np.median(np.abs(pgD-np.median(pgD))):.2f}')
  for k in ('halo','one law'):
    q=np.array([noisy(k) for _ in range(30)]); m,e=q.mean(0),q.std(0); print(f'  {k:8s}: rms about form B {m[0]:.3f} +- {e[0]:.3f}, own line {m[1]:.3f} +- {e[1]:.3f}, slope {m[2]:+.3f} +- {e[2]:.3f}, spread {m[3]:.2f} +- {e[3]:.2f}')
  for ml,dd in ((.07,.05),):
    for k in ('halo','one law'): q=np.array([noisy(k,ml,dd)[:2] for _ in range(20)]); print(f'  smaller errors ({ml}, {dd}) {k}: rms about form B {q.mean(0)[0]:.3f} +- {q.std(0)[0]:.3f}')
  q=np.array([noisy('halo',0.0,0.0)[:2] for _ in range(20)]).mean(0); print('  halo, no star-weight or distance errors',np.round(q,3))
  check('fit finds a planted a0',abs(fit(GB,fb(GB,1e-10))[0]/1e-10-1)<1e-3)
  check('planted form B has no scatter about its own line of its own',own(GB,fb(GB,1e-10))<0.01,f'{own(GB,fb(GB,1e-10)):.3f}')
sys.exit(0 if all(checks) else 1)
