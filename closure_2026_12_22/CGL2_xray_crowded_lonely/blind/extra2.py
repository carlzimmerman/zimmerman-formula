import numpy as np,sys
from lib import *
from astropy.io import fits as pf
from scipy.spatial import cKDTree
from fit import setup,fits,fmt,zero
from model import get,rates,CFG,FG
import fit
R='REPO'; A1=9.3603e-11
def vec(ra,dec): r,d=np.radians(ra),np.radians(dec); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
g,e=load(1); raw=np.load(B+'cnt_gal.npz'); re=np.load(B+'cnt_e1.npz'); b=background(g,e); ok=b['n']>=20; pat=patches(g)
lz=np.load(R+'/_external_data/rgx1/lens.npz'); tr=cKDTree(vec(lz['ra'],lz['dec']))
c=pf.open(R+'/_external_data/erass1_clusters_bulbul2024/erass1cl_primary_v3.2.fits')[1].data
cr,cd,cz,cR=[np.array(c[n],float) for n in('RA','DEC','BEST_Z','R500')]; q=(cR>0)&(cz>.02); cr,cd,cz,cR=cr[q],cd[q],cz[q],cR[q]; ct=cKDTree(vec(cr,cd))
gv=vec(g['ra'],g['dec'])
def nearcl(frac,dz):
    o=np.zeros(len(gv),bool); th=np.minimum(frac*cR/(dA(cz)*1e3),.1); L=cKDTree(gv).query_ball_point(vec(cr,cd),th)
    for j,l in enumerate(L):
        l=np.array(l,int); 
        if len(l): l=l[abs(g['z'][l]-cz[j])<dz*(1+cz[j])]; o[l]=True
    return o
incl=nearcl(1.,.03); incl2=nearcl(1.,9.)
# more massive lens-catalogue neighbour inside 500 kpc
big=np.zeros(len(gv),bool); th=.5/dA(g['z']); L=tr.query_ball_point(gv,th)
for i,l in enumerate(L): l=np.array(l,int); big[i]=((lz['mid'][l]>g['m'][i]+1e-9)&(abs(lz['z'][l]-g['z'][i])<.025*(1+g['z'][i]))).any()
for nm,qq in GROUPS[3:]:
    s0=ok&np.isin(g['q'],qq); w=weights(g['m'],g['red'],s0)*g['red']; k=w>0
    print(nm,'weight share inside R500 of a catalogued cluster at same z %.4f'%(w[incl].sum()/w.sum()),'at any z %.4f'%(w[incl2].sum()/w.sum()),'with a heavier catalogue galaxy within 500 kpc and similar z %.4f'%(w[big].sum()/w.sum()))
    f5C=raw['C'];f5E=raw['E']; n=len(gv); S=np.array([np.bincount(re['i'],re['C'][:,j],n) for j in range(5)]).T; T=np.array([np.bincount(re['i'],re['E'][:,j],n) for j in range(5)]).T; X5=f5C-S/np.maximum(T,1e-9)*f5E
    F=~b['fg'][:,0]
    for lab,m in(('all',np.ones(n,bool)),('unflagged (zero = all empties, biased low)',F)):
        kk=np.where(k&m)[0]; f=lambda u:(w[kk][u,None]*X5[kk][u]).sum(0)/w[kk][u].sum(); print('  fine rings 0-125,125-250,... ',lab,np.round(f(np.ones(len(kk),bool)),4),'+-',np.round(jk(f,pat[kk]),4))
def rep(lab,o,cfgs=('R250 Z.3',),zs=None):
    for nm,comp in(('Q4=CROWDED',.89),('LONELY Q1+2',0.)):
        for cfg in cfgs:
            d=o[nm]; r=fits(d,get(cfg,comp,A1)[0]); print('%-42s'%lab,nm,cfg,'n',len(d['w']),'(a) %.4f+-%.4f f %s | (b) rest %.4f+-%.4f f %s phi %.4f comb %s'%(r['ma'],r['sa'],fmt(r['a']),r['mr'],r['sr'],fmt(r['r']),r['phi'],fmt(r['c'])),flush=True)
base=setup(1)
D,_=tr.query(vec(e['ra'],e['dec'])); D=np.degrees(D)*60; Dg=np.degrees(tr.query(gv,k=2)[0][:,1])*60
print('nearest catalogue galaxy, arcmin: empties 50/90/99 pct',np.round(np.percentile(D,[50,90,99]),2),'galaxies (next one)',np.round(np.percentile(Dg,[50,90,99]),2),'share of empties beyond 8 arcmin',(D>8).mean(),'gal',(Dg>8).mean())
sv=fit.background
for lim in(8.,5.):
    fit.background=lambda g,e,use=None:sv(g,e,D<lim)
    o=None
    def st():
        import lib
        return setup(1)
    b2=sv(g,e,D<lim); print('kept empties',(D<lim).mean(),'galaxies with >=20',(b2['n']>=20).sum())
    fit.background=lambda gg,ee,use=None:dict(b2,n=np.where(b2['n']>=12,99,0)); rep('empties within %g arcmin of a catalogue galaxy'%lim,setup(1))
    for nm,qq in GROUPS[3:]:
        s0=(b2['n']>=12)&np.isin(g['q'],qq); w=weights(g['m'],g['red'],s0)*g['red']; print('   rings (a)',nm,np.round((w[:,None]*(g['C']-b2['Ba'])).sum(0)/w.sum(),4),'(b rest)',np.round((w[:,None]*~b2['fg']*(g['C']-b2['Bb'])).sum(0)/(w[:,None]*~b2['fg']).sum(0),4))
fit.background=sv
# predicted counts in the four rings at the fitted f, per galaxy (a)
for nm,comp in(('Q4=CROWDED',.89),('LONELY Q1+2',0.)):
    for cfg in CFG:
        T=get(cfg,comp,A1)[0]; d=base[nm]; f=fits(d,T)['a'][1]
        cumr=np.array([sum(d['w']*d['t']*np.exp([0]) for _ in[0])*0+ (rates(T[q],d['m'],d['z'])*d['t'][:,None]*d['w'][:,None]).sum(0)/d['w'].sum() for q in range(4)])
        v=[np.interp(np.log(f),np.log(FG),cumr[q]) for q in range(4)]; print('model rings at f=%.2f'%f,nm,cfg,np.round([v[0]]+list(np.diff(v)),4))

# zero level from the lonely galaxies' own surroundings (250-1000 kpc), and per-ring rates
w,k=None,None
for nm,qq in GROUPS[3:]:
    s0=ok&np.isin(g['q'],qq); w=weights(g['m'],g['red'],s0)*g['red']; k=w>0; W=w[:,None]
    if 'LONELY' in nm:
        za=(W*(g['C']-b['Ba']))[k,1:3].sum()/(W*g['E'])[k,1:3].sum(); u=~b['fg']; zb=(W*u*(g['C']-b['Bb']))[k,1:3].sum()/(W*u*g['E'])[k,1:3].sum(); print('lonely 250-1000 kpc excess per s arcmin2: a %.3e b %.3e'%(za,zb),'mean background %.3e'%((W*b['Ba'])[k,0].sum()/(W*g['E'])[k,0].sum()))
for nm,comp in(('Q4=CROWDED',.89),('LONELY Q1+2',0.)):
    for cfg in CFG:
        d=base[nm]; r=fits(d,get(cfg,comp,A1)[0],za,zb); print('zero from lonely surroundings 250-1000',nm,cfg,'(a) %.4f+-%.4f f %s | (b) rest %.4f+-%.4f f %s comb %s'%(r['ma'],r['sa'],fmt(r['a']),r['mr'],r['sr'],fmt(r['r']),fmt(r['c'])))
# camera 1.22 more sensitive, as the clusters suggest
for nm,comp in(('Q4=CROWDED',.89),('LONELY Q1+2',0.)):
    for cfg in CFG:
        r=fits(base[nm],get(cfg,comp,A1)[0]*1.22); print('camera x1.22',nm,cfg,'(a) f %s (b) comb %s'%(fmt(r['a']),fmt(r['c'])))
