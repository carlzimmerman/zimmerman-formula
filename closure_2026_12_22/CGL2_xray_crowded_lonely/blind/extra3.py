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
base=setup(1)
# predicted counts in the four rings at the fitted f, per galaxy (a)
for nm,comp in(('Q4=CROWDED',.89),('LONELY Q1+2',0.)):
    for cfg in CFG:
        T=get(cfg,comp,A1)[0]; d=base[nm]; f=fits(d,T)['a'][1]
        cumr=np.array([(rates(T[q],d['m'],d['z'])*d['t'][:,None]*d['w'][:,None]).sum(0)/d['w'].sum() for q in range(4)])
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
