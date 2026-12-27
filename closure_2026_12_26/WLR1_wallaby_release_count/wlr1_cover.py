"""WLR1: have they star pictures (Legacy Surveys DR10)?
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import os
H=os.path.dirname(os.path.abspath(__file__)); R=os.path.join(H,'..','..')+os.sep; X=R+'_external_data'+os.sep; W=os.path.join(R,'..','_external_data','wallaby_dr2')+os.sep; C=X+'wlr1'+os.sep
import numpy as np
from astropy.io import fits
L=np.load(C+'sel.npz'); b=fits.open(X+'wrb1/ls10/survey-bricks-dr10-south.fits.gz')[1].data
n=b.columns.names; print([x for x in n if 'exp' in x][:8]); ng,nr,ni,nz=[np.array(b['nexphist_'+x][:,0]) if 'nexphist_'+x in n else None for x in 'griz'] if 'nexphist_g' in n else [np.array(b['nexp_'+x]) for x in 'griz']
r1,r2,d1,d2=[np.array(b[x],float) for x in ('ra1','ra2','dec1','dec2')] if 'ra1' in n else (None,)*4
ra,de=np.array(b['ra'],float),np.array(b['dec'],float)
from scipy.spatial import cKDTree
xyz=lambda a,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(a)),np.cos(np.radians(d))*np.sin(np.radians(a)),np.sin(np.radians(d))]
t=cKDTree(xyz(ra,de))
def cov(a,d):
    s,i=t.query(xyz(a,d)); near=np.degrees(s)<.19; g=b['nexp_g'][i]>0; r=b['nexp_r'][i]>0; z=b['nexp_z'][i]>0; return near&g&(r|z)
for nm in ('inn','wide','anyw'):
    k=L[nm]&~L['pil']&(L['bg']>18); c=cov(L['ra'][k],L['dec'][k]); p=L['pr'][k]; print('%-5s new galaxies off the Milky Way %d, with DR10 pictures %d (%.2f); expected usable %.0f -> %.0f'%(nm,k.sum(),c.sum(),c.mean(),p.sum(),p[c].sum()))
import csv, json; left=json.load(open(C+"left.json")); S={r['name']:r for r in csv.DictReader(open(W+'wallaby_dr2_source_catalogue.csv'))}; a=np.array([(float(S[n]['ra']),float(S[n]['dec'])) for n in left]); print('the %d pilot discs left: with DR10 pictures %d'%(len(left),cov(a[:,0],a[:,1]).sum()))
