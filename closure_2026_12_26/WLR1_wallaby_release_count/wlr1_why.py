"""WLR1: why the pilot discs left had not been read. No speed used.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import csv, json, math, numpy as np
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as u
import os; R=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..')+os.sep; W=os.path.join(R,'..','_external_data','wallaby_dr2')+os.sep
L=json.load(open(R+'_external_data/wlr1/left.json')); S={r['name']:r for r in csv.DictReader(open(W+'wallaby_dr2_source_catalogue.csv'))}; K={r['name']:r for r in csv.DictReader(open(W+'wallaby_dr2_kinematic_catalogue.csv'))}
M=[];I=[]
for n in L:
    s,r=S[n],K[n]; f=float(s['f_sum_corr'] or s['f_sum']); D=float(r['Vsys_model'])/70; M.append(1.33*49.7*f*D*D); I.append(float(r['Inc_model']))
M,I=np.array(M),np.array(I); print('gas below 5e9:',(M<5e9).sum(),' tilts of those',I[M<5e9].round(0)); print('tilt 30-35:',(I<35).sum(),' above 75:',(I>75).sum())
d=fits.open(R+'_external_data/wrb1/sga/SGA-2020.fits',memmap=True)[1].data; c=SkyCoord(d['RA'],d['DEC'],unit='deg'); p=SkyCoord([float(S[n]['ra']) for n in L],[float(S[n]['dec']) for n in L],unit='deg'); i,sep,_=p.match_to_catalog_sky(c); print('in the atlas within 1 arcmin:',(sep.arcmin<1).sum(),[ (L[j][8:],round(float(I[j])),d['GALAXY'][i[j]].strip()) for j in np.where(sep.arcmin<1)[0]])
