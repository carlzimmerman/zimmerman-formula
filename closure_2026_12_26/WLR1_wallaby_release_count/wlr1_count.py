"""WLR1: known hydrogen galaxies (HIPASS) in the public tiles, and what share of such galaxies gave a usable curve in the pilot. No speed is set beside the law.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import os
HERE=os.path.dirname(os.path.abspath(__file__)); R=os.path.join(HERE,'..','..')+os.sep; X=R+'_external_data'+os.sep; W=os.path.join(R,'..','_external_data','wallaby_dr2')+os.sep; C=X+'wlr1'+os.sep
import csv, math, re, os, json, sys
import numpy as np
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as u
num=lambda s:[float(x) for x in s.strip('[] ').split(',') if x.strip()]
# HIPASS south + north
def tsv(p,cols):
    L=[l.rstrip('\n').split('\t') for l in open(p) if l.strip() and l[0]!='#']; h=[c.strip() for c in L[0]]; ix=[h.index(c) for c in cols]
    return [[l[i].strip() for i in ix] for l in L[3:] if len(l)>=len(h)-1]
H=[]
for p in ('hicat','nhicat'):
    for n,ra,de,v,w,s in tsv(X+'kmp2/%s.tsv'%p,['HIPASS','RAJ2000','DEJ2000','RV50max','W50max','Sint']):
        if v and s: H.append((n,ra,de,float(v),float(w or 'nan'),float(s)))
        else: skipped=globals().get('skipped',0)+1
hc=SkyCoord([h[1] for h in H],[h[2] for h in H],unit=(u.hourangle,u.deg)); hv,hw,hs=[np.array([h[i] for h in H]) for i in (3,4,5)]
print('HIPASS galaxies',len(H),'rows without a speed or flux',globals().get('skipped',0))
# pilot: which HIPASS galaxies got a usable curve
S={}
for r in csv.DictReader(open(W+'wallaby_dr2_source_catalogue.csv')): S[r['name']]=r
K={}
for r in csv.DictReader(open(W+'wallaby_dr2_kinematic_catalogue.csv')): K[r['name']]=r
sn=list(S); sc=SkyCoord([float(S[n]['ra']) for n in sn],[float(S[n]['dec']) for n in sn],unit='deg'); sv=np.array([299792.458*(1420.40575177e6/float(S[n]['freq'])-1) for n in sn])
sf=np.array([float(S[n]['f_sum_corr'] or S[n]['f_sum'])/4737. for n in sn])          # Jy km/s
def ok(n):
    k=K.get(n)
    return bool(k) and k['QFlag_model'][:1] in '01' and 30<=float(k['Inc_model'])<=85 and len(num(k['Rad']))>=3
good=np.array([ok(n) for n in sn]); model=np.array([n in K for n in sn]); print('pilot sources',len(sn),'modelled',model.sum(),'usable for the test (tilt 30 to 85, 3 rings, flag 0/1)',good.sum())
i1,i2,sep,_=sc.search_around_sky(hc,3.5*u.arcmin); best={}
for a,b,d in zip(i1,i2,sep.arcmin):          # a: HIPASS, b: pilot
    if abs(sv[b]-hv[a])<150 and (a not in best or sf[b]>sf[best[a]]): best[a]=b
bh=np.array(sorted(best)); bw=np.array([best[a] for a in bh]); print('HIPASS galaxies seen in the pilot',len(bh),' usable',good[bw].sum(),'; usable pilot discs without a HIPASS line',good.sum()-len(set(bw[good[bw]])))
ed=np.array([0,3,5,8,12,20,40,1e9]); P=[]; 
for lo,hi in zip(ed[:-1],ed[1:]):
    k=(hs[bh]>=lo)&(hs[bh]<hi); P.append(good[bw[k]].mean() if k.any() else np.nan); print('  HIPASS flux %5.0f to %5.0f: %3d galaxies, model %3d, usable %3d  (%.2f)'%(lo,min(hi,999),k.sum(),model[bw[k]].sum(),good[bw[k]].sum(),P[-1]))
P=np.array(P); extra=(good.sum()-len(set(bw[good[bw]])))/max(good[bw].sum(),1); print('discs beyond the HIPASS list, per one in it: %.2f'%extra)
# tiles
T=list(csv.DictReader(open(HERE+'/tiles.csv'))); 
def inbox(t,half):
    c=SkyCoord(float(t['ra']),float(t['dec']),unit='deg'); lon,lat=c.spherical_offsets_to(hc); return (abs(lon.deg)<half)&(abs(lat.deg)<half)&(hc.separation(c).deg<8)
full=[t for t in T if t['halves']=='AB']; gd=[t for t in full if t['quality']=='GOOD']
inn=np.any([inbox(t,2.0) for t in full],0); inng=np.any([inbox(t,2.0) for t in gd],0); wide=np.any([inbox(t,2.7) for t in full],0); anyw=np.any([inbox(t,2.7) for t in T],0)
# union area by random points
rng=np.random.default_rng(1); q=SkyCoord(rng.uniform(0,360,120000),np.degrees(np.arcsin(rng.uniform(-1,.6,120000))),unit='deg'); A0=41252.96*(1.6/2)
def area(L,half):
    m=np.zeros(len(q),bool)
    for t in L:
        c=SkyCoord(float(t['ra']),float(t['dec']),unit='deg'); k=np.where(q.separation(c).deg<8)[0]; lon,lat=c.spherical_offsets_to(q[k]); m[k]|=(abs(lon.deg)<half)&(abs(lat.deg)<half)
    return m.mean()*A0
print('full tiles',len(full),'both halves GOOD',len(gd),' area inner %.0f, good inner %.0f, wide %.0f, any tile wide %.0f sq deg'%(area(full,2.),area(gd,2.),area(full,2.7),area(T,2.7)))
b=np.clip(np.digitize(hs,ed)-1,0,len(P)-1); pr=P[b]; b_gal=abs(hc.galactic.b.deg)
pil=np.zeros(len(H),bool); pil[bh]=True          # seen in the pilot already
for nm,m in (('inner, both halves',inn),('inner, both GOOD',inng),('wide, both halves',wide),('wide, any',anyw)):
    k=m&~pil; k2=k&(b_gal>18); print('%-20s HIPASS galaxies %4d (not in pilot %4d, off the Milky Way %4d)  expected usable from HIPASS list %.0f, with fainter ones %.0f'%(nm,m.sum(),k.sum(),k2.sum(),pr[k2].sum(),pr[k2].sum()*(1+extra)))
np.savez(C+'sel.npz',inn=inn,inng=inng,wide=wide,anyw=anyw,pil=pil,ra=hc.ra.deg,dec=hc.dec.deg,v=hv,w=hw,s=hs,pr=pr,bg=b_gal,name=np.array([h[0] for h in H]))
json.dump(dict(extra=extra,P=P.tolist()),open(C+'cal.json','w'))
