"""WLR1: which tiles of the full WALLABY survey are public (list asked of the CSIRO archive, wlr1_ask.py), both halves or one. Writes tiles.csv.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import os
H=os.path.dirname(os.path.abspath(__file__)); R=os.path.join(H,'..','..')+os.sep; X=R+'_external_data'+os.sep; W=os.path.join(R,'..','_external_data','wallaby_dr2')+os.sep; C=X+'wlr1'+os.sep
import csv,re,collections,datetime
import numpy as np
R=[r for r in csv.DictReader(open(C+'sp.csv')) if r['filename'].endswith('.cube.contsub.fits')]
print('contsub cubes',len(R))
T=collections.defaultdict(dict)
for r in R:
    m=re.search(r'image\.restored\.i\.(.+?)\.SB(\d+)',r['filename'])
    n=m.group(1); pub=bool(r['obs_release_date']) and r['quality_level'] in('GOOD','UNCERTAIN')
    if not pub: continue
    t,ab=n[:-1],n[-1]
    T[t].setdefault(ab,[]).append((r['quality_level'],float(r['s_ra']),float(r['s_dec']),r['obs_release_date'][:10],m.group(2),float(r['access_estsize'])/1e6))
full=[t for t in T if 'A' in T[t] and 'B' in T[t]]
print('tiles with any public',len(T),' both halves',len(full))
yr=collections.Counter()
out=open(H+'/tiles.csv','w'); w=csv.writer(out); w.writerow('tile,ra,dec,halves,quality,date,sb'.split(','))
for t in sorted(T):
    hs=T[t]; al=[x for k in hs for x in hs[k]]
    v=np.array([[np.cos(np.radians(d))*np.cos(np.radians(a)),np.cos(np.radians(d))*np.sin(np.radians(a)),np.sin(np.radians(d))] for _,a,d,*_ in al]).mean(0)
    ra=np.degrees(np.arctan2(v[1],v[0]))%360; de=np.degrees(np.arcsin(v[2]/np.linalg.norm(v)))
    date=max(min(x[3] for x in hs[k]) for k in hs)
    w.writerow([t,round(ra,3),round(de,3),''.join(sorted(hs)),'/'.join(sorted({x[0] for x in al})),date,' '.join(sorted(x[4] for x in al))])
    if t in full: yr[date[:4]]+=1
print(dict(yr)); print('GB one cube',al[0][5])
odd=[t for t in T if not t.startswith('WALLABY_')]; print('odd names',odd[:20])
