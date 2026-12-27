"""WLR1: pilot discs no gas-share lane has read: rough gas over stars, reach, distance. No speed used.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import os
H=os.path.dirname(os.path.abspath(__file__)); R=os.path.join(H,'..','..')+os.sep; X=R+'_external_data'+os.sep; W=os.path.join(R,'..','_external_data','wallaby_dr2')+os.sep; C=X+'wlr1'+os.sep
import csv, json, math, numpy as np
num=lambda s:[float(x) for x in s.strip('[] ').split(',') if x.strip()]
S={r['name']:r for r in csv.DictReader(open(W+'wallaby_dr2_source_catalogue.csv'))}; K={r['name']:r for r in csv.DictReader(open(W+'wallaby_dr2_kinematic_catalogue.csv'))}
used={str(x) for x in np.load(R+'_external_data/rgo1_rings.npz',allow_pickle=True)['name']}; T={r['name'] for r in csv.DictReader(open(R+'closure_2026_12_26/SMD1_the_lag_in_small_discs/smd1_targets.csv'))}
sky=[n for n,k in K.items() if k['QFlag_model'][:1] in '01' and 30<=float(k['Inc_model'])<=85 and len(num(k['Rad']))>=3 and not k['team_release_kin'].startswith(('Norma','Vela'))]; left=[n for n in sky if n not in used and n not in T]; json.dump(left,open(C+'left.json','w'))
J=json.load(open(R+'closure_2026_12_22/APF1_apertif_fresh_outer_speeds/apf1_light.json'))['fr']; L={}
for r in csv.DictReader(open(R+'_external_data/wrb1/ls10/ls10_counterparts.csv')):
    if r['FLUX_R'] and float(r['sep_arcsec'])<30: L.setdefault(r['wname'],[]).append(r)
def gs(n):
    q=L.get(n)
    if not q: return float('nan')
    r=max(q,key=lambda r:float(r['FLUX_R'])); g,f=float(r['FLUX_G'])/float(r['MW_TRANSMISSION_G']),float(r['FLUX_R'])/float(r['MW_TRANSMISSION_R'])
    if g<=0 or f<=0: return float('nan')
    ms=math.log10(.5)+J['c0']+J['c1']*(min(max(2.5*math.log10(f/g),0),1)-.6)+math.log10(f); return math.log10(1.33*2.356e5*float(S[n]['f_sum_corr'] or S[n]['f_sum'])/4737)-ms
s1={r['name']:float(r['log_gas_over_stars']) for r in csv.DictReader(open(R+'closure_2026_12_26/SMD1_the_lag_in_small_discs/smd1_discs.csv')) if r['set']=='W'}
c=np.array([(gs(n),s1[n]) for n in s1]); k=np.isfinite(c[:,0]); print('trial on the %d discs weighed from pictures: rough minus true %.2f, scatter %.2f'%(k.sum(),np.median(c[k,0]-c[k,1]),1.4826*np.median(abs(c[k,0]-c[k,1]-np.median(c[k,0]-c[k,1]))))); off=np.median(c[k,0]-c[k,1])
g=np.array([gs(n) for n in left])-off; f=np.isfinite(g); print('left',len(left),'with light',f.sum(),'; log gas over stars 16/50/84',np.percentile(g[f],[16,50,84]).round(2),'; gas heavier than stars',(g[f]>0).sum(),'; spread %.2f'%g[f].std()); print('  no fitted light on disk for',(~f).sum())
b=np.array([num(K[n]['Rad'])[-1]/30 for n in left]); print('  last ring in beams 16/50/84',np.percentile(b,[16,50,84]).round(1)); D=np.array([float(S[n]['dist_h']) for n in left]); print('  distance 16/50/84',np.percentile(D,[16,50,84]).round(0))
