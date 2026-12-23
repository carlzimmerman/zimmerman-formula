import json,os
from model import HAL,FOOT
m=json.load(open('main.json')); v=json.load(open('variants.json')); a={**json.load(open('attack_A.json')),**json.load(open('attack_B.json'))}; d=json.load(open('dist.json')); t=json.load(open('twod.json'))
def w(q,ft): return q['foot'][ft]['big']['lane']
L=['# DSC2 second reader, blind: frozen part (written before ADDENDUM_A1.md was opened)','','Sample: %d discs in the steps, %d above star mass 1e11. TEST, information only; adopts nothing; kappa = 1/2 FITTED.'%(m['logmean']['n'],m['logmean']['n11'])]
J={'frozen':{},'variants':{},'attacks':{}}
for rd,nm in (('logmean','log of the mean halo mass'),('meanlog','mean of the log halo mass')):
    L+=['',f'## Reading: {nm}']
    for ft in FOOT:
        R=m[rd]['foot'][ft]; L+=['',f"**{ft}: {R['w40']['lane']}** (600 made-up samples: {R['big']['lane']}); law alone chi^2 {R['w40']['law']['chi2']:.1f}, limit {R['w40']['law']['limit']:.1f} (40) / {R['big']['law']['limit']:.1f} (600): {R['big']['law']['word']}",'','| halo | G | halo true 2.5/50/97.5 | law true 2.5/50/97.5 | word | its own chi^2 / limit |','|---|---|---|---|---|---|']
        for h in HAL: q=R['big'][h]; f=R['big']['halofit'][h]; L.append(f"| {h} | {q['G']:+.1f} | "+' / '.join('%+.0f'%x for x in q['halo_true'])+' | '+' / '.join('%+.0f'%x for x in q['law_true'])+f" | {q['word']} | {f['chi2']:.1f} / {f['limit']:.1f} |")
        J['frozen'][rd+'|'+ft]=R
    o=m[rd]; ks=list(o['med']); L+=['','Median miss (dex) per step','','| step | n | error | '+' | '.join(ks)+' |','|'+'---|'*(3+len(ks))]
    for i,(b,n) in enumerate(o['bins']): L.append(f"| {b:.2f} | {n} | {o['se'][i]:.3f} | "+' | '.join('%+.3f'%o['med'][k][i] for k in ks)+' |')
    J['frozen'][rd+'|medians']=dict(bins=o['bins'],se=o['se'],med=o['med'])
def tab(D,key):
    L.extend(['','| case | reading | n | canonical | alt | G canonical (count moster behroozi lensing) | law chi^2 canonical / alt |','|---|---|---|---|---|---|---|'])
    for k,q in D.items():
        rd,nm=k.split('|',1); L.append(f"| {nm} | {rd} | {q['n']} | {w(q,'canonical')} | {w(q,'alt')} | "+' '.join('%+.0f'%q['G']['canonical'][h] for h in HAL)+f" | {q['chi2']['law_canonical']:.1f} / {q['chi2']['law_alt']:.1f} |"); J[key][k]=dict(n=q['n'],canonical=w(q,'canonical'),alt=w(q,'alt'),G=q['G'],chi2=q['chi2'])
L+=['','## Written variants v1 to v13','Label: FRAGILE on both footings.']; tab(v,'variants')
L+=['','## Attacks and choices']; tab({**a,**{k+'|distance errors averaged':q for k,q in d.items()},**{'logmean|each step split in three by '+k:q for k,q in t.items()}},'attacks')
open('REPORT.md','w').write('\n'.join(L)+'\n'); json.dump(J,open('blind_result.json','w'),indent=1)
for k,q in list(v.items())+list(a.items()):
    if w(q,'canonical')!='CANNOT TELL' or w(q,'alt')!='CANNOT TELL': print(k,'|',w(q,'canonical'),'|',w(q,'alt'))
