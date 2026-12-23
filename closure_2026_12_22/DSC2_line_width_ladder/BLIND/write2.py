import json
from model import HAL,FOOT
from a1 import EDG
J=json.load(open('blind_result.json')); L=['','# Addendum A1 (second reader; opened after the part above was fixed, see frozen_part_fixed.txt)','','The addendum names the first program\'s frozen word (CANNOT TELL, FRAGILE) and quotes some of its checks; those were seen only at this point.']; J['A1']={}
for rd in ('logmean','meanlog'):
    b=json.load(open(f'a1_base_{rd}.json')); J['A1'][rd+'|base']=b; w=b['base200']; w4=b['base40']
    L+=['',f'## Reading {rd}']
    for ft in FOOT:
        L+=['',f"**{ft}: {'SPREAD AND LINE ' if 'FAVOUR' in w[ft]['lane'] else ''}{w4[ft]['lane']}** (200 samples: {w[ft]['lane']}); law C {w[ft]['law_C']:.1f}, 97.5 per cent of law-true samples {w[ft]['law_limit']:.1f}",'','| halo | G | halo true 2.5/50/97.5 | law true 2.5/50/97.5 | word |','|---|---|---|---|---|']
        for h in HAL: q=w[ft][h]; L.append(f"| {h} | {q['G']:+.1f} | "+' / '.join('%+.0f'%x for x in q['halo_true'])+' | '+' / '.join('%+.0f'%x for x in q['law_true'])+f" | {q['word']} |")
    L+=['','Best star-mass error: '+', '.join(f'{k} {v:.2f}' for k,v in w['best_e'].items()),'Line chi^2 + spread penalty: '+', '.join(f'{k} {a:.0f}+{c:.0f}' for k,(a,c) in w['line_pen'].items())]
    t=b['tab']; ks=list(t['smin']); L+=['','Smallest spread per step at each best e (measured about the law first)','','| step | n | measured | '+' | '.join(ks)+' |','|'+'---|'*(3+len(ks))]
    for i,n in enumerate(t['nb']): L.append(f"| {EDG[i]:.2f} | {n} | {t['measured']['law_canonical'][i]:.3f} | "+' | '.join('%.3f'%t['smin'][k][i] for k in ks)+' |')
    for f in ('w','x'):
        try: D=json.load(open(f'a1_{f}_{rd}.json'))
        except Exception: continue
        L+=['','| case | canonical | alt | G canonical | G alt |','|---|---|---|---|---|']
        for k,q in D.items(): L.append(f"| {k} | {q['canonical']['lane']} | {q['alt']['lane']} | "+' '.join('%+.0f'%q['canonical'][h]['G'] for h in HAL)+' | '+' '.join('%+.0f'%q['alt'][h]['G'] for h in HAL)+' |'); J['A1'][rd+'|'+k]=q
s=json.load(open('spreadtab.json')); J['A1']['measured_spread_measures']=s
L+=['','Measured spread about the law, canonical: MAD x 1.48 / half of 16 to 84 / 95 per cent range over 3.92','; '.join(f'{EDG[i]:.2f}: {a:.3f}/{b:.3f}/{c:.3f}' for i,(a,b,c) in enumerate(zip(s['law_canonical|mad'],s['law_canonical|1684'],s['law_canonical|95'])))]
base=open('REPORT.md').read().split('\n# Addendum A1')[0].rstrip('\n'); open('REPORT.md','w').write(base+'\n'+'\n'.join(L)+'\n'); json.dump(J,open('blind_result.json','w'),indent=1)
