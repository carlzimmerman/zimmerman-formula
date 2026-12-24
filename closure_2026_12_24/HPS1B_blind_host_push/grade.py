"""words from the page's line; rows"""
import json,os
E=os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../_external_data/hps1b')
names=[('vote','VOTE body H'),('control','control, no push from the host'),('L','body L'),('a5','(a) Galaxy 5e10'),('a8','(a) Galaxy 8e10'),('small','(b) stars start at half size'),('meet','(c) meetings on'),('fine','(d) finer mesh, points, steps'),('half','(f) half the time inside'),('ownA',"(g') gift as the satellite's own a0"),('cut05','push cut to 0.5'),('cut02','push cut to 0.2'),('cut01','push cut to 0.1')]
def word(s): return 'TAKES THEM APART' if s>.5 else 'STRAINS THEM' if s>=.25 else 'ALLOWS THEM'
for f in ('canonical','alt'):
    print(f'--- {f}')
    full={json.loads(l)['name'] for l in open(f'{E}/vote_{f}.jsonl')}
    for t,n in names:
        p=f'{E}/{t}_{f}.jsonl'
        if not os.path.exists(p): print(f'{n}: not run'); continue
        r=[json.loads(l) for l in open(p)]; b=sum(o['broken'] for o in r); own=sum(o['R']>2*o['R0'] or o['S']<.6*o['S0'] or o['off']>10 for o in r)
        miss=sorted(full-{o['name'] for o in r}); tb=sorted(o['tbroken'] for o in r if o['tbroken'] is not None); th=sorted(o['thalf'] for o in r if o['thalf'] is not None)
        hold=[o['name'] for o in r if not o['broken']]
        s=f"{n}: {b} of {len(r)} broken ({own} against their own start): {word(b/len(r))}; middle time to broken {tb[len(tb)//2] if tb else 0:.3f}, last {tb[-1] if tb else 0:.2f} Gyr; half the inner charge gone {th[len(th)//2] if th else 0:.3f} Gyr ({len(th)} of {len(r)}); cut short {sum(o['end']=='cut' for o in r)}; middle share of charge left {sorted(o['left'] for o in r)[len(r)//2]:.2f}"
        if miss: s+=f"; NOT RUN {len(miss)}: {' '.join(miss)}"
        if b and hold and len(hold)<12: s+='; hold: '+' '.join(hold)
        print(s)
