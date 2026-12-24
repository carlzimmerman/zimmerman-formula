"""fills the vote tables of RESULT_BLIND.md from the run files"""
import json,os
D=os.path.dirname(os.path.abspath(__file__)); E=os.path.join(D,'../../_external_data/hps1b')
g=lambda v:'never' if v is None else f'{1000*v:.0f}'
o_=[]
for f in ('canonical','alt'):
    r=[json.loads(l) for l in open(f'{E}/vote_{f}.jsonl')]
    o_+=[f'### Body H, {f}: {sum(o["broken"] for o in r)} of {len(r)} broken','','| satellite | time inside, Gyr | half the charge inside R_h gone after, Myr | first broken after, Myr | size today / measured | spread today / measured | charge left | off the orbit today, kpc | broken by |','|---|---|---|---|---|---|---|---|---|']
    for o in r:
        w=', '.join(n for c,n in (('R','size'),('S','spread'),('P','place')) if c in o['why']); st='*' if o['end']=='lump' else ''
        o_.append(f"| {o['name']} | {'10 (never outside)' if o['never'] else '%.2f'%o['T']} | {g(o['thalf'])} | {g(o['tbroken'])} | {o['R']/o['Rh']:.3g}{st} | {o['S']/o['sig']:.2f}{st} | {o['left']:.2f} | {o['off']:.2g} | {w} |")
    o_.append('')
p=os.path.join(D,'RESULT_BLIND.md'); s=open(p).read()
a,b=s.split('<!--T-->')[0],s.split('<!--/T-->')[1]; open(p,'w').write(a+'<!--T-->\n'+'\n'.join(o_)+'<!--/T-->'+b)
