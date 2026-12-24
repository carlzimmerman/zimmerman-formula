import json,sys,os
E=os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../_external_data/hps1b')
full='-f' in sys.argv
for f in [a for a in sys.argv[1:] if a!='-f']:
    if not os.path.exists(f'{E}/{f}.jsonl'): continue
    r=[json.loads(l) for l in open(f'{E}/{f}.jsonl')]; n=len(r); b=sum(o['broken'] for o in r)
    w=lambda c:sum(c in o['why'] for o in r)
    who='' if b in(0,n) else ('; holding: '+' '.join(o['name'] for o in r if not o['broken']) if b>n/2 else '; broken: '+' '.join(o['name'] for o in r if o['broken']))
    print(f"{f}: broken {b} of {n} (size {w('R')}, spread {w('S')}, place {w('P')}); ends: "+', '.join(f"{e} {sum(o['end']==e for o in r)}" for e in('today','bare','lump','cut'))+who)
    if full:
        print(f"{'satellite':17s} {'T Gyr':>6s} {'read':>6s} {'t_half':>7s} {'t_brk':>7s} {'size':>6s} {'spread':>6s} {'left':>5s} {'place':>9s} {'gsat':>5s} {'ghost':>5s} word")
        g=lambda v:'  never' if v is None else f'{v:7.3f}'
        for o in r: print(f"{o['name']:17s} {o['T']:6.2f} {o['T'] if o['end']!='cut' else o['tmesh']:6.2f} {g(o['thalf'])} {g(o['tbroken'])} {o['R']/o['Rh']:6.3g} {o['S']/o['sig']:6.2f} {o['left']:5.2f} {o['off']:9.3g} {o['gself']:5.0f} {o['ghost']:5.0f} {'BROKEN '+o['why'] if o['broken'] else 'holds'} [{o['end']}]")
