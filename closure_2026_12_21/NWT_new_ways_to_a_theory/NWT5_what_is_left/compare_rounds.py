# round one against round two (main and MUTATE), from the solver outputs; plus what the zero-fail cells of run B share
import json,os,io,sys,contextlib
from collections import Counter
h=os.path.dirname(os.path.abspath(__file__))+'/'; J=lambda f:json.load(open(h+f))
o=[]
def p(*a): o.append(' '.join(str(x) for x in a)); print(o[-1])
for t,a,b in(('MAIN','nwt5_ROUND1.json','nwt5.json'),('MUTATE','nwt5_MUTATE_ROUND1.json','nwt5_MUTATE.json')):
    a,b=J(a),J(b)
    for r in 'AB':
        f=lambda d:[d[r]['excluded'],d[r]['survive'],d[r]['by_fails'].get('0',0),sum(d[r]['by_fails'].get(str(k),0) for k in range(4))]
        p(t,'run',r,'round one -> round two:',', '.join('%s %d -> %d'%(n,x,y) for n,x,y in zip(('excluded','survive','no forced fail','3 or fewer'),f(a),f(b))))
sys.argv=['nwt5.py']; s=open(h+'nwt5.py').read(); s=s[:s.index('bad=not ok')].replace('__file__',repr(h+'nwt5.py'))
with contextlib.redirect_stdout(io.StringIO()): exec(s,g:={'__name__':'x'})
z=[g['CELLS'][n] for n in g['sv'] if not g['F'][n]]
p('zero-fail cells, run B:',len(z)); p(' by field',Counter(c[1] for c in z).most_common()); p(' by cold part and key',Counter(c[4]+'/'+c[6] for c in z).most_common())
open(h+'compare_rounds.out','w').write('\n'.join(o)+'\n')
