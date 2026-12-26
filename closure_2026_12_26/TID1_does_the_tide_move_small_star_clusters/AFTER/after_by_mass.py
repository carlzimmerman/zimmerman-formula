"""AFTER THE READING, exploratory, no word rests on it. Which clusters are slower or faster than asked, by mass; and with the likeliest members only."""
# after the reading: which clusters are slower or faster than asked, by mass; and is it the strays? (share of members with low probability, and B from the likeliest members only)
import sys; import os; LANE=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'); sys.path.insert(0,LANE)
sys.argv=['x']
s=open(os.path.join(LANE,'tid1_read.py')).read(); exec(s[:s.index('OLD = lambda U')].replace('__file__','""'))
OLD=lambda U:(U.age>8)
U,o=get(OLD); M=U.M.values
for a,b in ((20,80),(80,160),(160,300),(300,600),(600,1200),(1200,9999)): row('mass %d-%d'%(a,b),U,o,(M>=a)&(M<b))
U2,o2=get(OLD,prob=.8); M2=U2.M.values
for a,b in ((20,160),(160,600),(600,9999)): row('likeliest members only, mass %d-%d'%(a,b),U2,o2,(M2>=a)&(M2<b))
P=widths(o); f=[]; 
from ocl1_lib import FG
for (v,e) in o: l=like(v,e)[0]; p=np.exp(l-l.max()); f.append((p.sum(0)*FG).sum()/p.sum())
f=np.array(f)
for a,b in ((20,80),(80,160),(160,300),(300,600),(600,1200),(1200,9999)): k=(M>=a)&(M<b); print('share of doubles (or strays) the fit finds, mass %d-%d: %.2f'%(a,b,f[k].mean()))
