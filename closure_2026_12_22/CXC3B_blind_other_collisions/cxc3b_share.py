"""CXC3B, own addition, no vote: not the one kindest moment but the share of all fitting moments. For each half: of all moments and tilts at which the
distance of the galaxies and the gas lag fit (1 error), how often does the lens lag fit too (within 2 errors, by the page's one-sided rule and by a two-sided one)?"""
import numpy as np, json
from cxc3b_grade import DATA,HERE
cl=json.load(open(DATA))['count']; z=np.load(HERE+'/cxc3b_lags.npz'); A={n:z[n] for n in z.files if n.count('_')==4}; cs=np.cos(np.radians(np.arange(0,46,5))); out=[]
def share(runs,D,dD,h):
    n=a1=a2=0
    for a in runs.values():
        a=a[np.isin(a[:,0],(1,2))]; ok=np.abs(a[:,2,None]*cs/D-1)<=dD
        for o in(0,1):
            s=a[:,7+2*o,None]*cs; x=a[:,8+2*o,None]*cs; y=a[:,41+o,None]*cs; k=ok&((s-h['s'])**2<=h['es']**2+(.2*h['s'])**2); e2=4*(h['e']**2+400)
            n+=k.sum(); a1+=(k&(np.maximum(0,np.maximum(x,0)-max(h['x'],0))**2<=e2)).sum(); a2+=(k&((x-h['x'])**2+y**2<=e2)).sum()
    return n,a1/max(n,1),a2/max(n,1)
for lab,f in(('clock, all speeds',lambda n:n[0]=='c'),('clock, speeds up to 1.5',lambda n:n[0]=='c' and n.split('_')[3] in('v1','v1.5')),('bodies, speeds up to 1.5',lambda n:n[0]=='b')):
    r={n:a for n,a in A.items() if f(n)}; out.append(f'{lab}, {len(r)} runs: half, fitting moments, share with a fitting lens peak (one-sided, two-sided)')
    for c,v in cl.items():
        for q,h in v['halves'].items(): out.append(f'   {c:11s} {q:3s} %5d  %.2f  %.2f'%share(r,v['D'],v['dD'],h))
print('\n'.join(out)); open(HERE+'/cxc3b_share.out','w').write('\n'.join(out)+'\n')
