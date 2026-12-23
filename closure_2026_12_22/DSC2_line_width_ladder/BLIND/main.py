from model import *
import time
res={}
for rd in ('logmean','meanlog'):
    t=time.time(); r=Run(rd); o=r.go(); res[rd]=o; print('READING',rd,'n',o['n'],'above 1e11',o['n11'],f'{time.time()-t:.0f}s')
    if rd=='logmean': 
        for l in (9,9.5,10,10.5,11,11.5): print('   halo masses at log M*',l,{k:round(float(np.interp(l,LS,v)),2) for k,v in r.T.items()})
    table(o); show(o,'w40'); show(o,'big')
json.dump(res,open(os.path.join(HERE,'main.json'),'w'))
