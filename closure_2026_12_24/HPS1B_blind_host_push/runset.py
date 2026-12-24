"""runset.py tag foot [key=value ...]: all satellites inside the edge, one json line each"""
from hps1b import *
import json,time
tag,foot=sys.argv[1:3]; kw={}
for a in sys.argv[3:]:
    k,v=a.split('='); kw[k]=v if k in('kind','only') else (float(v) if k not in('N','nc','ns','seed') else int(v))
for k in('small','meet','half'):
    if k in kw: kw[k]=bool(kw[k])
only=kw.pop('only',None); fn=os.path.join(EXT,f'hps1b/{tag}_{foot}.jsonl'); done=set()
if os.path.exists(fn): done={json.loads(l)['name'] for l in open(fn)}
H=Host(foot)
for s in satellites():
    if np.linalg.norm(s['x'])>=H.edge or s['name'] in done or (only and s['name'] not in only.split(',')): continue
    t=time.time(); o=run(s,foot,**kw); o['Rh']=s['Rh'];o['sig']=s['sig'];o['wall']=time.time()-t
    open(fn,'a').write(json.dumps({k:(v.item() if hasattr(v,"item") else v) for k,v in o.items()})+'\n')
