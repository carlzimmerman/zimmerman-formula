import json,glob,os
R='REPO'
d=json.load(open(R+'/_external_data/cgl2/need.json'))
bad=[];src={}
for n,fl in d['files'].items():
    got=[]
    for url,sz in fl:
        b=os.path.basename(url); hit=[p for p in (R+'/_external_data/cgl2/tiles/'+n+'/'+b, R+'/closure_2026_12_09/RAW13_g13a_raw_cluster_shear/raw/erass1_dr1/'+n+'/'+b) if os.path.exists(p)]
        if not hit: bad.append((n,b,'missing')); continue
        s=os.path.getsize(hit[0]); 
        if s!=sz: bad.append((n,b,s,sz))
        got.append(hit[0])
    src[n]=got
print(len(src),len(bad),bad[:10])
from collections import Counter
print(Counter(len(v) for v in src.values()), Counter('cgl2' in v[0] for v in src.values() if v))
print(sorted(src))
json.dump(src,open('files.json','w'))
