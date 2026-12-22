from b3_bend import *
d=data(); Rd,M2,R2,rs,au=prep(d); i=np.arange(5,3968,40); e=au/A0['canonical']; o={}
for nr in(160,320,640):
    r=solve(Geo(nr=nr),e[i],M2[i],R2[i],rs[i],gauge='strict',batch=50); o[nr]=r['live']/r['rigid']; print(nr,np.percentile(o[nr],[5,16,50,84]).round(4),'ratio to 160',np.percentile(o[nr]/o[160],[5,16,50,84]).round(4),flush=True)
