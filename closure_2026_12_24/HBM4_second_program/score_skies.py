"""Scores control 1 by the brief's numbers."""
import json,os,glob,numpy as np,load as ld
R=[json.load(open(f)) for f in sorted(glob.glob(os.path.join(ld.WORK,'sky_??.json')))]; out={'n':len(R)}
for w in ('AC','A','C'):
    q=np.array([r['fits'][w]['q'] for r in R]); D=np.array([r['D'] for r in R]); h=np.array([r['fits'][w]['half'] for r in R]); d=q[:,2]-D
    ins=(q[:,1]<=D)&(D<=q[:,3]); x2=d.var(ddof=1)-(h**2).mean()
    out[w]=dict(mean=float(d.mean()),mean_error=float(d.std(ddof=1)/len(d)**.5),mean_at_0=float(d[D==0].mean()),mean_at_m05=float(d[D<0].mean()),inside68=float(ins.mean()),scatter=float(d.std(ddof=1)),mean_half=float(h.mean()),extra=float(np.sqrt(max(0,x2))),max_rhat=max(r['fits'][w]['rhat'] for r in R),all_ok=all(r['fits'][w]['ok'] for r in R))
    print(w,{k:(round(v,3) if isinstance(v,float) else v) for k,v in out[w].items()})
    print('   ',' '.join('%d:%+.2f%+.3f(%.3f)'%(r['sky'],r['D'],x,y) for r,x,y in zip(R,d,h)))
j=out['AC']; out['pass']=bool(len(R)>=16 and abs(j['mean'])<=.05 and .40<=j['inside68']<=.95 and j['all_ok']); print('CONTROL 1',len(R),'skies:','PASS' if out['pass'] else 'FAIL (or not complete)')
if len(R)>=16: json.dump(out,open('out_control1.json','w'),indent=1)
