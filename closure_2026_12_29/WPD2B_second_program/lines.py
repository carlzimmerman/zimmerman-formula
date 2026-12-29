import sys,json,glob; from lib2 import *
# lines from 'cal' skies; check on 'fresh'
def load(t,l,h): return json.load(open(f'{HERE}/out/{t}_{l}_{h}_{dict(cal=11,fresh=5022)[t]}.json'))
TRUE={l:float(np.median(boost(l,gN))) if l!='newt' else 1. for l in LAW}
at=lambda r,g:float(np.interp(g,GRID,np.maximum.accumulate(r['D'])))
if __name__=='__main__':
    print('true pull',TRUE); A={};B={}
    for l in LAW:
        for h in (0,14,33):
            R=load('cal',l,h); B[l,h]=np.quantile([at(r,TRUE[l]) for r in R],.95)
            if l!='newt': A[l,h]=np.quantile([r[l] for r in R],.975)
            print(l,h,len(R),'misfit at the true pull: 50,95 per cent',np.round(np.quantile([at(r,TRUE[l]) for r in R],[.5,.95]),2),'' if l=='newt' else ('own law 50,95,97.5: %s'%np.round(np.quantile([r[l] for r in R],[.5,.95,.975]),2)),'worst gap',max(r['gap'] for r in R))
    la,lb=max(A.values()),max(B[k] for k in B)
    print('LINE a',la,'LINE b',lb)
    if len(sys.argv)>2:
        la,lb=map(float,sys.argv[1:3])
        for t in ('cal','fresh'):
            for l in LAW:
                for h in (0,14,33):
                    R=load(t,l,h); c=[ceiling(np.array(r['D']),lb) for r in R]
                    print(t,l,h,len(R),'ceiling under truth %.3f'%np.mean(np.array(c)<TRUE[l]),'ceiling 16,50,84',np.round(np.quantile(c,[.16,.5,.84]),3),'rejects can %.3f alt %.3f'%tuple(np.mean([r[k]>la for r in R]) for k in ('can','alt')))
