"""U and the words of every made-up sky, for both ways of finding the lost stars. libs: error of U from the limited number of made-up clusters (from liberr.py)"""
import json; from chain import *
le=json.load(open('liberr.json')) if os.path.exists('liberr.json') else {k:dict(K=.1,B=.15,H=.1,R=.1) for k in 'ABC'}
le={k:{f:v*np.sqrt(240/108) for f,v in q.items()} for k,q in le.items()}      # the skies were asked with 108 made-up clusters in each new set, the real list with 240
print('error of U put on by the made-up clusters:',le); tot={}
for f in sorted(glob.glob(EXT3+'/sky_*.pkl')):
    z=pickle.load(open(f,'rb')); c=z['c']
    for nm in('groups','one'):
        a=z[nm]; R={}
        for k in 'AB': D=(a[k]-a['N2'])[:,:2]*(stretch(c.R.values,A0[k])/stretch(R0,A0[k]))[:,None]; R[k]=fits(z['Y'][:,:2],z['V'],a['N'],D,(a['P']-a['N']),(a['E']-a['N']))
        w=word(R,le)[0]; tot.setdefault((z['truth'],nm),[]).append([R[k][q][0] for k in 'AB' for q in 'KBH']+[w])
        print(z['truth'],z['seed'],'%-6s'%nm,' | '.join('%s: '%k+' '.join('%s %.2f+-%.2f'%(q,*R[k][q][:2]) for q in 'KBHRAC') for k in 'AB'),'| helpers P %.2f E %.2f'%tuple(R['A']['K'][2][2:4]),'|',w,flush=True)
for k,v in tot.items(): q=np.array([x[:-1] for x in v],float); print(k,'n',len(v),'mean U (A: K B H, B: K B H)',q.mean(0).round(2),'spread',q.std(0,ddof=1).round(2) if len(v)>1 else '',[x[-1] for x in v])
