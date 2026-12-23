# the lane run with the other reading of the mean halo mass (mean of log M), both samples, with both made-up ranges
from lad import *
R={}
for tag,f0 in(('all 208','base.pkl'),('without UGC1750','clean.pkl')):
    a=pd.read_pickle(f0)
    for f in A0:
        o={};ws=[]
        for m in MODELS[1:]:
            g,hi,lo,w,rl,rh,L,H,q=ladders(a,mk('law',f),mk(m,f,mode='log'),n=40,seed=5); ws.append(w)
            o[m]=dict(G=round(g,1),halo_true=np.quantile(q['halo'],[.025,.975]).round(1).tolist(),law_true=np.quantile(q['law'],[.025,.975]).round(1).tolist(),word=w,rungs={r:(v['miss'],v['own'],v['z'],v['word']) for r,v in H.rungs_table(rh).items()})
        o['lane']=lane(ws); R[tag+' | '+f]=o; print(tag,f,o['lane'],{m:(o[m]['G'],o[m]['halo_true'],o[m]['law_true'],o[m]['word']) for m in MODELS[1:]},flush=True)
        if tag!='all 208': print('   ',{m:{r:v[:2] for r,v in o[m]['rungs'].items()} for m in('moster','behroozi','lensing')})
json.dump(R,open('readings.json','w'),indent=0,default=float)
