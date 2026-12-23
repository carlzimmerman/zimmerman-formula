from lad import *
import time; t0=time.time()
S=load_S();P=load_P();A=load_A()
a=budget(pd.concat([S,P,A],ignore_index=True))
res={}
for foot in A0:
    ws=[];print('=====',foot, {r:int((a.rung==r).sum()) for r in 'SPA'})
    ML=mk('law',foot); res[foot]={}
    for n in MODELS[1:]:
        g,hi,lo,w,rl,rh,L,H,o=ladders(a,ML,mk(n,foot),n=40,seed=11); ws.append(w)
        if n=='count': 
            t=L.rungs_table(rl); res[foot]['law']=dict(L=rl['L'],rungs=t,th=rl['th'].round(3).tolist())
            print('law',round(rl['L'],1),'th',rl['th'].round(3)); 
            for k,v in t.items(): print('   ',k,v)
        t=H.rungs_table(rh); print(n,'G=%.1f'%g,w,'halo-true range',np.quantile(o['halo'],[.025,.5,.975]).round(1),'law-true',np.quantile(o['law'],[.025,.5,.975]).round(1),'th',rh['th'].round(3))
        for k,v in t.items(): print('   ',k,v)
        res[foot][n]=dict(G=g,word=w,hi=hi,lo=lo,L=rh['L'],rungs=t,th=rh['th'].round(3).tolist())
    res[foot]['lane']=lane(ws); print('LANE WORD',foot,lane(ws))
json.dump(res,open('base.json','w'),indent=1,default=float); print('t',time.time()-t0)
