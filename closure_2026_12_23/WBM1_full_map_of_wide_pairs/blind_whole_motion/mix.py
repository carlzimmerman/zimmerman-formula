# extra row: a second, low-eccentricity family p(e)=2(1-e), share w ("kap" slot). Reason: main model misses fast motions ACROSS the line
import json,sys; from model_mix import *
which=sys.argv[1];D_=load(which);T=dict(np.load(f'realT_{which}_off.npz'));ok=np.hypot(*(D_['u']+D_['persp']).T)<D_['umax']*1.01
for f,a0 in FOOT.items():
    F=Fit(D_,T,a0,mask=ok,fix={'kap':None});x,v,e=F.profile()
    print(which,f,'B %.3f -%.3f +%.3f'%(x[0],*e),dict(zip(NAMES[1:-1]+['w'],x[1:].round(3))),'nlp %.2f'%v,flush=True)
    open('mix.jsonl','a').write(json.dumps(dict(which=which,offset='off',row='mix',foot=f,x=x.tolist(),eB=list(map(float,e)),v=v))+'\n')
