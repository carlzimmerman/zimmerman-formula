import sys,time,json; from model import *
# usage: real.py which on|left
which,off=sys.argv[1],sys.argv[2]=='off'; lib=wobble_lib(); D_=load(which,offset=off)
def show(tag,F,f,prof=True):
    if prof: x,v,e=F.profile()
    else: (x,v),e=F.run(),[np.nan]*2
    F.run(x0=x); C=np.linalg.pinv(F.H[np.ix_(F.act,F.act)]); er=np.zeros(9); er[F.act]=np.sqrt(np.diag(C))
    r=dict(which=which,offset='off' if off else 'left on',foot=f,row=tag,n=F.n,x=x.round(4).tolist(),eB=np.round(e,4).tolist(),er=er.round(4).tolist(),v=v)
    open('real.jsonl','a').write(json.dumps(r)+'\n'); print(which,r['offset'],f,tag,F.n,'B %.3f -%.3f +%.3f'%(x[0],*e),dict(zip(NAMES[1:],x[1:].round(3))),'nlp %.2f'%v,flush=True); return x
T=tables(D_,lib,seed=77); ok=np.hypot(*(D_['u']+D_['persp']).T)<D_['umax']*1.01; print('pairs outside own cut',(~ok).sum())
np.savez(f'realT_{which}_{sys.argv[2]}.npz',**T)
for f,a0 in FOOT.items():
    show('main',Fit(D_,T,a0,mask=ok),f)
    if off:
        show('no hidden',Fit(D_,T,a0,mask=ok,fix=dict(hf=0.,hs=0.)),f); show('alpha=1',Fit(D_,T,a0,mask=ok,fix=dict(ac=1.,aw=1.)),f); show('alpha same',Fit(D_,T,a0,mask=ok,same=True),f)
        show('G<15',Fit(D_,T,a0,mask=ok&(D_['G2']<15)&(D_['G1']<15)),f); show('mass slope free (extra)',Fit(D_,T,a0,mask=ok,fix={'kap':None}),f)
        show('mass scale prior 0.3 (extra)',Fit(D_,T,a0,mask=ok,mprior=.3),f)
if off:
    T2=tables(D_,lib,seed=78,umaxcut=1.2); ok2=ok&(np.hypot(*D_['u'].T)<np.minimum(1.2,D_['umax']))
    for f,a0 in FOOT.items(): show('u<1.2',Fit(D_,T2,a0,mask=ok2),f)
