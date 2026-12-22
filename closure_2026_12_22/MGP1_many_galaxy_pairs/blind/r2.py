from replay import *
import time
P=np.load('P.npy',allow_pickle=True).item();D=dirs(len(P['x']),12)
t=time.time()
def out(n,x,v,ref=None):
    r,c=widths(x,v,P['mt'],P['w'],D);print('%-14s'%n,'s',np.round(r[:,0],1),'floor',np.round(r[:,1],3),'N',np.round(c),'' if ref is None else 'p %s'%np.round(r[:,0]/ref,3),'%.0fs'%(time.time()-t),flush=True);return r[:,0],c
s0=out('start',P['x'],P['v'])[0]
x,v,dm0=run(P,S=0);np.savez('run_none.npz',x=x,v=v,dm=dm0);sn=out('no push',x,v,s0)[0]
res={'start':s0,'none':sn}
for n,mu,f,m in [('can0',0.,'can',None),('can0.95',.95,'can',None),('can3.5',3.5,'can',None),('alt0.76',.76,'alt',None),('m3_0',0.,'can',3.),('m3_0.95',.95,'can',3.)]:
    x,v,dm=run(P,mu=mu,foot=f,mfix=m);np.savez('run_%s.npz'%n,x=x,v=v,dm=dm);res[n]=out(n,x,v,sn)[0]
np.save('res_replay.npy',res,allow_pickle=True)
