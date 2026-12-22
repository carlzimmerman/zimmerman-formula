from replay import *
P=np.load('P.npy',allow_pickle=True).item();D=dirs(len(P['x']),12);res={}
def W(x,v): return widths(x,v,P['mt'],P['w'],D)[0][:,0]
n0=np.load('run_none.npz');sn=W(n0['x'],n0['v'])
def go(n,x,v,ref=sn): res[n]=W(x,v)/ref;print('%-26s'%n,'p',np.round(res[n],3),flush=True);np.save('res4.npy',res,allow_pickle=True)
B=dict(P);B['x'],B['v'],_=run(P,S=0,back=True)
for m,mu in (('can0',0.),('can0.95',.95),('can3.5',3.5)):
    x,v,_=run(B,mu=mu);go('backfwd '+m,x,v,W(P['x'],P['v']))
xe,ve,_=run(P,S=0,trunc=False);se=W(xe,ve)
x,v,_=run(P,mu=0.,trunc=False);go('NFW untruncated can0',x,v,se)
x,v,_=run(P,mu=.95,trunc=False);go('NFW untruncated can0.95',x,v,se)
x,v,_=run(P,mu=0.,cap=False);go('no cap can0',x,v)
x,v,_=run(P,mu=0.,mfix=1.);go('m=1 can0',x,v)
xs,vs,_=run(P,S=0,T=3.8);s3=W(xs,vs);x,v,_=run(P,mu=0.,T=3.8);go('3.8 Gyr can0',x,v,s3)
# always soft: scale peculiar motion by root of pull at the place
for mu in (0.,.95,3.5):
    d=np.linalg.norm(P['x'],axis=1);L0=(67.8**2*.693)*P['x']
    A=acc(P['x'],P,1,mu,'can',None)-L0;Bz=acc(P['x'],P,0,mu,'can',None)-L0
    r=np.sqrt(np.maximum((A*P['x']).sum(1)/(Bz*P['x']).sum(1),0))
    go('always soft can mu%g'%mu,P['x'],P['v']*r[:,None],W(P['x'],P['v']))
