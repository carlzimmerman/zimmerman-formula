import time; from model import *
D_=load('near');z=dict(np.load('tmpT.npz'));D_['u']=z.pop('u');x=np.array([.16,0,1.,1.3,.1,.1,.003,0,0])
F=Fit(D_,z,FOOT['canonical']);t=time.time()
a=F.run();print(time.time()-t,a[0].round(3),a[1],'truth',F.val(x)); c=np.linalg.inv(F.H[np.ix_(F.act,F.act)]);print(dict(zip([NAMES[i] for i in F.act],np.sqrt(np.diag(c)).round(3))))
b=F.run(x0=[-.1,0,.5,.5,.3,.05,.001,0,0]);print(b[0].round(3),b[1]);t=time.time();r=F.profile();print(time.time()-t,r[0].round(3),r[2])
