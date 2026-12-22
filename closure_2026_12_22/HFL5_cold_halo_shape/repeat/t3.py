from t2 import *; import time
for mode,A in (("D","can"),("B","can"),("U","can")):
    x,v,m,neg=eddington(mode,A0[A],.5,30000)
    for ns in (1,4):
        t=time.time(); o=run(x,v,m,0,None,mode,A0[A],3.2,static_z=.5,tstat=[1000.],nsub=ns,say="n"); X=o[1000.][0]; print(mode,ns,round(time.time()-t,1),np.sort(np.linalg.norm(X-shrink(X,np.zeros(3),200.),axis=1))[[300,1000,3000,10000,20000]].round(2),o[1000.][2],flush=True)
