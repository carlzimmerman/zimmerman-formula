import os,ctypes as C,numpy as np
# one loose shell of no charge round 1e10 (nearly a point): waiting radius 100 kpc, time to the centre against the textbook pi sqrt(r^3/(8GM))
L=C.CDLL(os.environ["OC_SO"]);D=C.c_double;P=lambda a:a.ctypes.data_as(C.POINTER(D));G=43007.1;TU=977.7922;tf=np.pi*np.sqrt(1e6/(8*G))
f=lambda T:(lambda r,v,l,q,ts,i,o,b,c:(L.run(1,P(r),P(v),P(l),P(q),P(ts),i.ctypes.data_as(C.POINTER(C.c_int)),1,D(1.),D(.001),D(2888.3),D(0),D(0),0,16,D(0),D(.1/TU),C.c_long(int(T*TU/.1)),C.c_long(10**9),1,P(np.ones(1)),P(o),P(b),C.byref(c),1),r[0],v[0])[1:])(np.array([100.]),np.zeros(1),np.array([.05]),np.array([1e-9]),np.array([0.]),np.array([-1],np.int32),np.zeros(4),np.zeros(7),D())
Ts=np.linspace(.97,1.03,241)*tf;x=[f(T) for T in Ts];k=min(range(len(x)),key=lambda i:x[i][0]);print("free fall time over the textbook's: %.4f"%(Ts[k]/tf))
