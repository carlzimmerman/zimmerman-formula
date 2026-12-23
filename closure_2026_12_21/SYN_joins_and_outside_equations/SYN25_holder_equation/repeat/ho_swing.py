"""P5: a halo at rest, every shell 0.2 per cent out, no friction: time of one full swing of a shell against sqrt(X/2) round-orbit times (X = held inside over ordinary inside). Canonical, 2e10."""
import os,ctypes as C,numpy as np
L=C.CDLL(os.environ["HO_SO"]); P=lambda a:a.ctypes.data_as(C.POINTER(C.c_double)); G=43007.1; TU=977.7922; D_=C.c_double; a0=9.3603e-11*3.0857e13; M=2.; a=4/(1+2**.5); n=4000
grid=np.geomspace(.003,3000,60000); gN=G*M/(grid+a)**2; Dl=-gN/2+np.sqrt(gN**2/4+gN*a0); Ql=Dl*grid**2/G; c=np.r_[0,((np.arange(n)+1)/n)**2]*24; q=np.diff(c); r0=np.interp((c[1:]+c[:-1])/2,Ql,grid)
r=r0*1.002; v=np.zeros(n); l=np.zeros(n); out=np.zeros(8); rr=np.ones(1); a_,b_=D_(),D_(); hM=.05; ch=20; tr=[r.copy()]
for k in range(1500): L.run(n,P(r),P(v),P(l),P(q),D_(M),D_(a),D_(a0),D_(0),16,D_(hM/TU),C.c_long(ch),C.c_long(ch),1,P(rr),P(out),C.byref(a_),C.byref(b_),D_(1),0); tr.append(r.copy())
tr=np.array(tr)/r0-1; t=np.arange(len(tr))*hM*ch
for R in (5,10,20,30,40):
    i=np.argmin(abs(r0-R)); y=tr[:,i]; z=np.where(y[1:]*y[:-1]<0)[0]; tz=t[z]-y[z]/(y[z+1]-y[z])*(t[1]-t[0]); mb=M*(r0[i]/(r0[i]+a))**2; X=np.interp(r0[i],grid,Ql)/mb; To=2*np.pi*r0[i]/np.sqrt(G*(mb*(1+X))/r0[i])*TU; p=np.sqrt(X/2)*To
    print(f"r {R} X {X:.2f} predicted {p:.1f} Myr; four times the first crossing {4*tz[0]:.1f}; twice crossing 1 to 2 {2*(tz[1]-tz[0]) if len(tz)>1 else float('nan'):.1f}; ratio {4*tz[0]/p:.3f}")
