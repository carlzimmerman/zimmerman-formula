"""SYN26 blind repeat. python3 -B oc_shell.py T2 ft start nclocks [..]   or   T4 ft way(C|F|B|S) Mb(2|10) [..]. Lines go to parts/. Units kpc, km/s, 1e10 Msun. Information only."""
import os,sys,json,ctypes as C,time
sys.dont_write_bytecode=True
import numpy as np
H=os.path.dirname(os.path.abspath(__file__));L=C.CDLL(os.environ["OC_SO"]);D_=C.c_double;P=lambda a:a.ctypes.data_as(C.POINTER(D_));G=43007.1;TU=977.7922
A0=dict(can=9.3603e-11*3.0857e13,alt=1.1312e-10*3.0857e13);test,ft,w3,w4=sys.argv[1:5];o=dict(x.split("=") for x in sys.argv[5:]);g_=lambda k,d:type(d)(o.get(k,d));a0=A0[ft];K=g_("K",16);h=g_("h",.1);seed=g_("seed",3);alpha=g_("alpha",10.);rng=np.random.default_rng(seed)
M=2. if test=="T2" else float(w4);rh,X,tot={.1:(2.,20.,60.),2.:(4.,12.,39.),10.:(8.,9.,39.)}[M];a=rh/(1+2**.5);grid=np.geomspace(.003,5000,60000);gN=G*M/(grid+a)**2;Dl=-gN/2+np.sqrt(gN**2/4+gN*a0);Ql=Dl*grid**2/G;edge=float(np.interp(X*M,Ql,grid));rr=np.geomspace(2,.8*edge,8);law=np.interp(rr,grid,gN+Dl)
if test=="T2":
    nc=int(w4);n=g_("n",4000 if nc<5 else 8000);way=0;T=g_("T",8.);Q0=X*M;c=np.r_[0,((np.arange(n)+1)/n)**2]*Q0;q=np.diff(c);mid=(c[1:]+c[:-1])/2;r=np.interp(mid,Ql,grid)*(1.5 if w3=="C" else 1);s=np.sqrt(.5*r*(G*M/(r+a)**2+G*mid/r**2));v=s*rng.normal(size=n);l=r*s*np.hypot(rng.normal(size=n),rng.normal(size=n));ts=np.full(n,-1.);ids=(np.arange(n)%nc).astype(np.int32);t0=0.;t1=T/TU*1000
else:
    way=dict(B=0,C=1,F=2,S=3)[w3];nc=1;n=g_("n",4000);Q0=tot*M;c=np.r_[0,((np.arange(n)+1)/n)**2]*Q0;q=np.diff(c);mid=(c[1:]+c[:-1])/2;z=np.log(Q0/mid)/g_("hist",.75);H0=70/1000.;Om=.3
    tc=2/(3*H0*np.sqrt(1-Om))*np.arcsinh(np.sqrt((1-Om)/Om)*(1+z)**-1.5);tt=tc/2;MM=M+mid;r=(8*G*MM*tt**2/np.pi**2)**(1/3);l=rng.uniform(.05,.4,n)*np.sqrt(G*MM*r);v=np.zeros(n);ts=tt.copy();ids=np.where(mid<.01*Q0,0,-1).astype(np.int32);t0=float(tt.min());t1=2/(3*H0*np.sqrt(1-Om))*np.arcsinh(np.sqrt((1-Om)/Om))
C.c_int.in_dll(L,'recoil').value=g_('recoil',0);steps=int((t1-t0)*TU/h);every=int(round(10/h));ns=steps//every+1;out=np.zeros(ns*16);b=np.zeros(7);cf=D_();loose0=ids<0
def energy(r,v,l,q,ids):
    i=np.argsort(r);r,v,l,q,j=r[i],v[i],l[i],q[i],ids[i];x5,w5=np.polynomial.legendre.leggauss(12);lo=np.r_[r,1e5];lg=np.log(np.maximum(lo[1:]/lo[:-1],1));R=lo[:-1,None]*np.exp(lg[:,None]*(1+x5)/2);R2=R**2+4e-4;F=G*np.cumsum(q)[:,None]/R2;f=-F**2/2
    for k in range(nc):
        e=G*np.cumsum(q*(j==k))[:,None]/R2;x=e/a0;cp=.97;f=f+np.where(x<cp,a0**2*(-x-np.log(1-np.minimum(x,cp))),a0**2*(-cp-np.log(1-cp)-cp**2/2)+a0*cp**2/(1-cp)*(e-a0*cp)+e**2/2)
    return dict(kin=float((.5*q*(v*v+(l/r)**2)).sum()),matter=float(-(q*G*M/(r+a)).sum()),field=float(((f*R2*R/G*w5).sum(1)*lg/2).sum()))
E0=energy(r,v,l,q,ids);r,v,l,q,ts=[np.ascontiguousarray(z_,float).copy() for z_ in(r,v,l,q,ts)];ids=np.ascontiguousarray(ids,np.int32).copy();tm=time.time()
L.run(n,P(r),P(v),P(l),P(q),P(ts),ids.ctypes.data_as(C.POINTER(C.c_int)),nc,D_(M),D_(a),D_(a0),D_(alpha),D_(g_("fric",alpha)),way,K,D_(t0),D_(h/TU),C.c_long(steps),C.c_long(every),8,P(rr),P(out),P(b),C.byref(cf),seed)
E1=energy(r,v,l,q,ids);O=out.reshape(ns,8,2);mb=M*(rr/(rr+a))**2;d=np.log10(G*(mb+O.sum(2))/rr**2/law);dj=np.log10(G*(mb+O[:,:,0])/rr**2/law);la=d[-100:]
dE=sum(E1.values())-sum(E0.values());book=-b[0]-b[1]+b[2];sc=max(abs(sum(E0.values())),b[0]+b[1],E0["kin"]);erg=1e10*1.989e33*1e10;I=lambda k:float(O[-1,-1,k]);jo=ids>=0
res=dict(test=test,ft=ft,a3=w3,a4=w4,M=M,n=n,h=h,K=K,seed=seed,alpha=alpha,recoil=g_('recoil',0),edge=round(edge,1),radii=rr.round(1).tolist(),mean=la.mean(0).round(3).tolist(),swing=np.ptp(la,axis=0).round(3).tolist(),R1=bool((abs(la.mean(0))<=.1).all()),R1_068=bool((abs(la.mean(0))<=.068).all()),within_r8_charge=[I(0),I(1)],loose_share_r8=I(1)/max(I(0)+I(1),1e-9),loose_by_radius=(O[-100:,:,1].mean(0)/np.maximum(O[-100:].sum(2).mean(0),1e-9)).round(3).tolist(),joined=float(q[jo].sum()),wanted_joined=X*M,total=float(q.sum()),E_start=E0,E_end=E1,dE=dE,book=book,miss=(dE-book)/sc,lost_friction_erg=b[0]*erg,join_kin_erg=b[1]*erg,join_push_erg=b[2]*erg,join_surplus_erg=b[3]*erg,join_supplied_erg=b[4]*erg,net_lost_erg=(b[0]+b[1]-b[2])*erg,njoin=int(b[5]),cap=cf.value,without_loose=dj[-100:].mean(0).round(3).tolist(),series=[d[int(i)].round(3).tolist() for i in np.linspace(0,ns-1,9)],sec=round(time.time()-tm,1))
if "hist" in o:res["hist"]=o["hist"]
open(H+"/parts/"+o.get("out",test)+".jsonl","a").write(json.dumps(res)+"\n");print({k:res[k] for k in("test","ft","a3","a4","mean","R1","loose_by_radius","joined","within_r8_charge","miss","net_lost_erg","join_surplus_erg","join_supplied_erg","njoin","cap","sec")})
