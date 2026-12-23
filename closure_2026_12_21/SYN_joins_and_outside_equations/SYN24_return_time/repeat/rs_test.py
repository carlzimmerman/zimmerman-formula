"""checks of the inputs and the field: density given back by the speeds, field against direct sums"""
from rs_lib import *
import time
out=open(HERE+"/parts/rs_test.out","w")
def say(*a): print(*a,flush=True); print(*a,file=out)
say("today: distance %.2f out %.1f sideways %.1f"%(D0,VR0,VT0))
rng=np.random.default_rng(1)
for ft in ("can","alt"):
    for D in (200,300): say(ft,"D",D,"r_t %.1f"%r_tidal(ft,D),"halo mass to r_t",round(float(halo_table(ft,1,r_tidal(ft,D))[-1]),2),"MW halo",round(float(halo_table(ft,0,400)[-1]),1))
    for k,c in ((0,400.),(1,r_tidal(ft,250))):
        x,v,m,S=halo_tracers(ft,k,c,100000,rng); q=S.r>1; rr=np.linalg.norm(x,axis=1); say(ft,k,'mass used / table inside 20,50,80,100,200,400:',[round(float(m[rr<a].sum()/np.interp(min(a,c),TR,halo_table(ft,k,c))),4) for a in (20,50,80,100,200,400)]); say(ft,k,"density error rms %.4f max %.3f at %.1f kpc; rms inside 0.95 cut %.4f"%(S.err[q].std(),abs(S.err[q]).max(),S.r[q][abs(S.err[q]).argmax()],S.err[q&(S.r<.95*c)].std()))
    x,v,m,S=star_tracers(ft,20000,rng); q=S.r<1500; say(ft,"stars density error rms %.4f max %.3f"%(S.err[q].std(),abs(S.err[q]).max()),"speed per axis at 40-120: %.1f"%np.sqrt((v[(np.linalg.norm(x,axis=1)>40)&(np.linalg.norm(x,axis=1)<120)]**2).mean()))
x,v,m,S=halo_tracers("can",0,400.,350000,rng); x=x*np.array([1.,1.2,.8])+np.array([3.,-5,2])
xs=mx.array(x.astype(np.float32)); ms=mx.array(m.astype(np.float32)); c=mx.array(np.zeros(3,np.float32)); p=iso(60,rng)*np.geomspace(15,500,60)[:,None]
d=np.array([-(G*m[:,None]*(q-x)/((((q-x)**2).sum(1)+9.)**1.5)[:,None]).sum(0) for q in p])
for L in (4,6,8):
    F=Field(L); tb=F.tables(xs,ms,c); a=np.array(F.acc(mx.array(p.astype(np.float32)),c,tb)); e=np.linalg.norm(a-d,axis=1)/np.linalg.norm(d,axis=1); say("order",L,"field against the direct sum (squashed, shifted halo, points beyond 15 kpc): median %.4f, 90 per cent %.4f, max %.4f"%(np.median(e),np.quantile(e,.9),e.max()))
    mx.eval(F.acc(xs,c,tb)); t=time.time()
    for i in range(20): tb=F.tables(xs,ms,c); mx.eval(F.acc(xs,c,tb))
    say("   seconds a step",round((time.time()-t)/20,4))
