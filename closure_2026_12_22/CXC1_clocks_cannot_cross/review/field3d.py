"""Review: the clock as ONE FIELD in three dimensions. Velocity = slope of phi, d_t phi = -(v^2/2 + h + Phi), d_t rho = -div(rho v).
Smooth flow: the same equations as cxc1_core. At a shock: phi stays continuous (Hamilton-Jacobi, viscosity solution), momentum is NOT kept.
Gas, gravity, start state, maps and lag ratio are the lane's own. args: name n R b [alone]"""
import sys, os
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
import numpy as np, mlx.core as mx, cxc1_core as C, cxc1_run as R
EPS=float(os.environ.get('EPS','1e-3')); R0=[1.0]
R.RUNS=os.path.join(HERE,'runs')
def sh(a,k,ax):
    n=a.shape[ax]; return mx.take(a,mx.clip(mx.arange(n)+k,0,n-1),axis=ax)
def vl(a,b): p=a*b; return mx.where(p>0,2*p/(a+b+mx.where(p>0,0.0,1.0)),0.0)
class Field:
    def __init__(s,rho,phi,shape,Cn,n,dx,rf): s.r,s.p,s.shape,s.C,s.n,s.dx,s.rf,s.Phi=rho,phi,shape,Cn,n,dx,rf,None
    @property
    def U(s):
        v=[(sh(s.p,1,a)-sh(s.p,-1,a))/(2*s.dx) for a in range(3)]; return mx.concatenate([s.r.reshape(-1)]+[(s.r*q).reshape(-1) for q in v])
    def h(s,r): return (mx.maximum(r,0)/s.C)**(1/s.n)
    def speed(s):
        v=sum(mx.abs(sh(s.p,1,a)-s.p)/s.dx for a in range(3)); return mx.max(mx.where(s.r>1e-4*mx.max(s.r),v,0)+3*mx.sqrt(s.h(s.r)/s.n))
    def rhs(s,r,p):
        dx=s.dx; h=s.h(r); c=mx.sqrt(h/s.n); H=h; dr=0
        for a in range(3):
            d=(sh(p,1,a)-p)/dx; dm=(p-sh(p,-1,a))/dx; dd=vl(d-dm,sh(d,1,a)-d); dl=vl(dm-sh(dm,-1,a),d-dm)
            pp=d-.5*dd; pm=dm+.5*dl; al=mx.maximum(mx.abs(pp),mx.abs(pm))+c; H=H+.5*(.5*(pp+pm))**2-.5*al*(pp-pm)*.5
            sl=vl(r-sh(r,-1,a),sh(r,1,a)-r); L=r+.5*sl; Rr=sh(r,1,a)-.5*sh(sl,1,a); af=mx.abs(d)+mx.maximum(c,sh(c,1,a)); f=.5*(L+Rr)*d-.5*af*(Rr-L)
            dr=dr-(f-sh(f,-1,a))/dx
        return dr,-H
    def step(s,lam):
        dt=lam*s.dx; a,b=s.rhs(s.r,s.p); r1=mx.maximum(s.r+dt*a,s.rf); p1=s.p+dt*b; a,b=s.rhs(r1,p1); s.r=mx.maximum(.5*(s.r+r1+dt*a),s.rf); s.p=.5*(s.p+p1+dt*b); s.fill()
    def fill(s):
        ok=(s.r>EPS*R0[0]).astype(mx.float32); p=s.p     # vacuum has no phi of its own: go on with the slope of the matter next to it
        for _ in range(4):
            w=0; q=0
            for a in range(3):
                for k in (1,-1): m=sh(ok,k,a)*sh(ok,2*k,a); w=w+m; q=q+m*(2*sh(p,k,a)-sh(p,2*k,a))
            new=(ok<.5)&(w>0); p=mx.where(new,q/mx.maximum(w,1.0),p); ok=mx.where(new,1.0,ok)
        s.p=p
    def kick(s,g,dt): s.p=s.p-s.Phi*dt
class SimF(C.Sim):
    def __init__(s,halos,box,dx,cold='clock',G=C.G0,npart=0,**k):
        s.fld=None; super().__init__(halos,box,dx,cold='clock',G=G,**k); n=halos[0][0]['n']; Cs=[h[0]['C'] for h in halos]; print('   C of the two halos',Cs,flush=True)
        X=(np.arange(s.shape[0])+.5-s.shape[0]/2)*dx; rc=np.array(s.clock.U[:s.N]).reshape(s.shape)
        if len(halos)==2:
            xa,xb=halos[0][1][0],halos[1][1][0]; m=.5*(xa+xb); va,vb=halos[0][2][0],halos[1][2][0]; ph=np.where(X<m,va*(X-m),vb*(X-m))
        else: ph=0*X
        w=[h[0]['Mc'] for h in halos]; Cn=float(np.average(Cs,weights=w)); f=lambda a: mx.array(a.astype(np.float32))
        s.clock=Field(f(rc),f(np.broadcast_to(ph[:,None,None],s.shape).copy()),s.shape,Cn,n,dx,s.rfc); s.fl[0]=s.clock; R0[0]=float(rc.max()); s._force()
    def _force(s): super()._force(); (setattr(s.clock,'Phi',s.phi) if isinstance(s.clock,Field) else None)
    def step(s,cfl=.4,dtmax=.006):
        dt=super().step(cfl,dtmax); s.nstep%40==0 and print('   step %d t %.3f dt %.4f sep %.3f'%(s.nstep,s.t,dt,float(mx.sqrt(mx.sum((s.x[1]-s.x[0])**2)))),flush=True); mx.eval(s.clock.r,s.clock.p,s.clock.Phi); return dt
if os.environ.get('DX'): R.cell=lambda s: float(os.environ['DX'])
name,n,Rr,b=sys.argv[1],*map(float,sys.argv[2:5])
if len(sys.argv)>5:
    H=C.halo_lens(n,Rr,3.5,.15); dx=R.cell(dict(n=n,R=Rr,dx=None)); s=SimF([(H,(0,0,0),(0,0,0))],[2.6]*3,dx,nswarm=10); c0=C.smooth(s.maps()[0],dx,.05).max(); m0=s.totals()[0]
    while s.t<.35: s.step()
    print('alone: central column x %.3f, mass x %.4f'%(C.smooth(s.maps()[0],dx,.05).max()/c0,s.totals()[0]/m0)); sys.exit()
C.Sim=SimF; o=R.run(name,dict(n=n,R=Rr,b=b,vote=False,pair='bullet',cold='clock',G=1.0,vf=1.0,dx='fine' if 'fine' in name else None))
for w in o['rows'][::max(1,len(o['rows'])//14)]: print('   t%.2f sep%5.0f peaks%d'%(w['t'],w['sep'],w['npeaks']),' '.join('d%4.0f s%4.0f f%.2f'%(q['d'],q['s'],q['f']) for q in w['halves']))
