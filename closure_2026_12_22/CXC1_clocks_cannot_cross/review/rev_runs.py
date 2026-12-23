"""Hostile review of CXC1: extra collisions with the lane's own solver, written only into review/runs. args: name n R b vf bcg cold"""
import sys, os
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
import numpy as np, mlx.core as mx, cxc1_core as C, cxc1_run as R
R.RUNS=os.path.join(HERE,'runs')
name,n,Rr,b,vf,bcg,cold=sys.argv[1],*map(float,sys.argv[2:7]),sys.argv[7]
G=float(sys.argv[8]) if len(sys.argv)>8 else 1.0
if bcg>0:                       # each central galaxy gets a mass (1e14 Msun), felt by everything and seen by the lens
    old=C.Sim._force; oldm=C.Sim.maps
    def _force(self):
        cor=C.corners(self.x[:self.ng],self.shape,self.dx); self.star=C.deposit(cor,mx.full((self.ng,),bcg),self.N,self.dx)
        self.rho_c=self.cold_rho(); self.g,self.phi=self.grav.acc(self.rho_c+self.gas.U[:self.N]+self.star); self.cor=C.corners(self.x,self.shape,self.dx); self.ap=C.interp(self.g,self.cor)
    def maps(self):
        c,g,x=oldm(self); return c+np.array(self.star).reshape(self.shape).sum(2)*self.dx,g,x
    C.Sim._force=_force; C.Sim.maps=maps
AP=[]; om2=C.Sim.maps
def maps2(self):                # total mass inside 150 kpc of each galaxy and of the middle between them (1e14 Msun)
    m=om2(self); t=m[0]+m[1]; x=np.array(self.x[:2]); X,Y=np.meshgrid(*[(np.arange(k)+.5-k/2)*self.dx for k in self.shape[:2]],indexing='ij')
    AP.append((1000*np.linalg.norm(x[1]-x[0]),*[float(t[np.hypot(X-p[0],Y-p[1])<.15].sum()*self.dx**2) for p in (x[0],x[1],.5*(x[0]+x[1]))])); return m
C.Sim.maps=maps2
s=dict(n=n,R=Rr,b=b,vote=False,pair='bullet',cold=cold,G=G,vf=vf,dx=None); o=R.run(name,s)
F=[(w['sep'],np.mean([h['f'] for h in w['halves']])) for w in o['rows'] if 500<=w['sep']<=1000 and all(h['s']>=100 for h in w['halves'])]
if F: f=np.array(F)[:,1]; print('   usable rows %d: f min %.2f median %.2f max %.2f'%(len(f),f.min(),np.median(f),f.max()),flush=True)

a=[q for q in AP if 500<=q[0]<=1000]
for q in a[::max(1,len(a)//4)]: print('   apart %.0f: mass inside 150 kpc of galaxy A %.2f, of B %.2f, of the middle %.2f'%q,flush=True)
