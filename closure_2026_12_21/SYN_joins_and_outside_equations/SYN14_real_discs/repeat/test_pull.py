from pull import *; import time
rng=np.random.default_rng(1); a0=A0["canonical"]; L=Law("canonical",screen=False)
print("two-body check, no reach limit, single draws (12 of them): shell method / exact deep force minus half Newton")
for M1,M2,r in [(1e10,1e10,1.),(1e10,1e11,1.),(1e10,1e12,1.),(1e11,1e10,1.),(1e10,1e9,1.),(1e10,1e10,.1),(1e10,1e11,.2),(1e10,1e13,1.)]:
    n=rng.normal(size=3); n/=np.linalg.norm(n); pos=np.array([[0,0,0],r*n]); M=np.array([M1,M2])
    v=np.array([L.h(pos,M,M,rng,0.02*r*min(1,np.sqrt(M1/M2)),300*r,eps=0)  for _ in range(12)]); al=v@n; pe=np.linalg.norm(v-al[:,None]*n,axis=1)
    d,e=twobody(M1,M2,r,a0); print("M1 %.0e M2 %.0e r %.1f  mean ratio %.4f  scatter per draw %.4f  sideways %.4f  (deep alone: %.4f)"%(M1,M2,r,al.mean()/e,al.std()/e,pe.mean()/e,al.mean()/d))
t=time.time(); n=60; p=rng.normal(size=(n,3))*2; p[0]=0; m=10**rng.uniform(9,11,n); S=Law("canonical")
v=np.array([S.h(p,m,m,rng,.005,8) for _ in range(10)]); print("60 bodies: %.3f s per draw"%((time.time()-t)/10),v.mean(0),v.std(0))
S2=Law("canonical",nth=30,nph=60); v=np.array([S2.h(p,m,m,rng,.001,8,dl=.03) for _ in range(5)]); print("fine",v.mean(0),v.std(0))
