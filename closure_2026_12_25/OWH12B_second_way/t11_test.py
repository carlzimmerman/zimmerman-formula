"""Checks of t11_box.py: exact partners; every condition is a zero slope of the one function G (slopes by automatic differentiation, not by the solver's own formulas);
the lapse equation against the known one, -D^2 N + N [k_ij k^ij + 4 pi G (E + S)] = even, by an independent finite-difference form (psi = 1, k = 1)."""
from t11_box import *
b=Box(12,1,2,1); q=np.random.default_rng(1).normal(size=(12,12)); P=np.random.default_rng(2).normal(size=(2,2,12,12))
print("divergence and gradient partners:",(P*b.grad(q)).sum()*b.A-(b.div_t(P)*q).sum(),"; stiffness:",np.abs(b.div_t(b.grad(q)).ravel()-b.K@q.ravel()).max())
for kw in (dict(R=1,a=2,V=1),dict(R=1,a=2,V=1,k=1.),dict(R=1,a=2,V=1,k=3.6,true=True)):
    b=Box(12,**kw); h=b.together(1+0*b.x,np.zeros((2,2,12,12))); v=torch.tensor(b.pack(),requires_grad=True); g,=torch.autograd.grad(b.G(v),v); g=g.numpy()
    print(kw,"slopes of G:",{k:"%.0e"%(np.abs(g[s]).max() if s.stop>s.start else 0) for k,s in b.sl.items()})
    if not b.true:
        u2,uo2=(b.u**2).sum(0),(b.uo**2).sum(0); en,eo=np.sqrt(1+u2),np.sqrt(1+uo2); gm=np.sqrt((b.g**2).sum(0))*b.a; Pm=np.sqrt((b.P**2).sum(0))*b.a; W=b.Wt(b.P); NT=b.avg(b.N)
        loc=b.N*(b.A2+b.k**2/3+b.rc*(en+u2/en)+b.ro*(eo+uo2/eo))+3*b.nu*b.y*b.a+b.nodesum((2*gm*Pm-3*NT*W)*b.A)/b.m+b.N*b.nodesum(W*b.A)/b.m; L=(b.K@b.N.ravel()).reshape(12,12)/b.m+loc
        print("   known lapse equation: left side over the slice from %.10f to %.10f"%(L.min(),L.max()))
