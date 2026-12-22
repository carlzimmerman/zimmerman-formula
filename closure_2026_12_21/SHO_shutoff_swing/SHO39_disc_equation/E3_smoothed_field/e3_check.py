"""checks: l -> 0, point mass beyond l, l far above the disc, the discrete gradient. python e3_check.py"""
import e3_core as E, numpy as np, s39_ideal as I; S=E.S; A0=I.A0
g,m=I.disc("exp",3.,.3,.3*A0*9/S.G); R=I.RR*3.; q=g.gplane(g.qumond(m,A0),R); f=lambda e,M=m,gr=g,r=R:gr.gplane(e(gr,M,A0),r)
print("volume / exact",E.vol(g).sum()/(2*np.pi/3*(g.rf[-1]**3-g.rf[0]**3)))
for l in (0,.03): print("l",l,"max |g/quasi-linear - 1|",abs(f(E.fixed(l))/q-1).max())
Mt=1e10; h=S.Grid(1e-3,3e4,300,24); p=np.zeros((300,24)); w=h.dc/h.dc.sum(); p[0]=w*Mt/2; r=np.array([.3,1,2,3,5,10,20,40,100.]); N=S.G*Mt/r**2; ex=S.nu_s(N/A0)*N
print("point mass, l = 1 kpc, extra pull over the law's, r",r)
for n,e in [("no smoothing",E.fixed(0)),("read+response",E.fixed(1.)),("read only",E.fixed(1.,resp=False)),("response only",E.fixed(1.,read=False)),("Gauss-like n=4",E.fixed(1.,4)),("sharpen a=2",E.fixed(1.,a=2.)),("sharpen 1.3",E.fixed(1.,a=1.3))]+[(k+" c=.5",E.local(k,.5)) for k in ("pot","grad","mix","rM","low")]: print(f"{n:16s}",np.round((f(e,p,h,r)-N)/(ex-N),3))
# far smoothing: disc much smaller than l against a point mass smoothed by l
l=30.; P=h.newton(p); d=g.gplane(E.fixed(l)(g,m,A0)-g.newton(m),R); M0=2*m.sum(); p2=p*M0/Mt; e=h.gplane(E.fixed(l)(h,p2,A0)-h.newton(p2),R); print("l = 10 disc lengths: extra of disc / extra of smoothed point mass",np.round(d/e,3))
# transposed derivative of l^2 against finite differences
rng=np.random.default_rng(0); P=g.newton(m).ravel(); d=P*.3*np.sin(3*np.log(np.repeat(g.rc,g.nt)))*np.cos(np.tile(g.tc,g.nr))**2; v=E.vol(g)*np.exp(-np.repeat(g.rc,g.nt)/5)
for k in ("pot","grad","mix","rM","low"): h_=1e-5; a=(v@(E.length(k,.5,g,P+h_*d,A0)[0]-E.length(k,.5,g,P-h_*d,A0)[0]))/2/h_; b=E.length(k,.5,g,P,A0)[1](v)@d; print("gradient",k,a,b,a/b-1)
