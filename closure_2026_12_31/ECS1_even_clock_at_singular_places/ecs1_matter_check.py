"""ECS1, added after the matter sabotage was not seen by the page's known answers (DEPARTURES D1).
(a) momentum condition of Einstein's equations along an even slice: dC/dm = R sinh(psi), so C at the surface = Int R sinh(psi) dm
(b) an even slice has stationary volume: V = Int 4 pi R^2 sqrt(R_r^2 - t_r^2) dr, first change under t -> t + eps*bump, from the metric alone"""
import sys, numpy as np
import ecs1_core as E
if len(sys.argv)>1: E.MUT=sys.argv[1]
def volume_test(cl,sol,l1,l2,N=20001):
    l=np.linspace(l1,l2,N); d=sol.sol(l)[0]; x=(l-l1)/(l2-l1); bump=np.where((x>0)&(x<1),np.exp(-1/np.clip(x*(1-x),1e-9,None)+4),0.)
    def V(dd):
        g=[cl.geo(a,b) for a,b in zip(l,dd)]; R=np.array([q[5] for q in g]); Rl=np.array([q[7] for q in g])
        tl=np.gradient(dd,l,edge_order=2); return 4*np.pi*np.trapz(R**2*np.sqrt(Rl**2-tl**2),l)
    Rm=cl.geo(.5*(l1+l2),sol.sol(.5*(l1+l2))[0])[5]; V0=V(d); h=1e-3*Rm
    return (V(d+h*bump)-V(d-h*bump))/(2*h)*Rm/V0, (V(d+h*bump)-2*V0+V(d-h*bump))/h**2*Rm**2/V0
print("MUT =",E.MUT); print("cloud           centre's time left   C surface   Int R sinh dm   rel.diff   first change of volume   second change")
for n,b,fr in ((None,10,.3),(2,20,.3),(2,100,.05),(1,50,.1),(3,100,.02)):
    cl=E.Cloud(n,b); sol=E.from_centre(cl,-cl.ts0*fr,dense=True); r=E.finish(cl,sol)
    l=np.linspace(sol.t[0],sol.t[-1],200001); d,ps=sol.sol(l); m=[]; RR=[]
    for a,dd in zip(l[::20],d[::20]):
        g=cl.geo(a,dd); m.append(g[0]*g[1]); RR.append(g[5])
    I=np.trapz(np.array(m)*np.array(RR)*np.sinh(ps[::20]),l[::20]); f1,f2=volume_test(cl,sol,np.log(cl.b*.35),np.log(cl.b*.95))
    print("n=%-5s b=%-5g   %.5f            %.7f   %.7f     %+.1e      %+.2e                %+.3f"%(n,b,-sol.y[0,0],r['C'],I,I/r['C']-1,f1,f2))
