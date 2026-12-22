from winlib import *
import time
from scipy.special import iv,kv
# control 1: exponential thin disc, Newton through the windows against Freeman
Md,Rd=1e10,3.; e=np.exp(np.linspace(math.log(.01),math.log(45),500)); rm=np.sqrt(e[1:]*e[:-1]); cum=lambda r:Md*(1-(1+r/Rd)*np.exp(-r/Rd)); m=np.diff(cum(e))
for n,q in ((150,Quad()),(250,Quad(140,24,64))):
    S=Src(.003,4e4,n); T=S.disc(rm,m); t=time.time()
    for r0 in (1.,3.,6.,12.,25.):
        R,rho,a,c=q.geom(r0); M=S.look(T,rho,a); y=r0/2/Rd; v2=2*A.G*Md/Rd*y*y*(iv(0,y)*kv(0,y)-iv(1,y)*kv(1,y))
        gN=v2/r0; o=[]
        for f,a0 in FOOT.items():
            ak=A.a0_kpc(a0); g=gN+q.pull(r0,R,wm(M,R,ak)); o.append(math.log10(g/(Q8.nu(gN/ak)*gN)))
        print(n,r0,"Newton win/exact %.4f"%(q.pull(r0,R,wn(M,R))/gN),"y %.3f"%(gN/ak),"log g_win/law",["%.4f"%z for z in o])
    print(time.time()-t)
# control 2: point-like sphere gives the law exactly; Plummer sphere
b=2.; e=np.exp(np.linspace(math.log(.01),math.log(400),600)); rm=np.sqrt(e[1:]*e[:-1]); m=np.diff(1e10*e**3/(e*e+b*b)**1.5)
S=Src(.003,4e4,200); q=Quad(120,20,48); T=S.ball(rm,m); Tp=S.ball(np.array([.02]),np.array([1e10]))
for r0 in (.5,2,6,20,60):
    R,rho,a,c=q.geom(r0); ak=A.a0_kpc(FOOT["canonical"]); gN=A.G*1e10*r0/(r0*r0+b*b)**1.5; gP=A.G*1e10/r0**2
    g=gN+q.pull(r0,R,wm(S.look(T,c,R),R,ak)); gp=gP+q.pull(r0,R,wm(S.look(Tp,c,R),R,ak))
    print("Plummer r",r0,"log win/law %.4f"%math.log10(g/(Q8.nu(gN/ak)*gN)),"  point %.4f"%math.log10(gp/(Q8.nu(gP/ak)*gP)), "y %.3f"%(gN/ak))
