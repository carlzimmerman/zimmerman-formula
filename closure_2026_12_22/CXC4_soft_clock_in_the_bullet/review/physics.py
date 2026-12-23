"""review: (1) the closed form of the clock's term against the frozen formulas; (2) the hold equation of the resting halo from the stored halos; (3) the fall bound with other starts; (4) the streams' start at the speeds of the clock's kind passes. One core, no collision."""
import numpy as np, math, glob
G=.430091;A0=dict(canonical=2.888307771,alt=3.49054384);BIG="_external_data/cxc4/"
from scipy.optimize import brentq
def closed(u,S,th):
    q=S*S/(2*th);u1=brentq(lambda x:x-np.log1p(x)-(x/(1+x))**2/2-q,1e-9,1e9);uc=u1*u1/(1+u1)
    if u<uc:s=th*u/(1+u);w=1
    elif u<u1:s=th*(uc-u*u/(1+u));w=(u1-u)/(u1-uc)
    else:s=0;w=0
    return s,w,u1,uc
print("(1) s joins at uc and u1:",[tuple(round(closed(u*(1+e),S,.5)[0],6) for e in(-1e-7,1e-7)) for S in(.3,3.) for u in closed(1.,S,.5)[2:]])
# u - A = u^2/(1+u): the C line s = th*(uc-(u-A))
u=1.7;print("   u-u/(1+u) = u^2/(1+u):",u-u/(1+u),u*u/(1+u))
# curl-free test: d s/dS at fixed u must equal -dw_S/du for a term that comes from one energy E(u,S): s=-dE/du, eta=dE/dS
for S,th in((1.,.5),(3.,.5),(2.,.25)):
    s,w,u1,uc=closed(1.,S,th);um=.5*(uc+u1);h=1e-5
    print("   S %g th %g: d s/dS %.5f, -d(S w)/du %.5f, +d(S w)/du %.5f"%(S,th,(closed(um,S+h,th)[0]-closed(um,S-h,th)[0])/2/h,-S*(closed(um+h,S,th)[1]-closed(um-h,S,th)[1])/2/h,S*(closed(um+h,S,th)[1]-closed(um-h,S,th)[1])/2/h))
print("(2) stored halos: r^2 a0 f(r) = G M_cold(r) + int mu^2 w psi r^2 dr (Gauss), worst from 100 kpc to 20 kpc inside the edge; and push = pull")
for mu in(3.5,5,8,10):
    z=np.load(BIG+"halo_mu%g_th0.5_canonical_0_g0.17_m1.npz"%mu);r=z["redge"];psi=z["psi"];p=z["push"];a0=A0["canonical"];M=np.r_[0,np.cumsum(z["rho"]*z["vol"])];Mg=np.r_[0,np.cumsum(z["rhog"]*z["vol"])]
    idx=np.where((r>1e-3)&(r<z["R"]-.02))[0];F=np.zeros(len(idx));S2=np.zeros(len(idx))
    for n,i in enumerate(idx): s,w,_,_=closed(p[i]/a0,mu*max(psi[i],1e-9)/a0,.5);x=p[i]/a0;F[n]=r[i]**2*a0*(x/(1+x)-s);S2[n]=mu*mu*w*psi[i]*r[i]**2
    I=np.r_[0,np.cumsum(.5*(S2[1:]+S2[:-1])*np.diff(r[idx]))];rhs=G*M[idx]+0-I;rhs2=G*M[idx]+I;k=r[idx]>.1
    print("   mu %g: with minus the w term %.3f, with plus %.3f; push/pull-1 worst %.4f; mass of the outer 25 kpc / cold mass %.2f"%(mu,np.max(np.abs(F[k]/rhs[k]-1)),np.max(np.abs(F[k]/rhs2[k]-1)),np.max(np.abs(p[idx][k]/(G*(M+Mg)[idx][k]/r[idx][k]**2)-1)),1-np.interp(float(z["R"])-.025,r,M)/M[-1]))
def ex(m,r,a0): g=G*m/r**2;return np.sqrt(g*g/4+g*a0)-g/2
def fall(M,Mb,a0,d,far): r=np.geomspace(d,far,20001);e=ex(Mb,r,a0);return math.sqrt(2*G*M*(1/d-1/far)+((e[1:]+e[:-1])*np.diff(r)).sum())
print("(3) fall to 2.02 Mpc")
for ft in A0:
  for mu in(5,8):
    h=[np.load(BIG+"halo_mu%g_th0.5_%s_%d_g0.17_m1.npz"%(mu,ft,i)) for i in(0,1)];M=sum(float(x["Mc"]+x["Mg"]) for x in h);b=[float(x["Mg"]) for x in h];Mb=sum(b);d=math.hypot(2,.3)
    r=np.geomspace(d,10,2000);print("  ",ft,"mu",mu,"M %.2f"%M,"twice the gas as one point is above the two pulls summed:",bool(np.all(ex(2*Mb,r,A0[ft])>=ex(b[0],r,A0[ft])+ex(b[1],r,A0[ft]))))
    print("     from 10 Mpc: page %.0f; with galaxies 2x1.5e12 %.0f; with 1.5e12 stars more as gas %.0f; Newton only %.0f; from 5 %.0f; 20 %.0f; 50 %.0f; with cluster mass 1.7e15 instead %.0f"%tuple(1e3*x for x in(fall(M,2*Mb,A0[ft],d,10),fall(M+.03,2*Mb+.06,A0[ft],d,10),fall(M,2*Mb+.12,A0[ft],d,10),fall(M,1e-9,A0[ft],d,10),fall(M,2*Mb,A0[ft],d,5),fall(M,2*Mb,A0[ft],d,20),fall(M,2*Mb,A0[ft],d,50),fall(17,2*Mb,A0[ft],d,10))))
    # time to fall
    R=np.linspace(10,d,20001)[1:-1];v=np.array([fall(M,2*Mb,A0[ft],q,10) for q in R[::200]]);t=float((200*(R[0]-R[1])/v).sum())*.97779;print("     time for that fall about %.0f Gyr"%t)
print("(4) streams: v0^2 = 3139^2 + v^2 - 2651^2 (energy kept; same orbit, 300 kpc)")
for v in(2700,3400,3600,3850,4400,4740,4976): print("   out at %d: start %.0f"%(v,1e3*math.sqrt(3.139**2+(v/1e3)**2-2.651**2)))
