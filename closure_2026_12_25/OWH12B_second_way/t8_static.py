"""Q4: static halo, weak field.  Law, edge of the law, form A solved as a boundary problem, form A against form B when not round, two kinds."""
import numpy as np
from scipy.optimize import brentq,minimize
from scipy.linalg import solve_banded
G,a0,Ms,kpc=6.6743e-11,9.3603e-11,1.98892e30,3.0856776e19; eps=.003; D0=.08/1.08
Dof=lambda E:E/(1+E)+eps*E
def Eof(D): B=1+eps-D; return (-B+np.sqrt(B*B+4*eps*D))/(2*eps)
E0=Eof(D0); print(f"push starts at D0={D0:.6f}, E0={E0:.6f}: calm charge can rest only where g > {E0:.5f} a0, that is g_N > {E0-D0:.6f} a0")
law=lambda x: x*(x/(1+x)-eps)                   # g_N/a0 for g/a0 = x
inv=lambda y: brentq(lambda x:law(x)-y,.05,1e9)
print("g_N/a0 -> g/a0 (law) , sqrt(g_N a0)/a0, (g-g_N)/a0"); 
for y in (.0057,.01,.03,.1,.3,1,10,100,1e4): x=inv(y); print(f"   {y:<8g} {x:.6g}  {y**.5:.5g}  {x-y:.5g}")
M,b=1e10*Ms,2*kpc; n=20000; rf=np.linspace(0,60*kpc,n+1); r=.5*(rf[1:]+rf[:-1]); dr=rf[1]
gN=lambda r:G*M*r/(r*r+b*b)**1.5
y=gN(rf[1:])/a0; ok=y>law(E0); g=np.full(n,np.nan); g[ok]=[inv(t) for t in y[ok]]; r1,r2=rf[1:][ok].min(),rf[1:][ok].max()
print(f"law holds from {r1/kpc:.3f} to {r2/kpc:.2f} kpc for a round 1e10 Msun lump, scale 2 kpc")
Mc=np.zeros(n+1); Mc[1:][ok]=rf[1:][ok]**2*a0*Dof(g[ok])/G; j=np.where(rf==r2)[0][0]; rr=rf[:j+1]; m=Mc[:j+1]; vol=4*np.pi*(rr[1:]**3-rr[:-1]**3)/3; rho=np.diff(m)/vol
q0=np.where(rr[1:]>r1)[0]; print("   calm density positive everywhere there:",bool((rho[q0]>0).all()),f"; {rho[q0[0]]*kpc**3/Ms:.3g} inside to {rho[-1]*kpc**3/Ms:.3g} Msun/kpc^3 at the edge; calm/ordinary mass at the edge {m[-1]/(gN(r2)*r2**2/G):.2f}")
# form A as a boundary problem from the centre out: lap chi = -rho_calm, then lap y = div(W' n), nothing assumed about y' = W'
A=rr**2; h=rr[1]; N=j
def lapsolve(src_flux_diff):                   # unknown on shells; no area at the centre; value 0 at the outer face
    ab=np.zeros((3,N)); fi=A[1:-1]/h; ab[1,:-1]-=fi; ab[1,1:]-=fi; ab[0,1:]=fi; ab[2,:-1]=fi; ab[1,-1]-=A[-1]/(h/2)
    u=solve_banded((1,1),ab,src_flux_diff); return np.append(np.append(0,np.diff(u)/h),-u[-1]/(h/2))
chip=lapsolve(-rho*vol/(4*np.pi)); D_=4*np.pi*G*np.abs(chip)/a0; push=np.where(D_>=D0*(1-1e-9),a0*Eof(D_),0)*np.sign(chip)
Yp=lapsolve(np.diff(A*push)); f=slice(int(q0[0])+1,-1); tot=gN(rr[1:])+G*m[1:]/rr[1:]**2; tot=np.append(0,tot)
print(f"   form A: largest |y' - W'|/|W'| {np.abs(Yp[f]/push[f]-1).max():.1e}; largest |push - pull|/pull {np.abs(-Yp[f]/tot[f]-1).max():.1e}  (form B sets y' = W' outright)")
print("not round: lumps in a periodic box, same charge, push of form A against form B")
n=32; x,z=np.meshgrid(np.arange(n)/n*2*np.pi,np.arange(n)/n*2*np.pi,indexing="ij"); k=np.fft.fftfreq(n,1/n); k[n//2]=0; kx,kz=np.meshgrid(k,k,indexing="ij"); k2=kx**2+kz**2; ik2=np.where(k2>0,1/np.where(k2>0,k2,1),0)
ift=lambda a:np.fft.ifft2(a).real; ft=np.fft.fft2; gx=lambda a:ift(1j*kx*ft(a)); gz=lambda a:ift(1j*kz*ft(a)); il=lambda a:ift(-ik2*ft(a))
W=lambda D:(lambda e:np.log(1+e)+1/(1+e)-1+eps*e*e/2)(Eof(D))
for amp in (.1,.3,.6):
    dr_=np.cos(x+.3)*np.cos(z)+.8*np.sin(2*z-x)+.6*np.cos(2*x+z); c=il(-dr_)*amp; P=(.5+gx(c),.3+gz(c)); D=np.hypot(*P); s=Eof(D)/D; y=il(gx(s*P[0])+gz(s*P[1])); FA=(gx(y),gz(y)); m0=((s*P[0]).mean(),(s*P[1]).mean())
    def fg(p):
        p=p.reshape(n,n); px,pz=P[0]-gz(p),P[1]+gx(p); D=np.hypot(px,pz); q=Eof(D)/D; return W(D).mean()*1e3,((gz(q*px)-gx(q*pz))/n**2*1e3).ravel()
    p=minimize(fg,np.zeros(n*n),jac=True,method="L-BFGS-B",options=dict(maxiter=5000,ftol=1e-16,gtol=1e-12,maxcor=40)).x.reshape(n,n)
    px,pz=P[0]-gz(p),P[1]+gx(p); D=np.hypot(px,pz); q=Eof(D)/D; FB=(q*px-(q*px).mean(),q*pz-(q*pz).mean())
    print(f"   lump strength {amp}: rms(push A - push B)/rms(push A) = {np.sqrt(((FA[0]-FB[0])**2+(FA[1]-FB[1])**2).mean()/(FA[0]**2+FA[1]**2).mean()):.3f}; form A's push against the local W' n: {np.sqrt(((FA[0]+m0[0]-s*P[0])**2+(FA[1]+m0[1]-s*P[1])**2).mean()/(FA[0]**2+FA[1]**2).mean()):.3f}")
print("two or more kinds resting around the same centre: g_N = g - K a D(g/a)")
for K in (1,2,3):
    xs=np.geomspace(E0,1e4,200000); y=xs-K*Dof(xs); bad=xs[y<=0]; o=[]
    for t in (.01,.1,1,10): o.append(f"{brentq(lambda x:x-K*Dof(x)-t,max(E0,bad.max() if len(bad) else E0),1e6):.4g}")
    print(f"   K={K}: g/a0 at g_N/a0=.01,.1,1,10:",o,f"  no rest for g below {bad.max() if len(bad) else E0:.4g} a0")
