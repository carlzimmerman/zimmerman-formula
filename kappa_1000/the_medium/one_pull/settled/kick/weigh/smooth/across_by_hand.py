# by hand: step shell of a group. e as a function of density t (in units of s0=Gm/r^3) for a wave ACROSS the pull; how far does the slope drop (dw), over the heat of the matter?
import numpy as np, math
G=4.49850e-6; ACC=3.0857e19/3.15576e16**2; a0=9.3603e-11/ACC
def pull(gb,gc,c,a): n=gb+(1-c)*gc; return n/2+np.sqrt(n*n/4+a*n)
def e_(c,a,A,gc): a=np.maximum(a,1e-9*a0); return c*A*gc-(a*A-a*a*np.log1p(A/a))
P={'cold first':lambda h:(np.minimum(1,2*h),a0*np.maximum(2*h-1,0)),'together':lambda h:(h,a0*h),'h^2':lambda h:(h,a0*h**2),'h^3':lambda h:(h,a0*h**3),'h^4':lambda h:(h,a0*h**4)}
def S(L,lo,hi): y=np.clip((L-lo*math.log(10))/((hi-lo)*math.log(10)),0,1); return 1-y*y*(3-2*y)
def X(m,r,fb,lo,hi,path,heat=.5):
    gb,gc=G*m*fb/r**2,G*m*(1-fb)/r**2; s0=G*m/r**3; best=0
    for L0 in np.linspace(lo,hi,41)*math.log(10):      # mass inside: any place in the step; same radius and pull
        k=math.exp(L0)/m; gB,gC,S0=gb*k,gc*k,s0*k; h0=S(L0,lo,hi); c,a=path(h0); A=pull(gB,gC,c,a)
        t=np.linspace(-.97,6,3000)                     # s=s0(1+t'), density along the wave: from empty to many times
        s2=.5*(1+(1+t)**2); e=e_(*path(S(L0-np.log(s2),lo,hi)),A,gC); w=np.gradient(e,t)/S0        # price of density, (kpc/Gyr)^2 (4 pi G rho = t s0)
        drop=np.max(np.maximum.accumulate(w)-w); best=max(best,drop/(heat*gB*r+heat*gC*r)*1.)
    return best
for lo,hi in ((12.32,12.72),(11.94,12.72)):
    for name,p in P.items():
        print(lo,hi,name,'light group, 100 kpc: %.2f'%X(3e12,100.,.06,lo,hi,p),'| heavy cluster, 60 kpc: %.2f'%X(3e12,60.,.15,lo,hi,p),'| lone 10^11.5, 400 kpc: %.2f'%X(3.4e12,400.,.15,lo,hi,p))
