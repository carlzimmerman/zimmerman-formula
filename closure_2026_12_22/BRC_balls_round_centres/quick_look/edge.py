"""Where the infall of a lone group stops today (zero-velocity radius) under T2: d2r/dt2 = -max-type pull + Lambda term; shells of fixed enclosed mass M around a compact group. Flat, H0 70, Om 0.3 (two more H0 values). T2 pull on everything = D [law(sig N)-N]_+, D = (1 + rho_mean/rho_s)^-3/2, N of the lump less the mean."""
import math,numpy as np
G=4.30091e-6; KP=3.0857e19; A0=dict(canonical=9.3603e-11*KP/1e6,alt=1.1312e-10*KP/1e6); law=lambda b,a: b/2+math.sqrt(b*b/4+a*b); GYR=3.15576e16/3.0857e16      # kpc/(km/s) per Gyr -> 1.0227
def edge(M,a0,sig,H0=70.,Om=.3,t2=True,X2=1.):
    """radius (Mpc) where a shell stands still today: shells start on the early expansion with a small overdensity set by M; all mass M counted inside the shell, growing halo ignored"""
    h0=H0/1e3; rb0=3*h0*h0*Om/(8*math.pi*G); L=h0*h0*(1-Om); tH=1/h0
    age=2/(3*math.sqrt(1-Om))*math.asinh(math.sqrt((1-Om)/Om))/h0; a_=lambda t:(Om/(1-Om))**(1/3)*math.sinh(1.5*math.sqrt(1-Om)*h0*t)**(2/3)
    def fly(d):
        """shell with mean overdensity d at a=0.02 (growing mode): time and radius of turnaround"""
        ai=.02; ti=math.asinh(math.sqrt((1-Om)/Om)*ai**1.5)*2/(3*math.sqrt(1-Om))/h0; rhob=rb0/ai**3; r=(3*M/(4*math.pi*rhob*(1+d)))**(1/3); H=h0*math.sqrt(Om/ai**3+1-Om); v=H*r*(1-d/3); t=ti
        def acc(r,t):
            rm=rb0/a_(t)**3; N=G*M/r**2; g=N
            if t2: Mx=max(M-4/3*math.pi*rm*r**3,0); n=G*Mx/r**2; rs=Mx*(2*math.pi*r*r/3)**-1.5; D=(rs/(rs+X2*rm))**1.5 if Mx>0 else 0; g+=D*max(law(sig*n,a0)-n,0) if n>0 else 0
            return -g+L*r
        while v>0 and t<3*age:
            dt=min(.004*t,.01*r/abs(v)+1e-9); k1=acc(r,t); vh=v+k1*dt/2; r2=r+vh*dt; k2=acc(r2,t+dt); v2=vh+k2*dt/2
            if v2<=0: f=v/(v-v2); return t+f*dt,r+f*(r2-r)
            r,v,t=r2,v2,t+dt
        return 9*age,r
    lo,hi=.002,1.5
    for _ in range(45):
        m=math.sqrt(lo*hi); T,R=fly(m)
        if T>age: lo=m
        else: hi=m
    return R/1e3,G*M/R**2/a0
if __name__=="__main__":
    print("known answer: Newton with Lambda, M = 1.9e12 -> R0 0.96 Mpc in print (Karachentsev et al. 2009). Here: %.3f (H0 72, Om 0.24)"%edge(1.9e12,1,0,72.,.24,False)[0])
    for M,n in ((1.9e12,"Local Group, mass that Newton needs"),(3e12,"Local Group, sum of counted halos"),(8e14,"Virgo")):
        o=["%s, M = %.1e: Newton %.2f"%(n,M,edge(M,1,0,t2=False)[0])]
        for f,a0 in A0.items():
            for s in (.03,.05): o.append("%s sigma %.2f: %.2f"%(f,s,edge(M,a0,s)[0]))
        print(" | ".join(o),flush=True)
