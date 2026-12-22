# planted check of T1 and T2: solve standing halos for made-up bodies, print edge*mu/pi and the core bound
import numpy as np
from scipy.integrate import solve_ivp
G=4.30091e-9; rng=np.random.default_rng(20261222)
def law(gn,a0,th):               # g(g+th a0)/(a0+g)=gn ; th=0 the law, th=1 Newton
    b=th*a0-gn; return 0.5*(-b+np.sqrt(b*b+4*gn*a0))
worst=0; wcore=0; n=0
for i in range(300):
    mu=10**rng.uniform(-0.3,1.2); a0=rng.choice([2888.,3491.])*1e3; th=rng.choice([0.,.5,.95,1.])
    Mb=10**rng.uniform(9,14.3); rb=10**rng.uniform(-2.5,0.)          # Hernquist-like baryons, Msun, Mpc
    psi0=10**rng.uniform(4.,7.3)
    def f(r,y):
        psi,m=y; gn=(G*Mb*r*r/(r+rb)**2+mu*mu*m)/(r*r); return [-law(gn,a0,th),max(psi,0)*r*r]
    ev=lambda r,y:y[0]; ev.terminal=True; ev.direction=-1
    s=solve_ivp(f,[1e-6,2*np.pi/mu],[psi0,psi0*1e-18/3],events=ev,rtol=1e-8,atol=1e-12,max_step=0.02*np.pi/mu)
    if len(s.t_events[0])==0: worst=9; print('NO EDGE',mu,Mb,psi0); continue
    R=s.t_events[0][0]; n+=1; worst=max(worst,R*mu/np.pi)
    wcore=max(wcore,np.max(s.y[1][1:]/(psi0*s.t[1:]**3/3)))
print('solved',n,'largest edge*mu/pi',round(worst,5),'(must be <=1)   largest core mass/bound',round(wcore,5),'(must be <=1)')
