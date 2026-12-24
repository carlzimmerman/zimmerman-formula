"""Large Magellanic Cloud on paper (today's place and speed: Kallivayalil and others 2013, from memory) and two deciding numbers in SI"""
from hps1b import *
x=np.array([-1.,-41.,-28.]); v=np.array([-57.,-226.,221.]); Mo=3.2e9
for f in A0:
    H=Host(f); a0=A0[f]; t,X,V=orbit(H,x,v,10/GYR,back=True,stop=True); T=t[-1]; re=H.edge*np.sqrt(Mo/6.6e10)
    r=np.linspace(1,60,6000); e=solve_e(G*Mo/(r+1.5)**2/a0); own=np.where(r<re,a0*e,(1+12.5)*G*Mo/r**2); gh=np.linalg.norm(H.acc(x))
    fo=1/13.5; y,w=X[-1].copy(),V[-1].copy(); n=2000; dt=T/n
    for i in range(n): w=w+dt*fo*H.acc(y); y=y+dt*w
    print(f"{f}: inside {T*GYR:.2f} Gyr; own edge {re:.0f} kpc; host's pull there now {gh:.0f}, own pull larger inside {r[own>gh].max():.1f} kpc; if it goes with its charge it is {np.linalg.norm(y-x):.0f} kpc from the orbit without the push, and {np.linalg.norm(w-v):.0f} km/s off in speed")
print('SI, by hand:')
kpc=3.0857e19; Msun=1.98847e30; Gs=6.6743e-11; myr=3.15576e13
for f,a in (('canonical',9.3603e-11),('alt',1.1312e-10)):
    e=.0741/(1-.0741); gh=e*a
    print(f"{f}: host's pull where satellites come in, D0/(1-D0) a0 = {gh:.3e} m/s^2; bare time for Draco's charge to slide by R_h=0.257 kpc: sqrt(2 R/g) = {np.sqrt(2*.257*kpc/gh)/myr:.0f} Myr; by its whole charge ball (1.54 kpc): {np.sqrt(2*1.54*kpc/gh)/myr:.0f} Myr")
    M=6e5*Msun; R=.257*kpc; gN=Gs*M*R/(2*R*R)**1.5; g=.5*(gN+np.sqrt(gN**2+4*a*gN)); s=9.6e3
    print(f"{f}: Draco: pull its stars' speeds ask for near R_h, 3 s^2/(1.31 R_h) = {3*s*s/(1.31*R):.2e}; pull of its stars alone there {gN:.2e} m/s^2 = {gN/a:.4f} a0; host's pull at Draco today (82 kpc) = {np.sqrt(a*Gs*6.6e10*Msun)/(82*kpc):.2e} m/s^2: {np.sqrt(a*Gs*6.6e10*Msun)/(82*kpc)/gN:.0f} times the pull of its own stars")
