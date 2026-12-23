"""BREAKER on LABEL, SI. 1: own push depth and own lower bound on Kc from one trial turn (theta = z). 2: weak pull in the early medium? 3: forces of the stiffness term early.
control (any argument): charge that attracts its like; the trial turn must then cost energy, exit 1."""
import sys, numpy as np
from scipy.integrate import cumulative_trapezoid as ct
G=6.6743e-11; MS=1.98847e30; KPC=3.0856776e19; MPC=1e3*KPC; GYR=3.15576e16; sg=-1 if len(sys.argv)>1 else 1; ok=True
A0=dict(canonical=9.3603e-11,alt=1.1312e-10)
for f,a0 in A0.items():
    for Mb,ah in ((1e9,1.),(1e11,4.)):
        R=100*KPC; r=np.geomspace(.05*KPC,3e4*KPC,60001); s=np.minimum(r,R); gN=G*Mb*MS/(s+ah*KPC)**2; g=(gN+np.sqrt(gN**2+4*a0*gN))/2; M=(g-gN)*s**2/G
        D=G*M/r**2; E=D/(1-D/a0); Y=-ct(E[::-1],r[::-1],initial=0)[::-1]; Y=Y+E[-1]*r[-1]          # push potential
        # trial turn theta=z (l=1): div(m grad Z)=-4 pi G rho z ; relaxation as a two-point system by superposed shooting
        dM=np.gradient(M,r); m=1/(1+E/a0)
        def shoot(src,z0):
            Z=np.zeros_like(r); F=np.zeros_like(r); Z[0]=z0*r[0]; F[0]=m[0]*z0*r[0]**2
            zz,ff=Z[0],F[0]
            for i in range(len(r)-1):
                h=r[i+1]-r[i]; mm=(m[i]+m[i+1])/2; rm=(r[i]+r[i+1])/2; q=src*G*(dM[i]+dM[i+1])/2*rm
                fm=ff+h/2*(2*mm*zz-q); zm=zz+h/2*ff/(m[i]*r[i]**2); ff=ff+h*(2*mm*zm-q); zz=zz+h*fm/(mm*rm**2); Z[i+1]=zz; F[i+1]=ff
            return Z,F
        r_,M_=r,M; k=slice(None,None,20); r=r[k]; dM=dM[k]; m=m[k]; Yc=Y[k]
        Z1,F1=shoot(1,0.); Z0,F0=shoot(0,1.); b=lambda Z,F:F[-1]/r[-1]**2+2*Z[-1]/r[-1]; Z=Z1-b(Z1,F1)/b(Z0,F0)*Z0
        w=dM; num=np.trapz(w*r*(Yc*r-Z),r)/3; den=np.trapz(w,r); v=np.sqrt(g[-1]*R); K=sg*num/den; ok&=K>0
        print(f"{f} {Mb:.0e}: sqrt push depth centre {np.sqrt(Y[0])/1e3:.0f} km/s; trial turn: energy {'falls' if K>0 else 'RISES'}, Kc at least {K/(v*R)**2:.3f} (vR)^2, sqrt {np.sqrt(abs(K))/1e3/KPC:.0f} km/s kpc")
H0=67.4e3/MPC; Oc=.265; Om=.315; rc=3*H0**2/8/np.pi/G*Oc
print("2. pull of one patch of like direction, D = (4 pi G/3) rho xi, against a0 (form B's response has no solution above a0)")
for z in (3000,1000,100,20,3):
    print(f"  z {z}: D/a0 for 19 / 100 kpc comoving "+" / ".join(f"{4*np.pi*G/3*rc*(1+z)**2*x*KPC/A0['canonical']:.2g}" for x in (19,100))+"; largest patch "+" / ".join(f"{a*3/(4*np.pi*G*rc)/(1+z)**2/KPC:.3g}" for a in A0.values())+" kpc comoving canonical / alt")
print("3. stiffness term: energy K/(2 xi^2) per mass moves charge. Source over gravity S = (K/2 xi^4)/(4 pi G rho_m), falls as 1/a; contrast at redshift 3 = 0.3 S_i (a/a_i)")
for f,sK in (("canonical",6930.),("alt",7270.)):
    K=(sK*1e3*KPC)**2
    for z in (3000,100,20,10):
        S=lambda x:K/2/(x*MPC/(1+z))**4/(1.5*H0**2*Om*(1+z)**3); c=.3*(1+z)/4; print(f"  {f} from z {z}: speed scale at 1 Mpc {np.sqrt(K/2)/(MPC/(1+z))/1e3:.0f} km/s; S at 1 Mpc {S(1.):.2g}; contrast below 0.1 at redshift 3 needs patches above {(S(1.)*c/.1)**.25:.2g} Mpc comoving")
sys.exit(0 if ok else 1)
