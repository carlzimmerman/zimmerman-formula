# GLOBAL-006: reduced energy of a closed three-sphere universe with vacuum, dust and push energy.
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sig=6*(2*np.pi**2)**(2/3)
print(f"three-sphere's number sigma = {sig:.4f};  (1.5 sigma)^1.5 = {(1.5*sig)**1.5:.4f};  54 pi^2 = {54*np.pi**2:.4f}")
# units c=1, H_L=1 (Lambda=3). tau=3H. F = Vol*(3 Lambda - tau^2)^1.5 ; J = Vol*tau^3 (row's own form)
w=lambda D: -np.log(1-D)-D      # push energy in a0^2/(4 pi G) at load D=E/(1+E)
def hist(rho,a0,D1):
    # 8 pi G/3 rho = rho/a^3 ; push energy with load falling as a^-2 (conserved flux)
    # 8 pi G/3 * a0^2/(4 pi G) w = (2/3) a0^2 w
    X=lambda a: rho/a**3+(2/3)*a0**2*w(D1/a**2)
    H2=lambda a: 1+X(a)-1/a**2
    return X,H2
print("\nA. Reduced energy with Lambda taken out, F, along the expansion (should tend to 54 pi^2)")
for rho,a0,D1 in ((0,0,0),(0.5,0.17,0.5),(0.5,1.0,0.5),(0.5,3.0,0.5)):
    X,H2=hist(rho,a0,D1); 
    r=[]
    for a in (2,5,20,100):
        t2=9*H2(a); r.append(2*np.pi**2*a**3*(27/3*1-t2)**1.5 if 9-t2>0 else float('nan'))
    print(f"  dust {rho}, a0 {a0:4.2f} cH_L: "+"  ".join(f"{q:9.3f}" for q in r))
print("  Same end (532.96) for every a0, and for no push at all.")
print("\nB. Row's own form J = Vol*tau^3: where does it stop falling? (least value on a grid, against the hand rule: acceleration = 0)")
for rho,a0,D1 in ((3.0,0,0),(3.0,0.17,0.5),(3.0,1.0,0.5)):
    X,H2=hist(rho,a0,D1); J=lambda a:a**3*H2(a)**1.5
    aa=np.linspace(1.0,6,200001); i=np.argmin(J(aa)); 
    dd=lambda a:(a*a*H2(a)*(1+0)); h=1e-5
    acc=brentq(lambda a:(dd(a+h)-dd(a-h)),1.0,6)
    print(f"  a0 {a0:4.2f}: least J at a = {aa[i]:.4f};  acceleration zero at a = {acc:.4f};  J/54pi^2 there = {2*np.pi**2*27*J(acc)/(54*np.pi**2):.3f}")
print("  One passing moment, and J is not the topology's number there.")
print("\nC. World at that balance filled with push energy only: E - ln(1+E) = 4 pi/kappa^2, E stays free")
g=lambda E:E-np.log(1+E)
for E in (0.3,1,3,10,54,200): 
    D=E/(1+E); h=1e-6; num=D*(w(D+h)-w(D-h))/(2*h)-w(D) if D+h<1 else np.nan
    # sphere radius from Friedmann with J = 54 pi^2 -> aH=1 : 2 = a^2 (1+(2/3)a0^2 w), a0^2 = 1.5/g(E)
    a=np.sqrt(2/(1+w(D)/g(E)))
    print(f"  E={E:6.1f}: kappa={np.sqrt(4*np.pi/g(E)):7.3f} (D W'-W numeric {num:.4f}, formula {g(E):.4f}); topology only sets radius a = {a:.3f} c/H_L")
print(f"  kappa=1/2 would need E = {brentq(lambda E:g(E)-16*np.pi,1,100):.2f}")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
