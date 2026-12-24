"""QGRAV-056: anomalous U(1) with an induced term xi = TrQ M_P^2/(192 pi^2); V = g^2 xi^2/2; h = c = 1."""
import math
END="Adopts nothing. kappa = 1/2 FITTED; not theory closed."
pi=math.pi; MP=2.435e18*1e9  # eV, reduced
G=1/(8*pi*MP**2)
rho=(2.25e-3)**4             # eV^4
print("Induced term for one charge q = 1, TrQ = 1 (no scalar of the opposite sign, so nothing cancels it)")
xi=MP**2/(192*pi**2); g=math.sqrt(2*rho)/xi; m=g*math.sqrt(xi); H=math.sqrt(rho/3)/MP
print(f"   g needed for the measured vacuum energy: {g:.2e}")
print(f"   vacuum energy at g = 1 over the measured one: {0.5*xi**2/rho:.2e}")
print(f"   mass of the charged scalar sqrt(g^2 q xi) = {m:.2e} eV = {m/H:.2f} H_L; algebra sqrt(1152 pi^2) = {math.sqrt(1152)*pi:.2f}")
print(f"   its reduced wavelength = {1.97327e-7/m/3.0857e22:.0f} Mpc")
r=g**2/(4*pi*G*m**2)
print(f"   push over gravity between two charges: {r:.1f}; algebra 384 pi^2 = {384*pi**2:.1f}   (the law needs 1 at weak pull)")
print("Saturation pull (not in the linear theory; put in where the field energy equals the vacuum energy)")
Ec=g*xi; a=g*Ec/m
print(f"   pull there / m c = {a/m:.6f};  field for pair making m^2/(gq) over that field = {m*m/g/Ec:.6f}")
k1=a/math.sqrt(G*rho)
print(f"   reading 1, a0 = that pull:            kappa = {k1:.1f} / alt {k1/1.21:.1f};  algebra sqrt(3072 pi^3) = {math.sqrt(3072*pi**3):.1f}")
k2=math.sqrt(4*pi/0.5)
print(f"   reading 2, a0^2/(4 pi G) = 2 V:       kappa = {k2:.3f} / alt {k2/1.21:.3f}")
T=384*pi**2; print(f"   the two agree only for TrQ/q = 384 pi^2 = {T:.0f}: {k1/math.sqrt(T):.3f}")
print(f"   TrQ/q that reading 1 needs for kappa = 1/2: {(k1/0.5)**2:.3e}")
print(END)
