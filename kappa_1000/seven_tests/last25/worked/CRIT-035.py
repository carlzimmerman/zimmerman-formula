"""CRIT-035: is there a limit cycle for a ripple of the push on its own deep-law halo?"""
import math
END="Adopts nothing. kappa = 1/2 FITTED; not theory closed."
print("A. Static ripple y = r^s Y_l on the deep law, div(g g_vec)=source: 2 s^2 = l(l+1)")
def grow(l):  # integrate 2 (r y')' = l(l+1) y / r in t = ln r : 2 y'' = l(l+1) y
    y,v=1.,0.; h=1e-3; L=l*(l+1)/2.
    f=lambda y,v:(v,L*y)
    for i in range(12000):
        a=f(y,v); b=f(y+h/2*a[0],v+h/2*a[1]); d=f(y+h/2*b[0],v+h/2*b[1]); e=f(y+h*d[0],v+h*d[1])
        y+=h/6*(a[0]+2*b[0]+2*d[0]+e[0]); v+=h/6*(a[1]+2*b[1]+2*d[1]+e[1])
    return v/y
for l in (1,2,3): print(f"   l={l}: s = +-{math.sqrt(l*(l+1)/2):.5f} (real), integrated {grow(l):.5f}")
print("   real powers only: no repeating pattern")
print("B. Moving ripple: a shell pushed out by a little, charge inside it unchanged (a0=1, r=1, gN=E^2/(1+E))")
def F(r,gN,x):  # outward force per mass
    D=x/r**2; return -(gN+x)/r**2 + D/(1-D)
for E in (0.01,0.1,0.5,2.):
    x=E/(1+E); gN=E*E/(1+E); h=1e-5
    num=(F(1+h,gN,x)-F(1-h,gN,x))/(2*h)
    print(f"   E={E:5.2f}: dF/dr numeric {num:+.6f}, formula -2E^2 = {-2*E*E:+.6f}  (restoring)")
print("C. Net pull of a small lump on itself along the flux, 4 pi G rho_c r^2 (1-(1+E)^2)/sigma^2, against the critical +1/4")
for E in (0.01,0.1,0.5): print(f"   E={E:4.2f}, sigma^2=v^2/2: {2*(1-(1+E)**2):+.4f}")
print("D. Repair: switch the push off; a warm halo rho = sigma^2/(2 pi G r^2) under gravity alone")
s0=math.sqrt(2-0.25)
print(f"   inverse-square strength 2 > 1/4; s0 = sqrt(7)/2 = {s0:.5f}")
def nodes(n):  # u'' + u' + 2u = 0 in t = ln r
    y,v,t=1.,0.,0.; h=1e-3; out=[]
    f=lambda y,v:(v,-v-2*y)
    while len(out)<n:
        o=y;a=f(y,v); b=f(y+h/2*a[0],v+h/2*a[1]); d=f(y+h/2*b[0],v+h/2*b[1]); e=f(y+h*d[0],v+h*d[1])
        y+=h/6*(a[0]+2*b[0]+2*d[0]+e[0]); v+=h/6*(a[1]+2*b[1]+2*d[1]+e[1]); t+=h
        if o*y<0: out.append(t-h*y/(y-o))
    return out
z=nodes(3); lam=math.exp(math.pi/s0)
print(f"   step in radius exp(pi/s0) = {lam:.3f}, from integrated nodes {math.exp(z[1]-z[0]):.3f}; full period {lam**2:.2f}, integrated {math.exp(z[2]-z[0]):.2f}")
print("   reading of 'one step' for the energy density -> kappa = sqrt(4 pi/s), canonical / alt")
for n,w in ((1,"energy density as 1/r, one step"),(2,"as 1/r^2 (one step), or as 1/r (full period)"),(3,"one energy spread over a volume 1/r^3"),(4,"as 1/r^4, or 1/r^2 over a full period")):
    k=math.sqrt(4*math.pi/lam**n); print(f"   s = step^{n} = {lam**n:10.2f}: {k:.4f} / {k/1.21:.4f}   {w}")
print(f"   kappa = 1/2 asks for s = {4*math.pi/0.25:.2f}")
print(END)
