"""QGRAV-073: inertia of a nearly closed light cone, and what the f-sum can and cannot fix."""
import math
END="Adopts nothing. kappa = 1/2 FITTED; not theory closed."
print("A. Scalar with a cone of opening eps: rho = q/eps^2/2 + V, p = q/eps^2/2 - V (q = phi_dot^2)")
for eps in (0.5,0.1,0.003):
    for V in (1.,50.):
        r=0.5*0/eps**2+V; p=0.5*0/eps**2-V
        pi=1.; q=(pi*eps**2)**2   # held momentum pi = phi_dot/eps^2
        r1=q/eps**2/2+V; p1=q/eps**2/2-V
        print(f"   eps={eps:5.3f} V={V:4.0f}: ground state rho+p = {r+p:.1f};  with momentum pi=1: {r1+p1:.3e} = pi^2 eps^2 = {pi*pi*eps*eps:.3e}")
print("   The eps^2 term is there, but its size is pi^2 (what moves), not V (the vacuum energy).")
print("B. f-sum: one damped mode, response R0 w0^2/(w0^2 - w^2 - i G w), static value R0 = 1/(1+E), E = 1")
def sums(R0,w0,Gm,n=200000):
    A=B=0.
    for i in range(n):             # w = tan(u)
        u=(i+.5)*(math.pi/2)/n; w=math.tan(u); J=(1+w*w)*(math.pi/2)/n
        im=R0*w0**2*Gm*w/((w0**2-w*w)**2+(Gm*w)**2)
        A+=im/w*J; B+=im*w*J
    return 2/math.pi*A,2/math.pi*B
for w0 in (0.5,1.,3.):
    a,b=sums(0.5,w0,0.3*w0); print(f"   w0={w0:3.1f}: static {a:.4f}   f-sum {b:.4f}   (R0 w0^2 = {0.5*w0*w0:.4f})")
print("   Same static answer, any f-sum: the sum rule fixes the frequency w0, not the slope a0.")
print("C. Finish by force: inertia rho_DE eps^2, eps = v_b/c, stiffness a0^2/(4 pi G) at weak flux")
G=6.6743e-11;c=2.99792458e8;eps=900e3/c;rho=5.8e-27
for name,v in (("wave speed = v_b",eps*c),("wave speed = c",c)):
    s=(c/v)**2/eps**2; k=math.sqrt(4*math.pi/s)
    a0=v*math.sqrt(4*math.pi*G*rho*eps**2); k2=a0/(c*math.sqrt(G*rho))
    print(f"   {name:17s}: s={s:.3e} kappa {k:.3e} (SI way {k2:.3e}) / alt {k/1.21:.3e}")
u=0.5/math.sqrt(4*math.pi)
print(f"   opening asked for by kappa=1/2: {math.sqrt(u):.3f} (wave speed eps c) or {u:.3f} (wave speed c); breaking speed gives {eps:.5f}")
print(END)
