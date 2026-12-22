"""E7: which local stress P_ij = A(g) delta_ij + B(g) n_i n_j can hold a medium that gives the round law? Rerun: python3 e7_stress.py > e7_stress.out
Balance: d_j P_ij = -rho_x d_i Phi, 4 pi G rho_x = Lap Phi - 4 pi G rho_b, g = |grad Phi|, N(g) = g^2/(a0+g) = baryons' pull in spheres. k = 4 pi G."""
import sympy as s
g,a,k,rb,gp,c,b=s.symbols("g a0 k rho_b gprime c b",positive=True); A,B=s.Function("A")(g),s.Function("B")(g)
N=g**2/(a+g); two_r=(k*rb-s.diff(N,g)*gp)/N                       # from (r^2 N)'/r^2 = k rho_b
krx=s.simplify(gp+g*two_r-k*rb)
print("1. k rho_x in a sphere, baryons included:",s.simplify(krx-(-a*gp/(a+g)+k*rb*a/g))==0,"= -a0 g'/(a0+g) + k rho_b a0/g")
p=a/k*(g-a*s.log(1+g/a)); print("   outside matter, isotropic p(g) balances:",s.simplify(s.diff(p,g)*gp+krx.subs(rb,0)*g/k)==0,"; low pull:",s.series(p,g,0,3))
print("   left over inside matter (force per volume the pressure does not supply):",s.simplify(s.diff(p,g)*gp+krx*g/k))
bal=s.expand(s.simplify((s.diff(A,g)+s.diff(B,g))*gp+B*two_r+krx*g/k))
cb=s.simplify(bal.coeff(rb,1)); sol=s.solve(cb,B)[0]; print("2. all spheres, inside matter too: B =",s.factor(sol))
ode=s.simplify(bal.coeff(rb,0).coeff(gp,1)); r=s.simplify(ode.subs(B,sol).doit()); dA=s.solve(r,s.diff(A,g))[0]; print("   then A' =",s.factor(dA)," equals p'(g):",s.simplify(dA-s.diff(p,g))==0,"; AQUAL's A' = g(1-mu)/k:",s.simplify(dA-g*(1-g/(a+g))/k)==0,"; AQUAL's B = -(1-mu) g^2/k:",s.simplify(sol+(1-g/(a+g))*g**2/k)==0)
print("3. outside matter only: small disturbance phi of a uniform field g along z. Total stress S = P + (grad Phi grad Phi - g^2/2)/k, div S = 0.")
print("   x: (A' + B/g) phi_xz = 0;  z: (a'+b') phi_zz + (b/g) phi_xx = 0, a = A - g^2/2k, b = B + g^2/k")
f=s.Function("f"); so=s.dsolve(s.Eq(ode.subs(s.diff(A,g),-B/g).subs(B,f(g)).doit(),0),f(g)); print("   with A' = -B/g and the round law outside a point mass: B =",s.factor(so.rhs))
C1=s.Symbol("C1"); mu=s.factor(s.simplify((so.rhs+g**2/k)*k/g**2)); print("   total stress strength b k/g^2 =",mu," -> mu(g) times a constant; the constant is 1 where gravity is Newton's (g >> a0)")
print("   check that it solves the outside condition:",s.simplify(ode.subs(s.diff(A,g),-B/g).subs(B,so.rhs).doit())==0)
