# c=1 inside; restore c at the end. signature (-+++)
import sympy as sp
t,x,y,z,e=sp.symbols('t x y z epsilon',real=True); X=[t,x,y,z]
# --- 1. K = div n for T = t + e*pi in flat space; n_i = -e d_i pi  => U = -grad pi (gradient)
psi=sp.Function('psi')(t,x,y,z); Phi=sp.Function('Phi')(t,x,y,z)
T=t-e*psi                      # so that U=+grad psi
eta=sp.diag(-1,1,1,1)
dT=[sp.diff(T,q) for q in X]
w=sp.sqrt(-sum(eta[i,i]*dT[i]**2 for i in range(4)))
n_low=[-d/w for d in dT]; n_up=[eta[i,i]*n_low[i] for i in range(4)]
s1=lambda f: sp.simplify(sp.diff(f,e).subs(e,0).doit())
print('n^i/n^0 at O(e) :',[s1(n_up[i]/n_up[0]) for i in (1,2,3)])
K=sum(sp.diff(n_up[i],X[i]) for i in range(4))
print('K at O(e)       :',s1(K),' (=lap psi = div U)')
# K_ij K^ij - K^2 is a total derivative at O(e^2)
Kij=[[sp.diff(psi,a,b) for b in X[1:]] for a in X[1:]]
q=sum(Kij[i][j]**2 for i in range(3) for j in range(3))-sum(Kij[i][i] for i in range(3))**2
from sympy.calculus.euler import euler_equations
print('EL of KijKij-K^2:',sp.simplify(euler_equations(q,[psi],X)[0].lhs))
# matter coupling: -n_mu dx^mu/dt in weak field, to second order in velocities, Phi ~ v^2
vx,vy,vz=sp.symbols('v_x v_y v_z',real=True); v=[1,e*vx,e*vy,e*vz]
g=sp.diag(-(1+2*e**2*Phi),*(3*[1-2*e**2*Phi])); gi=g.inv()
TT=t-e*psi   # psi ~ v L ; time derivative counts one more e
psi_s=sp.Function('psi')(e*t,x,y,z); TT=t-e*psi_s
d=[sp.diff(TT,q) for q in X]
ww=sp.sqrt(-sum(gi[i,i]*d[i]**2 for i in range(4)))
coup=sum(d[i]*v[i] for i in range(4))/ww
c2=sp.series(coup.doit(),e,0,3).removeO().coeff(e,2)
print('-n.dx/dt O(2)   :',sp.simplify(c2.doit()))
dtau=sp.series(sp.sqrt(1+2*e**2*Phi-(vx**2+vy**2+vz**2)*e**2),e,0,3).removeO().coeff(e,2)
print('dtau/dt O(2)    :',dtau)
# --- 2. uniform ball.  units R=1, v=1, k^2=s^2 ; q=(1-mu)GM/(dl R c^2), s^2=6q
s,r=sp.symbols('s r',positive=True); a,b,B,C=sp.symbols('a b B C')
i0=lambda u: sp.sinh(u)/u
i1=lambda u: (u*sp.cosh(u)-sp.sinh(u))/u**2
lap1=lambda f: sp.diff(f,r,2)+2*sp.diff(f,r)/r-2*f/r**2
fi=b*r+a*i1(s*r)/s**2; fo=C+B/r**2
print('inside eq  lap(lap f)-s^2 lap f =',sp.simplify(lap1(lap1(fi))-s**2*lap1(fi)),'; outside lap^2 =',sp.simplify(lap1(lap1(fo))))
gi_,go_=lap1(fi),lap1(fo)
eqs=[(fi-fo).subs(r,1),(sp.diff(fi,r)-sp.diff(fo,r)).subs(r,1),(gi_-go_).subs(r,1),
     (sp.diff(gi_,r)+s**2*(1-sp.diff(fi,r))-sp.diff(go_,r)).subs(r,1)]
sol=sp.solve(eqs,[a,b,B,C],dict=True)[0]
F_avg=sp.simplify(1-sol[C]-sol[B])          # <U_z> = f(R)/R for uniform density
F_guess=9/(6+s**2+s**2/(s*sp.coth(s)-1))
H=6+s**2+s**2/(s*sp.coth(s)-1)
N=lambda ex,val: sp.N(ex.subs(s,val),20)
for val in (sp.Rational(1,3),sp.sqrt(6),7): print('s=',val,' F from solve',N(F_avg,val),' closed',N(F_guess,val),' C/q',N(sol[C]*6/s**2,val))
# closed form coefficients
Cg=3*s**2/(2*H); bg=1-6/H; ag=-2*Cg/i1(s); Bg=1-F_guess-Cg
for val in (sp.Rational(1,3),sp.sqrt(6),7): print([sp.N((sol[k]-g_).subs(s,val),12) for k,g_ in ((a,ag),(b,bg),(B,Bg),(C,Cg))])
qq=sp.symbols('q',positive=True)
print('weak  F =',sp.series(F_guess.rewrite(sp.exp),s,0,6))
print('strong s^2 F ->',sp.limit((s**2*9/(6+s**2+s**2/(s-1))),s,sp.oo),'; next: F*s^2/9 =',sp.series(1/(1+6/s**2+1/(s-1)),s,sp.oo,4))
