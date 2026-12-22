# window ("ball") energy: U = -Int dR Int d3z W(M(z,R),R);  W_M = G M/(pi R^5) * H(u), u = G M/(a0 R^2)
import sympy as sp
s,G,M,a0,d,R=sp.symbols('s G M a0 d R',positive=True)
u=G*M/(a0*s)
nu=lambda y: sp.Rational(1,2)+sp.sqrt(sp.Rational(1,4)+1/y)
g=lambda s: nu(u/4)/(4*s)                     # g(d=2R)/(G M), s=R^2
H=sp.simplify(2*s**3*sp.diff(g(s),s,2))
U=sp.symbols('U',positive=True)
Hu=sp.simplify(H.subs(s,G*M/(a0*U))); print("H(u) =",Hu)
print("deep limit H*sqrt(u):",sp.limit(Hu*sp.sqrt(U),U,0)," Newton limit:",sp.limit(Hu,U,sp.oo))
import mpmath as mp
Hf=sp.lambdify(U,Hu,'mpmath')
for y in (1e-3,1e-1,1,10,1e3):
    # y=GM/(a0 d^2), units GM=1,d=1 -> a0=1/y
    I=mp.quad(lambda R:(R*R-.25)/R**5*Hf(y/R**2),[.5,1,3,10,100,mp.inf]); print(y,I,float(nu(y)))
mm=[Hf(mp.mpf(10)**k) for k in range(-6,7)]; print([float(x) for x in mm])
# convexity of W in M: d(M H)/dM >0 ?
c=sp.simplify(sp.diff(U*Hu,U)); cf=sp.lambdify(U,c,'mpmath'); print("d(uH)/du:",[float(cf(mp.mpf(10)**k)) for k in range(-6,7)])
