"""R5: the even expanding universe put into the full equations of t10_equations.py, as formulas.
h_ij = A(t)^2 delta, N = n(t), dust at rest, calm charge evened out (no flux, W = 0, y even with mean 0).
The helper is allowed an even divergence l(t): L^m = l(t) x^m/3 (only possible on endless slices)."""
from t10_equations import *
import sympy as sp
t,x0,x1,x2=sp.symbols("t x0 x1 x2",real=True); X=(x0,x1,x2); n,A=sp.Function("n",positive=True)(t),sp.Function("A",positive=True)(t)
l,z=sp.Function("l")(t),sp.Function("z")(t); lam,r=sp.symbols("lam r",positive=True)
op=dict(dt=lambda q:sp.diff(q,t),dx=lambda q,m:sp.diff(q,X[m]),sqrt=lambda q:sp.powdenest(sp.sqrt(sp.simplify(q)),force=True),const=sp.Integer)
class R_(sp.Rational): pass
import t10_equations as T
T.F=sp.Rational
def run(var,lm):
    f={"N":n}; 
    for m in R3: f[f"B{m}"]=sp.Integer(0); f[f"L{m}"]=lm*X[m]/3; f[f"Z{m}"]=z*X[m]/3
    for i in R3:
        for j in range(i,3): f[f"h{i}{j}"]=A**2 if i==j else sp.Integer(0)
    E=equations(op,var,"A",lam,f,[],[dict(rs=r,v=[sp.Integer(0)]*3)])
    return {k:sp.simplify(v) for k,v in E.items()}
H=sp.Symbol("H"); 
for var,lm in (("lam",0),("helper",sp.Integer(0)),("helper",l),("mult",0)):
    E=run(var,lm); at0={k:sp.simplify(v.subs({x0:0,x1:0,x2:0})) for k,v in E.items()}
    print(f"== {var}, even part of div L: {lm}")
    print("   lapse equation / sqrt(h):",sp.simplify((at0["N"]/A**3).expand()),"= 0      (r/A^3 = rho; units 4 pi G = 1, so r/A^3 = 4 pi G rho)")
    print("   h_xx equation x A^2/sqrt(h):",sp.simplify(at0["h00"]/A))
    print("   equation of",("L" if var=="helper" else "Z"),":",at0.get("L0",at0.get("Z0")))
    if var=="helper" and lm!=0:
        u=sp.Symbol("u"); # u = A'/(A n) - l/n : solve the lapse equation, put in the other one
        s1=sp.solve(at0["N"],l); Ad=sp.diff(A,t)
        for s in s1:
            e=at0["h00"].subs(sp.diff(l,t),sp.diff(s,t)).subs(l,s).doit(); print("     l from the lapse equation:",sp.simplify(s)," -> the other equation then reads",sp.factor(sp.simplify(e)),"= 0")
