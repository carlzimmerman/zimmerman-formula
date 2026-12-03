# AZT1 second path, written independently by an Opus subagent from the action alone (it did not open this folder or A0Z1). Copied unchanged below this line.
import sympy as sp
# Task 1: div of T^mu_nu=-rho delta in inhomogeneous metric
t,x,y,z=sp.symbols('t x y z'); X=[t,x,y,z]
a=sp.Function('a')(t,x); b=sp.Function('b')(t,x); N=sp.Function('N')(t,x,y)
g=sp.diag(-N**2,a**2,b**2,a**2*b**2); g[0,1]=g[1,0]=sp.Function('s')(t,x)
gi=g.inv(); rho=sp.Function('rho')(t,x,y,z)
Gam=[[[sum(gi[l,m]*(sp.diff(g[m,i],X[j])+sp.diff(g[m,j],X[i])-sp.diff(g[i,j],X[m])) for m in range(4))/2 for j in range(4)] for i in range(4)] for l in range(4)]
T=-rho*sp.eye(4)
for n in range(4):
    d=sum(sp.diff(T[m,n],X[m]) for m in range(4))+sum(Gam[m][m][l]*T[l,n] for m in range(4) for l in range(4))-sum(Gam[l][m][n]*T[m,l] for m in range(4) for l in range(4))
    print('nabla_mu T^mu_',n,'+d_n rho =',sp.simplify(d+sp.diff(rho,X[n])))
# Task 2
u,a0,K,A,k,G=sp.symbols('u a0 K A kappa G',positive=True)
J=a0**2/K*(A/a0-sp.log(1+A/a0))
dJ=sp.diff(J,a0).subs(A,u*a0); S=sp.simplify(dJ*K/a0); print('S=',S)
print('S(0)=',S.subs(u,0),' Sprime=',sp.factor(sp.diff(S,u)))
Xs,V=sp.symbols('X V',positive=True)
a0f=sp.sqrt(k**2*G*(Xs+V)); L=Xs-V+(a0f**2/(4*sp.pi*G))*(A/a0f-sp.log(1+A/a0f))
PX=sp.simplify(sp.diff(L,Xs).subs(A,u*a0f)); dV=sp.simplify(sp.diff(L,V).subs(A,u*a0f))
print('P_X=',sp.simplify(PX),' dL/dV=',sp.simplify(dV))
Sf=sp.lambdify(u,S,'mpmath')
import mpmath as mp; mp.mp.dps=30
for uu in [1,6.33e7,5.24e7]:
    s=Sf(mp.mpf(uu)); c=mp.mpf(1)/(32*mp.pi)
    print(uu,'S=',mp.nstr(s,6),'P_X=',mp.nstr(1+c*s,4),'dL/dV(coef of V\' in dL/dphi)=',mp.nstr(-(1-c*s),4),'mutant P_X=',mp.nstr(1-c*s,4))
print('threshold u:',mp.findroot(lambda w:Sf(w)-32*mp.pi,110))
