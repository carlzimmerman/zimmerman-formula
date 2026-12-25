"""STA1B: borrowed from EWG1B_blind_ripples/quad.py; second argument old|new chooses the action.
new: N P.(Dy + y D ln N) = P.D(N y), so the field written y below is Y = N y (exact renaming).
EWG1B: quadratic action from the full action, clock gauge tau=t (n_m = -N dt).
L = N rt(h)[ (R3 + KijKij - (1+lam)K^2 - 2 Lam + ca a_i a^i)/(16 pi G) + P^i d_i y - W(|P|) + y nu ]
  + sum_s rho_s [ -sqrt(N^2 - h_ij(v+B)^i(v+B)^j) - f_s y N ] at x = q + xi_s(t,q)          (c = 1)
Every field and each of its derivatives is a separate symbol (a "jet"); L is expanded to 2nd order in
all of them by machine; the Hessian in the jets times the factors (-i w), (i k) is the matrix M(w,k).
k is along z; P and grad y lie in the x-z plane at angle th from k.
Gauge A: h_ij = (1+2 zeta) delta + tensor part, streams free.   Gauge B: all six h_ij free, calm dust
labels the points (xi_c = 0).  The patch is at rest at t=0 but begins to fall together: its metric is
delta + q_ij t^2 and its calm dust moves by d_i t^2/2, with q, d fixed by the background equations. These enter L
through terms linear in t (symbol tt), which act on ripples through d/dt.  Both use up the freedom of space labels wholly.
Output: quad_A.pkl / quad_B.pkl (lists of the non-zero Hessian entries)."""
import sympy as sp, pickle, sys, itertools
gauge=sys.argv[1]; new=sys.argv[2]=='new'
e,tt=sp.symbols('e tt'); qb=sp.Matrix(3,3,lambda i,j:sp.Symbol('q%d%d'%(min(i,j),max(i,j)))); db=sp.symbols('d0:3')
G,lam,Lam,ca,nu,rc,rs,y0,P0,s0,W0,W1,W2,sn,cs=sp.symbols('G lam Lam ca nu rc rs y0 P0 s0 W0 W1 W2 sn cs')
X=range(3)
jets={}   # symbol -> (field, nt, (a,b..) space derivs)
def J(f,nt=0,d=()):
    d=tuple(sorted(d)); s=sp.Symbol('%s_%d_%s'%(f,nt,''.join(map(str,d)))); jets[s]=(f,nt,d); return s
if gauge=='A':
    fields=['phi','B0','B1','B2','z','gp','gx','y','P0','P1','P2']+['c0','c1','c2','s0','s1','s2']
    def hj(i,j,nt=0,d=()):
        i,j=min(i,j),max(i,j); r=2*J('z',nt,d) if i==j else 0
        if (i,j)==(0,0): r+=J('gp',nt,d)
        if (i,j)==(1,1): r-=J('gp',nt,d)
        if (i,j)==(0,1): r+=J('gx',nt,d)
        return r
else:
    hn={(0,0):'h00',(0,1):'h01',(0,2):'h02',(1,1):'h11',(1,2):'h12',(2,2):'h22'}
    fields=['phi','B0','B1','B2']+list(hn.values())+['y','P0','P1','P2','s0','s1','s2']
    def hj(i,j,nt=0,d=()): return J(hn[min(i,j),max(i,j)],nt,d)
def tr(x):  # truncate in e at 2nd order
    p=sp.Poly(sp.expand(x),e,tt); return sum(c*e**m[0]*tt**m[1] for m,c in p.terms() if m[0]<=2 and m[1]<=1)
def mul(*a):
    r=sp.Integer(1)
    for x in a: r=tr(r*x)
    return r
D=lambda i,j:1 if i==j else 0
H=sp.Matrix(3,3,lambda i,j:hj(i,j))
hd=sp.Matrix(3,3,lambda i,j:D(i,j)+e*hj(i,j))
hu=(sp.eye(3)-e*H+e**2*H*H).applyfunc(sp.expand)
trH=H.trace(); trH2=(H*H).trace()
rt=1+e*trH/2+e**2*(trH**2/8-trH2/4)
dh=lambda i,j,k:e*hj(i,j,0,(k,))
ddh=lambda i,j,k,l:e*hj(i,j,0,(k,l))
Gl=[[[ (dh(m,i,j)+dh(m,j,i)-dh(i,j,m))/2 for j in X] for i in X] for m in X]     # Gamma_{m,ij}
Gu=[[[ tr(sum(hu[m,n]*Gl[n][i][j] for n in X)) for j in X] for i in X] for m in X]
# R_{ijkl} lowered = 1/2(h_il,jk + h_jk,il - h_ik,jl - h_jl,ik) + h_np(G^n_jk G^p_il - G^n_jl G^p_ik)
def Rm(i,j,k,l):
    r=(ddh(i,l,j,k)+ddh(j,k,i,l)-ddh(i,k,j,l)-ddh(j,l,i,k))/2
    return r+sum(Gl[n][j][k]*Gl[n][i][l]-Gl[n][j][l]*Gl[n][i][k] for n in X)  # O(e^2) so delta is enough
R3=0
for i in X:
    for j in X:
        Ric=sum(tr(hu[k,l]*Rm(k,i,l,j)) for k in X for l in X)
        R3+=tr(hu[i,j]*Ric)
R3=tr(R3)
N=1+e*J('phi')
B=[e*J('B%d'%i) for i in X]                       # shift with index up
# E_ij = 1/2(hdot - L_B h), complete to 2nd order; K_ij = E_ij/N
Bd=lambda i,j:e*J('B%d'%i,0,(j,))
hh=lambda i,j:e*hj(i,j)
E=sp.Matrix(3,3,lambda i,j:qb[i,j]*tt+(e*hj(i,j,1)-sum(B[k]*dh(i,j,k)+hd[k,j]*Bd(k,i)+hd[i,k]*Bd(k,j) for k in X))/2).applyfunc(tr)
Em=(hu*E).applyfunc(tr)
trE=Em.trace(); Ni=1-e*J('phi')+e**2*J('phi')**2
KK=mul(rt,Ni,tr(sum(mul(Em[i,j],Em[j,i]) for i in X for j in X))-(1+lam)*mul(trE,trE))
dN=[e*J('phi',0,(i,)) for i in X]
grav=(mul(N,rt,R3)+KK-2*Lam*mul(N,rt)+ca*tr(sum(x*x for x in dN)))/(16*sp.pi*G)
u=[sn,0,cs]
Pv=[P0*u[i]+e*J('P%d'%i) for i in X]
dy=[s0*u[i]+e*J('y',0,(i,)) for i in X]
P2=tr(sum(hd[i,j]*Pv[i]*Pv[j] for i in X for j in X)).subs(cs**2,1-sn**2)
P2=sp.expand(P2)
# |P| = P0 + dP ; dP from P2 = P0^2 + X  (P0 != 0) ; for P0=0 the caller sets W=0
x=sp.expand(P2-P0**2)
dP=tr(x/(2*P0))-tr(x*x/(8*P0**3))
W=W0+W1*dP+W2*tr(dP*dP)/2
yy=y0+e*J('y')
push=mul(rt,tr(sum(Pv[i]*dy[i] for i in X))+nu*yy)-mul(N,rt,W) if new else mul(N,rt,tr(sum(Pv[i]*dy[i] for i in X))-W+nu*yy)
def dust(f,pre,rho):
    if pre is None: xi=[0]*3; v=[0]*3
    else: xi=[e*J(pre+str(i)) for i in X]; v=[e*J(pre+str(i),1) for i in X]
    at=lambda fl:e*J(fl)+sum(xi[i]*e*J(fl,0,(i,)) for i in X)   # field at the moved place, 2nd order
    Nx=1+at('phi')
    yx=y0+s0*sum(u[i]*xi[i] for i in X)+at('y')
    V=[v[i]+e*J('B%d'%i)+sum(xi[k]*Bd(i,k) for k in X)+f*db[i]*tt for i in X]
    vb=tr(sum(mul(D(i,j)+(e*hj(i,j)+sum(xi[k]*dh(i,j,k) for k in X)),V[i],V[j]) for i in X for j in X))
    return rho*(tr(-Nx+mul(1-at('phi')+e**2*J('phi')**2,vb)/2)-f*(yx if new else mul(Nx,yx)))
L=grav+push+dust(1,'c' if gauge=='A' else None,rc)+dust(0,'s',rs)
L1=sp.expand(sp.expand(L).coeff(e,1)); L2=sp.expand(sp.expand(L).coeff(e,2))
print('linear terms left (background equations):')
for s in sorted(L1.free_symbols&set(jets),key=str): print('  ',s,sp.factor(L1.coeff(s)))
# background equations: tadpole of h_ij and xi_c (coefficient minus d/dt of the coefficient of the rate)
co=lambda j:sp.expand(L1).coeff(j)
if gauge=='A': eqs=[]
else:
    eqs=[co(J(hn[p])).subs(tt,0)-sp.diff(co(J(hn[p],1)),tt) for p in hn]
    sol=sp.solve([x.subs(s0,W1) for x in eqs],[qb[p] for p in hn],dict=True)[0]
    pickle.dump({str(a):sp.simplify(b) for a,b in sol.items()},open('bg_%s.pkl'%sys.argv[2],'wb')); print({a:sp.factor(b) for a,b in sol.items()})
js=sorted((s for s in jets if L2.has(s)),key=str)
ent=[]
Pl=sp.Poly(L2,*js)
for m,c in Pl.terms():
    ix=[i for i,q in enumerate(m) for _ in range(q)]
    assert len(ix)==2
    ent.append((jets[js[ix[0]]],jets[js[ix[1]]],sp.factor(c.subs(tt,0)),sp.factor(sp.diff(c,tt))))
pickle.dump((fields,ent),open('quad_%s_%s.pkl'%(sys.argv[2],gauge),'wb'))
print(gauge,len(fields),'fields',len(js),'jets',len(ent),'terms')
