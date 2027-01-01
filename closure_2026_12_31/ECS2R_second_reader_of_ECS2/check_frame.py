"""ECS2R check A: the three lines for nabla V in section 3 of ECS2, in exact rational arithmetic, and two of its remarks.
g = h/y^2, h = 2 f du dy + s_AB (dq^A - b^A du)(dq^B - b^B du). Everything needed at one point is first order in the fields,
so random values and random first derivatives of (f, b^A, s_AB) at the point are the general case."""
import random
from sympy import Rational as Q, Matrix, symbols, diff, zeros
random.seed(20270101)
u,y,p,q = X = symbols('u y p q')
def rnd(): return Q(random.randint(-9,9), random.randint(3,11))
def field(c0): return c0 + sum(rnd()*x for x in (u,p,q)) + rnd()*(y-Y0)
def chris(G, at):
    Gi = G.subs(at).inv(); dG = [[[diff(G[i,j],X[k]).subs(at) for k in range(4)] for j in range(4)] for i in range(4)]
    return [[[sum(Gi[a,d]*(dG[d][b][c]+dG[d][c][b]-dG[b][c][d]) for d in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
worst = 0
for trial in range(6):
    Y0 = Q(random.randint(1,9), random.randint(4,13)); at = {u:0,p:0,q:0,y:Y0}
    f = field(Q(random.randint(6,14),10)); b = [field(rnd()) for _ in range(2)]
    s11,s22,s12 = field(Q(2)), field(Q(3)), field(Q(random.randint(-9,9),10))
    S = Matrix([[s11,s12],[s12,s22]])
    h = zeros(4,4); h[0,1]=h[1,0]=f
    h[0,0] = sum(S[i,j]*b[i]*b[j] for i in range(2) for j in range(2))
    for i in range(2):
        h[0,2+i] = h[2+i,0] = -sum(S[i,j]*b[j] for j in range(2))
        for j in range(2): h[2+i,2+j] = S[i,j]
    g = h/y**2
    N = [1/f, 0, b[0]/f, b[1]/f]; L = [0,-1,0,0]
    V = [N[i] + y**2/2*L[i] for i in range(4)]
    h0, g0 = h.subs(at), g.subs(at)
    ev = lambda w: [Q(z.subs(at)) if hasattr(z,'subs') else Q(z) for z in w]
    Gh, Gg = chris(h,at), chris(g,at)
    def cov(Ga, W, Z):        # nabla_W Z at the point
        W0, Z0 = ev(W), ev(Z)
        return [sum(W0[k]*(diff(Z[a],X[k]).subs(at) if hasattr(Z[a],'subs') else 0) for k in range(4)) + sum(Ga[a][i][j]*W0[i]*Z0[j] for i in range(4) for j in range(4)) for a in range(4)]
    ip = lambda G,A,B: sum(G[i,j]*A[i]*B[j] for i in range(4) for j in range(4))
    N0,L0,V0 = ev(N),ev(L),ev(V)
    assert ip(h0,N0,L0)==-1 and ip(h0,N0,N0)==0 and ip(h0,L0,L0)==0 and ip(g0,V0,V0)==-1
    Hess = lambda A,B: -sum(Gh[1][i][j]*A[i]*B[j] for i in range(4) for j in range(4))
    E = [[0,0,1,0],[0,0,0,1]]; Si = S.subs(at).inv()
    psi = Hess(L0,L0); zeta = [Hess(L0,e) for e in E]; H = [[Hess(a,c) for c in E] for a in E]
    chi = [[ip(h0,cov(Gh,E[i],L),E[j]) for j in range(2)] for i in range(2)]
    assert Hess(N0,N0)==0 and Hess(N0,L0)==0 and all(Hess(N0,e)==0 for e in E)     # Hess y(N,.) = 0 exactly
    up = lambda w: [sum(Si[i,j]*w[j] for j in range(2)) for i in range(2)]
    # line 1
    lhs = cov(Gg,N,V); nNL = cov(Gh,N,L); r1 = [Y0**2/2*c for c in nNL]
    miss = [lhs[a]-r1[a] for a in range(4)]
    for A in range(2):
        rhs = (diff(f,X[2+A]).subs(at)/f.subs(at) + sum(S[A,B].subs(at)*diff(b[B],y).subs(at) for B in range(2))/f.subs(at))/2
        miss.append(ip(h0,nNL,E[A])-rhs)
    # line 2
    lhs = cov(Gg,[y**2*c for c in L],V); zu = up(zeta); eA = lambda w: [0,0,w[0],w[1]]
    miss += [lhs[a]-(-Y0**2*psi*N0[a] + Y0**2*eA(zu)[a] + Y0**4/2*psi*L0[a]) for a in range(4)]
    # line 3
    for A in range(2):
        lhs = cov(Gg,[y*c for c in E[A]],V)
        w = up([H[A][B] + Y0/2*S[A,B].subs(at) + Y0**2/2*chi[A][B] for B in range(2)])
        miss += [lhs[a]-Y0*(eA(w)[a] - zeta[A]*N0[a] + Y0**2/2*zeta[A]*L0[a]) for a in range(4)]
        # the two links used for the sizes: H_AB + (y/2) s_AB ... and zeta against d_y b
        miss.append(zeta[A] - (diff(f,X[2+A]).subs(at) - sum(S[A,B].subs(at)*diff(b[B],y).subs(at) for B in range(2)))/(2*f.subs(at)))
    worst = max([worst]+[abs(m) for m in miss])
    print("trial %d: y = %s, number of identities %d, largest miss %s" % (trial+1, Y0, len(miss), max(abs(m) for m in miss)))
print("A: the three lines of section 3, and zeta_A = (1/2)(d_A log f - s_AB d_y b^B / f):", "HOLD EXACTLY" if worst==0 else "MISS %s"%worst)
