"""STA1B: borrowed from EWG1B_blind_ripples/modes.py; environment ACTION=old|new.
EWG1B: numbers from quad_A.pkl / quad_B.pkl.  Lengths in m, c = 1, G -> G/c^2; omega printed in s^-1."""
import os
ACT=os.environ.get('ACTION','new')
import pickle, sympy as sp, mpmath as mp
mp.mp.dps=160
c=mp.mpf('2.99792458e8'); GN=mp.mpf('6.6743e-11'); a0=mp.mpf('9.3603e-11')/c**2; G=GN/c**2
Ms=mp.mpf('1.98892e30'); kpc=mp.mpf('3.0856776e19'); yr=mp.mpf('3.15576e7'); eps=mp.mpf('0.003'); D0=mp.mpf('0.08')/mp.mpf('1.08')
names='G lam Lam ca nu rc rs y0 P0 s0 W0 W1 W2 sn cs q00 q01 q02 q11 q12 q22 d0 d1 d2'.split()
BG=pickle.load(open('bg_%s.pkl'%ACT,'rb')); QN=names[15:21]
S=sp.symbols(' '.join(names)); BGF={q:sp.lambdify(S,BG[q],'mpmath') for q in names[15:21]}
Q={}
for g in 'AB':
    f,e=pickle.load(open('quad_%s_%s.pkl'%(ACT,g),'rb'))
    Q[g]=(f,[(a,b,sp.lambdify(S,co,'mpmath'),sp.lambdify(S,ct,'mpmath'),sp.lambdify(S,sp.diff(co,S[7]),'mpmath')) for a,b,co,ct in e])
def params(E=0.3,rc=3e6,rs=1e6,lam=0,ca=0,y0=0,th=0,useLam=True,fall=True,weyl=False):
    E=mp.mpf(str(E)); p=dict(G=G,lam=mp.mpf(lam),ca=mp.mpf(ca),y0=mp.mpf(y0),rc=mp.mpf(rc)*Ms/kpc**3,rs=mp.mpf(rs)*Ms/kpc**3)
    if E>0:
        D=max(D0,E/(1+E))+eps*E; dDdE=1/(1+E)**2+eps
        I=eps*E**2/2+(mp.log(1+E)+1/(1+E))-(mp.log(mp.mpf('1.08'))+1/mp.mpf('1.08'))
        p.update(P0=a0*D/(4*mp.pi*G),s0=a0*E,W0=a0**2/(4*mp.pi*G)*I,W1=a0*E,W2=4*mp.pi*G/dDdE)
    else: D=D0/2; p.update(P0=a0*D/(4*mp.pi*G),s0=0,W0=0,W1=0,W2=0)
    p['D']=D; th=mp.mpf(th)*mp.pi/180; p['sn'],p['cs']=mp.sin(th),mp.cos(th)
    p['nu']=p['rc']
    # Lam chosen so that the flat patch at rest obeys the lapse equation (stands in for the curvature of the real slice)
    p['Lam']=8*mp.pi*G*((p['P0']*p['s0'] if ACT=='old' else 0)-p['W0']-p['rc']-p['rs']) if useLam else mp.mpf(0)
    for q in names[15:]: p[q]=mp.mpf(0)
    v=[p[q] for q in names]
    if fall:
        for q in QN: p[q]=mp.mpf(BGF[q](*v))
        if weyl: p['d0'],p['d2']=-p['s0']*p['sn'],-p['s0']*p['cs']   # calm dust gathers speed from the push's own slope
    p['weyl']=weyl
    return p
def mats(g,p,k):
    f,ent=Q[g]; n=len(f); ix={a:i for i,a in enumerate(f)}
    M=[mp.zeros(n) for _ in range(3)]
    kk=[0,0,k]; v=[p[q] for q in names]
    def fac(jet,x=None):    # field ~ exp(ikz - iwt): power of w and factor; x: derivative with respect to k_x
        ds=list(jet[2])
        if x is None: ways=[ds]; pre=mp.mpc(1)
        else: ways=[ds[:i]+ds[i+1:] for i in range(len(ds)) if ds[i]==x]; pre=mp.mpc(1j)
        t=mp.mpc(0)
        for wy in ways:
            r=pre
            for d in wy: r*=1j*kk[d]
            t+=r
        return t*(-1j)**jet[1]
    sl=[p['s0']*p['sn'],0,p['s0']*p['cs']]
    T={(x,z):mp.zeros(n) for x in (0,1) for z in (0,1)}; T1={q:mp.zeros(n) for q in T}
    for a,b,co,ct,cy in ent:
        val=co(*v); vt=ct(*v); vy=cy(*v) if p['weyl'] else 0
        for l,r in ((a,b),(b,a)):
            i,j=ix[l[0]],ix[r[0]]; fl,fr=mp.conj(fac(l)),fac(r); nl,nr=l[1],r[1]
            M[nl+nr][i,j]+=val*fl*fr
            raw=fl*fr/((1j)**nl*(-1j)**nr); T[nl,nr][i,j]+=val*raw; T1[nl,nr][i,j]+=vt*raw
            # a coefficient t*vt acts through its rate: i/2 (d_w a* b - a* d_w b)
            if vt!=0 and nl!=nr: M[nl+nr-1][i,j]+=vt*0.5j*(nl-nr)*fl*fr
            # a coefficient x_j s_j (from y = y0 + s.x) acts through its slope: -i/2 (d_k a* b - a* d_k b)
            if vy!=0:
                for x in (0,2):
                    ex=-0.5j*sl[x]*vy*(mp.conj(fac(l,x))*fr-fl*fac(r,x)); M[nl+nr][i,j]+=ex; T[nl,nr][i,j]+=ex/((1j)**nl*(-1j)**nr)
    # push off: W is flat, so the sideways part of the flux ripple appears nowhere; such empty rows are left out
    keep=[i for i in range(n) if any(M[q][i,j]!=0 for q in range(3) for j in range(n))]
    M=[mp.matrix([[A[i,j] for j in keep] for i in keep]) for A in M]
    global LAST,RAW; RAW=(T,T1,keep); LAST=[f[i] for i in keep]
    return M
def scale(M,k):   # rescale fields so that entries are of order one (does not move roots)
    n=M[0].rows; s=[]
    for i in range(n):
        m=max(max(abs(M[q][i,j]) for j in range(n))*k**q for q in range(3)); s.append(1/mp.sqrt(m) if m>0 else mp.mpf(1))
    return [mp.matrix([[Mq[i,j]*s[i]*s[j] for j in range(n)] for i in range(n)]) for Mq in M],s
def detpoly(M,wsc,deg=24):
    N=deg+1; vals=[]
    for m in range(N):
        w=wsc*mp.expjpi(mp.mpf(2)*m/N); vals.append(mp.det(M[0]+w*M[1]+w*w*M[2]))
    return [sum(vals[m]*mp.expjpi(-mp.mpf(2)*m*q/N) for m in range(N))/N for q in range(N)]   # coeff*wsc^q
def modes(g,p,k,wsc=None):
    M,s=scale(mats(g,p,k),k); wsc=wsc or k
    co=detpoly(M,wsc); big=max(abs(x) for x in co); tol=big*mp.mpf(10)**(-110)
    d=max(i for i,x in enumerate(co) if abs(x)>tol); low=min(i for i,x in enumerate(co) if abs(x)>tol)
    r=mp.polyroots(co[low:d+1][::-1],maxsteps=2000,extraprec=1200) if d>low else []
    return d,low,sorted([x*wsc for x in r],key=lambda x:-abs(x)),M
AUX=('phi','B0','B1','B2','y','P0','P1','P2')
def kinetic(g,M,ca_=0):
    f=LAST; aux=[i for i,a in enumerate(f) if a in AUX]; dy=[i for i,a in enumerate(f) if a not in AUX]
    sub=lambda A,r,q:mp.matrix([[A[i,j] for j in q] for i in r])
    inv=sub(M[0],aux,aux)**-1
    m1=sub(M[1],aux,dy); m1h=sub(M[1],dy,aux)
    return sub(M[2],dy,dy)-m1h*inv*m1, aux, dy, inv, sub
def signature(K):
    ev=mp.eighe((K+K.H)/2,eigvals_only=True); return sum(1 for x in ev if x>0),sum(1 for x in ev if x<0)
def modesign(g,M,w):  # sign of v^dagger K v on the mode's own shape
    K,aux,dy,inv,sub=kinetic(g,M); A=M[0]+w*M[1]+w*w*M[2]
    R=sub(A,dy,dy)-sub(A,dy,aux)*inv*sub(A,aux,dy)
    n=R.rows; v=mp.matrix([mp.mpf(1)/(i+3) for i in range(n)])
    sh=mp.eye(n)*max(abs(R[i,j]) for i in range(n) for j in range(n))*mp.mpf(10)**-60
    for _ in range(4): v=mp.lu_solve(R+sh,v); v/=mp.norm(v)
    q=mp.re((v.H*K*v)[0]); return q/ mp.re((v.H*v)[0]), v

def exact0(g,p,k,extra=False):
    """Eliminate phi,B,y,P exactly, d/dt acting on the t-terms too; at t=0 the ripples obey R q'' + S q' + U q = 0.
    Needs the block of phi,B,y,P to be invertible (push on)."""
    mats(g,p,k); T,T1,keep=RAW; f=Q[g][0]
    a=[i for i in keep if f[i] in AUX]; d=[i for i in keep if f[i] not in AUX]
    sub=lambda A,r,q:mp.matrix([[A[i,j] for j in q] for i in r])
    A,A1=sub(T[0,0],a,a),sub(T1[0,0],a,a); C,C1=sub(T[0,1],a,d),sub(T1[0,1],a,d); E,E1=sub(T[0,0],a,d),sub(T1[0,0],a,d)
    K,K1=sub(T[1,1],d,d),sub(T1[1,1],d,d); H,H1=sub(T[1,0],d,d),sub(T1[1,0],d,d); V=sub(T[0,0],d,d)
    sc=mp.diag([1/mp.sqrt(max(abs(A[i,j]) for j in range(A.rows))) for i in range(A.rows)])
    Ai=sc*((sc*A*sc)**-1)*sc
    a_v,a_q=-Ai*C,-Ai*E                                   # a = a_v q' + a_q q
    ad_a,ad_v,ad_q=-Ai*C,-Ai*(A1*a_v+C1+E),-Ai*(A1*a_q+E1)  # a'
    R=-(K+C.H*ad_a); S=-(K1+H+C1.H*a_v+C.H*ad_v)+H.H+E.H*a_v; U=-(H1+C1.H*a_q+C.H*ad_q)+V+E.H*a_q
    n=R.rows; sz=[1/mp.sqrt(max(abs(R[i,j])*k*k+abs(U[i,j]) for j in range(n))) for i in range(n)]
    D=mp.diag(sz); R,S,U=D*R*D,D*S*D,D*U*D
    N=19; vals=[mp.det(U+(k*mp.expjpi(mp.mpf(2)*m/N))*S+(k*mp.expjpi(mp.mpf(2)*m/N))**2*R) for m in range(N)]
    co=[sum(vals[m]*mp.expjpi(-mp.mpf(2)*m*q/N) for m in range(N))/N for q in range(N)]
    big=max(abs(x) for x in co); lo=min(i for i,x in enumerate(co) if abs(x)>big*mp.mpf(10)**-110)
    r=mp.polyroots(co[lo:][::-1],maxsteps=2000,extraprec=1200)
    r=sorted([x*k*c for x in r],key=lambda x:-abs(x))      # rates sigma in 1/s: q ~ exp(sigma t)
    out=[-x*x for x in r]
    if not extra: return out,signature(-R)
    # sign of the motion energy v^dagger K v (after all constraints) for the largest root
    s=r[0]/c; X=U+s*S+s*s*R; v=mp.matrix([mp.mpf(1)/(i+3) for i in range(n)])
    X=X+mp.eye(n)*max(abs(X[i,j]) for i in range(n) for j in range(n))*mp.mpf(10)**-70
    for _ in range(3): v=mp.lu_solve(X,v); v/=mp.norm(v)
    return out,signature(-R),mp.re((v.H*(-R)*v)[0])/max(abs(R[i,j]) for i in range(n) for j in range(n)),r
def series(g,p,k,nmax=60,seed=1,what='phi'):
    """True motion with the t-terms kept: ripple q(t)=sum q_n t^n solved order by order from the exact equations.
    Returns b_n = n! a_n of the lapse ripple phi. A sum of modes exp(s_j t) in phi gives b_n = sum c_j s_j^n."""
    mats(g,p,k); T,T1,keep=RAW; f=Q[g][0]
    a=[i for i in keep if f[i] in AUX]; d=[i for i in keep if f[i] not in AUX]; ip=[f[i] for i in a].index(what)
    sub=lambda A,r,q:mp.matrix([[A[i,j] for j in q] for i in r])
    A,A1,C,C1,E,E1=sub(T[0,0],a,a),sub(T1[0,0],a,a),sub(T[0,1],a,d),sub(T1[0,1],a,d),sub(T[0,0],a,d),sub(T1[0,0],a,d)
    K,K1,H,H1,V,V1=sub(T[1,1],d,d),sub(T1[1,1],d,d),sub(T[1,0],d,d),sub(T1[1,0],d,d),sub(T[0,0],d,d),sub(T1[0,0],d,d)
    sc=mp.diag([1/mp.sqrt(max(abs(A[i,j]) for j in range(A.rows))) for i in range(A.rows)])
    Ai=sc*((sc*A*sc)**-1)*sc; R=K-C.H*Ai*C; n=R.rows
    s=mp.diag([1/mp.sqrt(max(abs(R[i,j]) for j in range(n))) for i in range(n)]); Ri=s*((s*R*s)**-1)*s
    z=mp.zeros(n,1); za=mp.zeros(len(a),1)
    q=[mp.matrix([mp.mpf((7*i*seed+3)%11+1)/7 for i in range(n)]),mp.matrix([k*mp.mpf(1)/mp.mpf(10)**6*((5*i+seed)%7-3) for i in range(n)])]
    av=[-Ai*(C*q[1]+E*q[0])]
    for m in range(nmax):
        r=A1*av[m]+(m+1)*(C1*q[m+1])+E*q[m+1]+E1*q[m]
        rhs=(m+1)*(H.H*q[m+1])+m*(H1.H*q[m])+V*q[m]+(V1*q[m-1] if m else z)+E.H*av[m]+(E1.H*av[m-1] if m else z)
        rhs-=(m+1)*((m+1)*(K1*q[m+1])+H*q[m+1]+H1*q[m]+C1.H*av[m]-C.H*(Ai*r))
        q.append(Ri*rhs/((m+1)*(m+2))); av.append(-Ai*(r+(m+2)*(C*q[m+2])))
    return [mp.factorial(i)*x[ip] for i,x in enumerate(av)]
def prony(b,m,at):
    """fit b_{n+m} = sum r_i b_{n+i}, from n = at; returns -s^2 in s^-2 for each s"""
    sc=abs(b[at+2*m]/b[at])**(mp.mpf(1)/(2*m)); bb=[b[at+i]/sc**i for i in range(2*m+1)]
    M=mp.matrix([[bb[n+i] for i in range(m)] for n in range(m)]); r=mp.lu_solve(M,mp.matrix([bb[n+m] for n in range(m)]))
    x=mp.polyroots([1]+[-r[i] for i in range(m-1,-1,-1)],maxsteps=2000,extraprec=800)
    return sorted([-(y*sc*c)**2 for y in x],key=lambda y:-abs(y))
