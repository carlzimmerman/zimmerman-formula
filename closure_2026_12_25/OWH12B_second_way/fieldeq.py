"""Second, independent derivation.  The full (nonlinear) field equations of the action,
written out one by one in 3+1 form with the clock as time, are evaluated on
   background + first-order plane ripple exp(i(kz - w t))
with a number type that carries (value, first-order part).  Nothing of second order in
the action is ever formed.  Units: c = 1, k = 1, 4 pi G = 1, so kappa = 16 pi G = 4.
In these units |P| = a D, dW/d|P| = a E(D), d2W/d|P|2 = dE/dD.
Variables: N, N^i, h_ij, Y_i = N y_i, chi_i (form A) or the flux density p_i^m = sqrt(h) P_i^m
(form B), and three displacements per dust.
"""
from fractions import Fraction as F
import mpmath as mp

# ---------- numbers: exact Gaussian rationals, or mpmath complex ----------
class GQ:
    __slots__=("r","i")
    def __init__(s,r=0,i=0): s.r=r if isinstance(r,F) else F(r); s.i=i if isinstance(i,F) else F(i)
    @staticmethod
    def c(x): return x if isinstance(x,GQ) else GQ(x)
    def __add__(s,o): o=GQ.c(o); return GQ(s.r+o.r,s.i+o.i)
    __radd__=__add__
    def __neg__(s): return GQ(-s.r,-s.i)
    def __sub__(s,o): o=GQ.c(o); return GQ(s.r-o.r,s.i-o.i)
    def __rsub__(s,o): return GQ.c(o)-s
    def __mul__(s,o):
        o=GQ.c(o); return GQ(s.r*o.r-s.i*o.i,s.r*o.i+s.i*o.r)
    __rmul__=__mul__
    def __truediv__(s,o):
        o=GQ.c(o); n=o.r*o.r+o.i*o.i
        return GQ((s.r*o.r+s.i*o.i)/n,(s.i*o.r-s.r*o.i)/n)
    def __rtruediv__(s,o): return GQ.c(o)/s
    def zero(s): return s.r==0 and s.i==0
    def conj(s): return GQ(s.r,-s.i)
    def mag(s): return abs(s.r)+abs(s.i)
    def __repr__(s): return f"({s.r}+{s.i}i)"

class Exact:
    name="exact"
    I=GQ(0,1)
    @staticmethod
    def num(x): return GQ.c(x)
    @staticmethod
    def sqrt(z):
        import math
        assert z.i==0 and z.r>=0
        n,d=math.isqrt(z.r.numerator),math.isqrt(z.r.denominator)
        assert n*n==z.r.numerator and d*d==z.r.denominator, "not a perfect square"
        return GQ(F(n,d))
    zero=staticmethod(lambda z:z.zero())
    conj=staticmethod(lambda z:z.conj())
    mag=staticmethod(lambda z:z.mag())

class MP:
    name="mp"
    I=mp.mpc(0,1)
    @staticmethod
    def num(x):
        if isinstance(x,F): return mp.mpc(mp.mpf(x.numerator)/x.denominator)
        return mp.mpc(x)
    sqrt=staticmethod(lambda z:mp.sqrt(z))
    zero=staticmethod(lambda z:z==0)
    conj=staticmethod(lambda z:mp.conj(z))
    mag=staticmethod(lambda z:abs(z))

# ---------- value + first-order part; the first-order part is kept as
#            {(field, number of time derivatives): coefficient} ----------
class Q:
    __slots__=("b","l")
    B=None
    def __init__(s,b=0,l=None): s.b=Q.B.num(b); s.l=l or {}
    @staticmethod
    def c(x): return x if isinstance(x,Q) else Q(x)
    def __add__(s,o):
        o=Q.c(o); l=dict(s.l)
        for k,v in o.l.items(): l[k]=l[k]+v if k in l else v
        return Q(s.b+o.b,l)
    __radd__=__add__
    def __neg__(s): return Q(-s.b,{k:-v for k,v in s.l.items()})
    def __sub__(s,o): return s+(-Q.c(o))
    def __rsub__(s,o): return Q.c(o)-s
    def __mul__(s,o):
        o=Q.c(o); l={}
        if not Q.B.zero(o.b):
            for k,v in s.l.items(): l[k]=v*o.b
        if not Q.B.zero(s.b):
            for k,v in o.l.items(): l[k]=l[k]+v*s.b if k in l else v*s.b
        return Q(s.b*o.b,l)
    __rmul__=__mul__
    def inv(s):
        f=Q.B.num(-1)/(s.b*s.b)
        return Q(Q.B.num(1)/s.b,{k:v*f for k,v in s.l.items()})
    def __truediv__(s,o): return s*Q.c(o).inv()
    def __rtruediv__(s,o): return Q.c(o)*s.inv()
def sqrt(q):
    r=Q.B.sqrt(q.b); f=Q.B.num(F(1,2))/r
    return Q(r,{k:v*f for k,v in q.l.items()})
def func(q,f0,f1):            # f(q) with known value f0 and slope f1 at the background
    f1=Q.B.num(f1); return Q(f0,{k:v*f1 for k,v in q.l.items()})
def dt(q):                    # d/dt: raises the count; the factor (-i w) is put in later
    return Q(0,{(k,n+1):v for (k,n),v in q.l.items()})
def dx(q,m):                  # background values are constants; ripple only along z
    return Q(0,{k:v*Q.B.I for k,v in q.l.items()}) if m==2 else Q(0)

R3=range(3)
def build(B,form,lam,kinds,ords,gauge="h",Y0=0):
    """kinds: list of dict(rho, P0=|P|, n=(nx,ny,nz), W0,W1,W2, v=(..)); ords: list of dict(rho, v).
    returns names, M with M[row][col] = {nt: coef}; rows are dS/d(field) of the same name."""
    Q.B=B
    names=["N","B0","B1","B2","h00","h01","h11","h02","h12","h22"]
    for i in range(len(kinds)):
        names.append(f"Y{i}")
        names+= [f"X{i}"] if form=="A" else [f"P{i}{m}" for m in R3]
    dusts=[dict(rho=q["rho"],v=q.get("v",(0,0,0)),kind=i) for i,q in enumerate(kinds)]
    dusts+=[dict(rho=q["rho"],v=q.get("v",(0,0,0)),kind=None) for q in ords]
    for a in range(len(dusts)): names+=[f"x{a}{m}" for m in R3]
    drop={"h":["h02","h12","h22"],"iso":["h02","h12","h22"],"xi":[f"x{len(dusts)-1}{m}" for m in R3],"none":[]}[gauge]
    one=B.num(1)
    def fld(nm,bg=0): return Q(bg,{} if nm in drop else {(nm,0):one})
    N=fld("N",1); Bs=[fld(f"B{m}") for m in R3]
    h=[[None]*3 for _ in R3]
    for i in R3:
        for j in range(i,3): h[i][j]=h[j][i]=fld(f"h{i}{j}",1 if i==j else 0)
    if gauge=="iso": h[2][2]=F(1,2)*(h[0][0]+h[1][1])      # second gauge: h_zz = (h_xx+h_yy)/2
    det=(h[0][0]*(h[1][1]*h[2][2]-h[1][2]*h[2][1])-h[0][1]*(h[1][0]*h[2][2]-h[1][2]*h[2][0])
         +h[0][2]*(h[1][0]*h[2][1]-h[1][1]*h[2][0]))
    di=det.inv()
    def cof(i,j):
        a=[x for x in R3 if x!=i]; b=[x for x in R3 if x!=j]
        s=1 if (i+j)%2==0 else -1
        return s*(h[a[0]][b[0]]*h[a[1]][b[1]]-h[a[0]][b[1]]*h[a[1]][b[0]])
    H=[[cof(j,i)*di for j in R3] for i in R3]
    rh=sqrt(det)
    def S(gen):
        t=Q(0)
        for x in gen: t=t+x
        return t
    dh=[[[dx(h[i][j],m) for m in R3] for j in R3] for i in R3]
    Gm=[[[S(F(1,2)*H[i][l]*(dh[l][k][j]+dh[l][j][k]-dh[j][k][l]) for l in R3) for k in R3] for j in R3] for i in R3]
    Ric=[[S(dx(Gm[k][i][j],k) for k in R3)-S(dx(Gm[k][i][k],j) for k in R3)
          +S(Gm[k][k][l]*Gm[l][i][j]-Gm[k][j][l]*Gm[l][i][k] for k in R3 for l in R3) for j in R3] for i in R3]
    def up2(T): return [[S(H[i][k]*H[j][l]*T[k][l] for k in R3 for l in R3) for j in R3] for i in R3]
    Ru=up2(Ric); Rs=S(H[i][j]*Ric[i][j] for i in R3 for j in R3)
    dN=[dx(N,m) for m in R3]
    DDN=[[dx(dN[i],j)-S(Gm[k][i][j]*dN[k] for k in R3) for j in R3] for i in R3]
    DDNu=up2(DDN); LapN=S(H[i][j]*DDN[i][j] for i in R3 for j in R3)
    dB=[[dx(Bs[k],i) for i in R3] for k in R3]        # dB[k][i] = d_i N^k
    Kl=[[(dt(h[i][j])-S(Bs[k]*dh[i][j][k]+h[k][j]*dB[k][i]+h[i][k]*dB[k][j] for k in R3))/(2*N) for j in R3] for i in R3]
    Ku=up2(Kl); K=S(H[i][j]*Kl[i][j] for i in R3 for j in R3)
    KK=S(Kl[i][j]*Ku[i][j] for i in R3 for j in R3)
    kap=4; L1=1+lam
    Pi=[[rh*(Ku[i][j]-L1*H[i][j]*K)/kap for j in R3] for i in R3]
    KKm=[[S(Ku[i][k]*S(h[k][l]*Ku[l][j] for l in R3) for k in R3) for j in R3] for i in R3]
    E={}
    # lapse equation (constraint), gravity part
    E["N"]=rh/kap*(Rs-KK+L1*K*K)
    for k in R3:
        E[f"B{k}"]=S(-1*Pi[i][j]*dh[i][j][k] for i in R3 for j in R3)+2*S(dx(S(Pi[i][j]*h[j][k] for j in R3),i) for i in R3)
    Eh=[[None]*3 for _ in R3]
    for i in R3:
        for j in R3:
            Eh[i][j]=(-1*dt(Pi[i][j])+S(dx(Bs[k]*Pi[i][j],k)-Pi[k][j]*dB[i][k]-Pi[i][k]*dB[j][k] for k in R3)
              -N*rh/kap*(Ru[i][j]-F(1,2)*H[i][j]*Rs)+rh/kap*(DDNu[i][j]-H[i][j]*LapN)
              +N*rh/kap*(F(1,2)*H[i][j]*(KK-L1*K*K)-2*(KKm[i][j]-L1*K*Ku[i][j])))
    # the push
    dYs=[]
    dus=[]
    for a,u in enumerate(dusts):
        xi=[fld(f"x{a}{m}") for m in R3]; v0=u["v"]
        adv=lambda q,v0=v0: dt(q)+S(v0[m]*dx(q,m) for m in R3)
        v=[Q(v0[m])+adv(xi[m]) for m in R3]
        rs=Q(u["rho"])*(1-S(dx(xi[m],m) for m in R3))
        dus.append((v,rs,adv))
    for i,q in enumerate(kinds):
        Y=fld(f"Y{i}",Y0); s=[q["W1"]*q["n"][m] for m in R3]
        dY=[Q(s[m])+dx(Y,m) for m in R3]; dYs.append((dY,s))
        nu=q["rho"]; rs=dus[i][1]
        if form=="A":
            X=fld(f"X{i}"); Pl=[Q(q["P0"]*q["n"][m])+dx(X,m) for m in R3]
            Pu=[S(H[m][n]*Pl[n] for n in R3) for m in R3]
            Pm=sqrt(S(Pl[m]*Pu[m] for m in R3))
            W=func(Pm,q["W0"],q["W1"]); W1=func(Pm,q["W1"],q["W2"])
            E[f"Y{i}"]=-1*S(dx(rh*Pu[m],m) for m in R3)+rh*nu-rs
            dYu=[S(H[m][n]*dY[n] for n in R3) for m in R3]
            E[f"X{i}"]=-1*S(dx(rh*dYu[m]-N*rh*W1*Pu[m]/Pm,m) for m in R3)
            PdY=S(Pl[m]*dYu[m] for m in R3)
            for a in R3:
                for b in R3:
                    Eh[a][b]=Eh[a][b]+rh*(F(1,2)*H[a][b]*PdY-F(1,2)*(Pu[a]*dYu[b]+Pu[b]*dYu[a]))\
                      -N*rh*(F(1,2)*H[a][b]*W-W1*Pu[a]*Pu[b]/(2*Pm))+F(1,2)*rh*nu*Y*H[a][b]
        else:
            p=[fld(f"P{i}{m}",q["P0"]*q["n"][m]) for m in R3]
            pl=[S(h[m][n]*p[n] for n in R3) for m in R3]
            pm=sqrt(S(pl[m]*p[m] for m in R3)); Pm=pm/rh
            W=func(Pm,q["W0"],q["W1"]); W1=func(Pm,q["W1"],q["W2"])
            E[f"Y{i}"]=-1*S(dx(p[m],m) for m in R3)+rh*nu-rs
            for m in R3: E[f"P{i}{m}"]=dY[m]-N*W1*pl[m]/pm
            for a in R3:
                for b in R3:
                    Eh[a][b]=Eh[a][b]-N*rh*(F(1,2)*H[a][b]*(W-W1*Pm)+W1*p[a]*p[b]/(2*Pm*rh*rh))+F(1,2)*rh*nu*Y*H[a][b]
        E["N"]=E["N"]-rh*W
    for a,u in enumerate(dusts):
        v,rs,adv=dus[a]; v0=u["v"]
        w=[v[m]+Bs[m] for m in R3]; wl=[S(h[m][n]*w[n] for n in R3) for m in R3]
        g=sqrt(N*N-S(wl[m]*w[m] for m in R3)); ul=[wl[m]/g for m in R3]
        E["N"]=E["N"]-rs*N/g
        for k in R3: E[f"B{k}"]=E[f"B{k}"]+rs*ul[k]
        for i in R3:
            for j in R3: Eh[i][j]=Eh[i][j]+rs*w[i]*w[j]/(2*g)
        for i in R3:
            f=-1*(N*dN[i]-F(1,2)*S(dh[j][k][i]*w[j]*w[k] for j in R3 for k in R3)-S(wl[k]*dB[k][i] for k in R3))/g
            if u["kind"] is not None:
                dY,s=dYs[u["kind"]]; f=f-(dY[i]-s[i])     # the uniform slope is held from outside
            E[f"x{a}{i}"]=u["rho"]*(f-adv(ul[i]))
    for i in R3:
        for j in range(i,3): E[f"h{i}{j}"]=Eh[i][j] if i==j else Eh[i][j]+Eh[j][i]
    if gauge=="iso":
        for r in ("h00","h11"): E[r]=E[r]+F(1,2)*E["h22"]
    act=[n for n in names if n not in drop]
    M=[]
    for r in act:
        row=[{} for _ in act]; ix={n:c for c,n in enumerate(act)}
        for (nm,nt),v in E[r].l.items():
            if not B.zero(v): row[ix[nm]][nt]=v*{0:B.num(1),1:-1*B.I,2:B.num(-1)}[nt]
        M.append(row)
    resid={r:E[r].b for r in act}
    dropped={r:E[r] for r in drop}
    return act,M,resid,dropped

def at(B,M,w):
    w=B.num(w); w2=w*w; f={0:B.num(1),1:w,2:w2}
    out=[]
    for row in M:
        o=[]
        for e in row:
            t=B.num(0)
            for nt,v in e.items(): t=t+v*f[nt]
            o.append(t)
        out.append(o)
    return out

def det(B,A):
    A=[r[:] for r in A]; n=len(A); d=B.num(1)
    for c in range(n):
        if B is MP:                       # scale rows, pick the largest
            p=max(range(c,n),key=lambda r:B.mag(A[r][c]))
        else:
            nz=[r for r in range(c,n) if not B.zero(A[r][c])]
            if not nz: return B.num(0)
            p=nz[0]
        if B.zero(A[p][c]): return B.num(0)
        if p!=c: A[p],A[c]=A[c],A[p]; d=-d
        d=d*A[c][c]; iv=B.num(1)/A[c][c]
        for r in range(c+1,n):
            if not B.zero(A[r][c]):
                f=A[r][c]*iv
                A[r]=[A[r][k]-f*A[c][k] if k>c else B.num(0) for k in range(n)]
    return d

def charpoly(B,M,deg,scale=1):
    """det M(w) as a polynomial in w, coefficients low to high, by Newton interpolation"""
    xs=[B.num(scale)*B.num(j-deg//2) for j in range(deg+1)]
    ys=[det(B,at(B,M,x)) for x in xs]
    c=ys[:]
    for j in range(1,deg+1):
        for i in range(deg,j-1,-1): c[i]=(c[i]-c[i-1])/(xs[i]-xs[i-j])
    pol=[B.num(0)]*(deg+1); pol[0]=c[deg]
    for i in range(deg-1,-1,-1):
        new=[B.num(0)]*(deg+1)
        for j in range(deg):
            new[j+1]=new[j+1]+pol[j]
            new[j]=new[j]-xs[i]*pol[j]
        new[0]=new[0]+c[i]
        new[deg]=new[deg]
        pol=new
    return pol

def hermitian(B,act,M):
    """largest |M - M^+| for real w, relative to the size of the two entries' own row/col; exact zero in exact mode"""
    bad=[]
    for i in range(len(act)):
        for j in range(len(act)):
            for nt in (0,1,2):
                a=M[i][j].get(nt,B.num(0)); b=B.conj(M[j][i].get(nt,B.num(0)))
                if not B.zero(a-b): bad.append((act[i],act[j],nt,a,b))
    return bad
