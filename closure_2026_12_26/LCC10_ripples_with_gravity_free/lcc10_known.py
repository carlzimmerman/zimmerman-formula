#!/usr/bin/env python3
"""LCC10: known answers for the definitions in LCC10_Statement.lean, copied here line by line (mix, stand, short, soft, rate, swell, bent, toll, store, om, Obeys, Old) and LCC9's dens.
(a) mix has the lapse N, and gravity's part with first slopes is the lapse, drift and shape form plus two curls. (b) S2: the part of the whole action even in r, over r^2, on a bent home with curved slices, against soft; ripples and home are waves, so the box is summed exactly with five points a direction.
(c) five waves, a gravity wave and other names for the places, all at once: the equations hold, the energy is kept, the bending rate obeys S4 (c). (d) om against STA1B's patches. (e) RFM3's waves grow as in EWG1. (f) S7's world at rest obeys the equations of all its fields.
python3 -B lcc10_known.py -> lcc10_known.out, about a minute on four processors | MUTATE -> lcc10_known_MUTATE.out, exit 1: the swelling counted once where it counts 1 + lam times in soft, lam where weak(lam) belongs, 4 pi for 8 pi in S7's world. Information only; adopts nothing; footings never pooled."""
import mpmath as mp, numpy as np, random, sys, os, time; from multiprocessing import Pool
MUT = "MUTATE" in sys.argv; HERE = os.path.dirname(os.path.abspath(__file__)); LG = []; bad = 0
def ok(c, s):
    global bad; bad += not c; LG.append(("PASS " if c else "FAIL ") + s); print(LG[-1], flush=True)
mp.mp.dps=45; random.seed(4); R=lambda: mp.mpf(random.randint(-9,9))/10
r3=range(3); r4=range(4)
c=dict(G=mp.mpf(13)/10,a0=mp.mpf(7)/10,D0=mp.mpf(1)/5,eps=mp.mpf(1)/20); lam=mp.mpf(4)/10; Lam=mp.mpf(3)/10; pi=mp.pi
def flux(E): return max(c['D0'],E/(1+E))+c['eps']*E
def push(D):
    b=1+c['eps']-D; return (-b+mp.sqrt(b*b+4*c['eps']*D))/(2*c['eps'])
def slope(p): return c['a0']*push(4*pi*c['G']*p/c['a0'])
s0=mp.mpf(9)/10; carry=c['a0']/(4*pi*c['G'])*flux(s0/c['a0']); stiff=4*pi*c['G']/((c['a0']/(c['a0']+s0))**2+c['eps'])
assert abs(slope(carry)-s0)<1e-40
# W near carry: series of the integral, sixth order is far more than needed
Wc=mp.taylor(slope,carry,8)
def W(p): d=p-carry; return sum(Wc[n]*d**(n+1)/(n+1) for n in range(9))
n=[mp.mpf(2)/7,mp.mpf(3)/7,mp.mpf(6)/7]; b=[s0*v for v in n]; P0=[carry*v for v in n]
# home: quadratic polynomials in x
def poly(v0): return (v0,[(R(),R()) for _ in r3])
LL=[None]
def ev(f,x): return f[0]+LL[0]*sum(A*mp.cos(x[i]/LL[0])+B*mp.sin(x[i]/LL[0]) for i,(A,B) in enumerate(f[1]))
def dv(f,x,i): A,B=f[1][i]; return -A*mp.sin(x[i]/LL[0])+B*mp.cos(x[i]/LL[0])
HN=poly(mp.mpf(1)); Hh={}
for i in r3:
    for j in range(i,3): Hh[i,j]=Hh[j,i]=poly(mp.mpf(1 if i==j else 0))
HY=poly(R()); HP=[poly(P0[i]) for i in r3]; nu,kap,mu=R(),R(),R()
M=[mp.mpf(3)/10,mp.mpf(7)/10]; m=[mp.mpf(0),mp.mpf(6)/10]; f=[0,1]
# ripple: sum of two waves cos/sin(w.e)
Wv=[(1,1,0,-1),(-1,0,1,1)]
def rp(): return [(R(),R()) for _ in Wv]
def rv(g,e): return sum(A*mp.cos(sum(w[a]*e[a] for a in r4))+B*mp.sin(sum(w[a]*e[a] for a in r4)) for (A,B),w in zip(g,Wv))
def rd(g,e,k): return sum(w[k]*(-A*mp.sin(sum(w[a]*e[a] for a in r4))+B*mp.cos(sum(w[a]*e[a] for a in r4))) for (A,B),w in zip(g,Wv))
def rdd(g,e,k,l): return sum(-w[k]*w[l]*(A*mp.cos(sum(w[a]*e[a] for a in r4))+B*mp.sin(sum(w[a]*e[a] for a in r4))) for (A,B),w in zip(g,Wv))
Ga=rp(); Gb=[rp() for _ in r3]; Gs={}; Gu=rp(); Gp=[rp() for _ in r3]; Gx=[[rp() for _ in r3] for _ in M]
for i in r3:
    for j in range(i,3): Gs[i,j]=Gs[j,i]=rp()
def fields(e,l,r,E):
    """metric, y, kap at the event with glass-coordinates E; slopes in true coordinates"""
    x=[l*E[i+1] for i in r3]
    N=ev(HN,x)+r*rv(Ga,E); dN=[r*rd(Ga,E,0)/l**2]+[dv(HN,x,i)+r*rd(Ga,E,i+1)/l for i in r3]
    V=[r*l*rv(Gb[i],E) for i in r3]; dV=[[r*l*rd(Gb[i],E,0)/l**2 for i in r3]]+[[r*rd(Gb[i],E,k+1) for i in r3] for k in r3]
    h=[[ev(Hh[i,j],x)+r*l**2*rv(Gs[i,j],E) for j in r3] for i in r3]
    dh=[[[r*rd(Gs[i,j],E,0) for j in r3] for i in r3]]+[[[dv(Hh[i,j],x,k)+r*l*rd(Gs[i,j],E,k+1) for j in r3] for i in r3] for k in r3]
    return x,N,dN,V,dV,h,dh
def dens(E,l,r):
    LL[0]=l
    x,N,dN,V,dV,h,dh=fields(None,l,r,E)
    lo=[sum(h[i][j]*V[j] for j in r3) for i in r3]; g=mp.matrix(4,4); k=[mp.matrix(4,4) for _ in r4]
    g[0,0]=-N**2+sum(lo[i]*V[i] for i in r3)
    for i in r3:
        g[0,i+1]=g[i+1,0]=lo[i]
        for j in r3: g[i+1,j+1]=h[i][j]
    for q in r4:
        dl=[sum(dh[q][i][j]*V[j]+h[i][j]*dV[q][j] for j in r3) for i in r3]; k[q][0,0]=-2*N*dN[q]+sum(dl[i]*V[i]+lo[i]*dV[q][i] for i in r3)
        for i in r3:
            k[q][0,i+1]=k[q][i+1,0]=dl[i]
            for j in r3: k[q][i+1,j+1]=dh[q][i][j]
    I=g**-1; vol=mp.sqrt(-mp.det(g)); lap=1/mp.sqrt(-I[0,0])
    G=[[[sum(I[cc,d]*(k[a][d,bb]+k[bb][d,a]-k[d][a,bb]) for d in r4)/2 for bb in r4] for a in r4] for cc in r4]
    tr=[sum(G[cc][cc][d] for cc in r4) for d in r4]
    lag=vol*sum(I[a,bb]*(sum(G[cc][a][d]*G[d][bb][cc] for cc in r4 for d in r4)-sum(G[d][a][bb]*tr[d] for d in r4)) for a in r4 for bb in r4)
    dI=[-(I*k[q]*I) for q in r4]
    th=sum(-(lap**3/2*dI[a][0,0])*I[a,0]-lap*dI[a][a,0] for a in r4)+sum(tr[bb]*-(lap*I[bb,0]) for bb in r4)
    Y=sum(b[i]*x[i] for i in r3)+l*ev(HY,x)+r*l*rv(Gu,E); dY=[b[i]+l*dv(HY,x,i)+r*rd(Gu,E,i+1) for i in r3]; P=[ev(HP[i],x)+r*rv(Gp[i],E) for i in r3]
    y=Y/N; dy=[dY[i]/N-Y*dN[i+1]/N**2 for i in r3]; ln=mp.sqrt(sum(h[i][j]*P[i]*P[j] for i in r3 for j in r3))
    out=(lag-lam*vol*th**2-2*Lam*vol)/(16*pi*c['G'])+vol*(sum(P[i]*dy[i] for i in r3)-W(ln)+y*nu+kap/N*mu+y*sum(P[i]*dN[i+1] for i in r3)/N)
    for j in range(len(M)):
        X=[r*l**2*rv(Gx[j][i],E) for i in r3]; dX=[r*rd(Gx[j][i],E,0) for i in r3]; E2=[E[0]]+[E[i+1]+X[i]/l for i in r3]
        x2,N2,_,V2,_,h2,_=fields(None,l,r,E2); q=[dX[i]+V2[i] for i in r3]; Y2=sum(b[i]*x2[i] for i in r3)+l*ev(HY,x2)+r*l*rv(Gu,E2)
        out-=M[j]*mp.sqrt(N2**2-sum(h2[i][k2]*q[i]*q[k2] for i in r3 for k2 in r3))+m[j]*(f[j]*Y2+kap)
    return out
def soft(E):
    rate=[[(rd(Gs[i,j],E,0)-rd(Gb[j],E,i+1)-rd(Gb[i],E,j+1))/2 for j in r3] for i in r3]; sw=sum(rate[i][i] for i in r3)
    bent=sum(rdd(Gs[i,j],E,i+1,j+1)-rdd(Gs[j,j],E,i+1,i+1) for i in r3 for j in r3); a=rv(Ga,E); p=[rv(Gp[i],E) for i in r3]; gu=[rd(Gu,E,i+1) for i in r3]
    pn=sum(p[i]*n[i] for i in r3); pp=sum(v*v for v in p)
    return (sum(rate[i][j]**2 for i in r3 for j in r3)-(1 if MUT else 1+lam)*sw**2+a*bent)/(16*pi*c['G'])+sum(p[i]*gu[i] for i in r3)-a*s0*pn-stiff/2*pn**2-s0/carry/2*(pp-pn**2)+sum(M[j]/2*rd(Gx[j][i],E,0)**2 for j in range(len(M)) for i in r3)
def inv(m): return m**-1
def lag(g,k,n):
    I=inv(g); r=range(n)
    G=[[[sum(I[c,d]*(k[a][d,b]+k[b][d,a]-k[d][a,b]) for d in r)/2 for b in r] for a in r] for c in r]
    return mp.sqrt(abs(mp.det(g)))*sum(I[a,b]*(G[c][a][d]*G[d][b][c]-G[c][a][b]*G[d][c][d]) for a in r for b in r for c in r for d in r), G
def test():
    h=mp.eye(3)*2
    s=[[R()/3 for _ in r3] for _ in r3]
    for i in r3:
        for j in r3: h[i,j]+= (s[i][j]+s[j][i])/4
    N=mp.mpf(3)/2+R()/5; V=[R() for _ in r3]
    dN=[R() for _ in r4]; dV=[[R() for _ in r3] for _ in r4]; dh=[]
    for c in r4:
        m=mp.matrix(3,3)
        for i in r3:
            for j in range(i,3): m[i,j]=m[j,i]=R()
        dh.append(m)
    g=mp.matrix(4,4); k=[mp.matrix(4,4) for _ in r4]
    lo=[sum(h[i,j]*V[j] for j in r3) for i in r3]
    g[0,0]=-N**2+sum(lo[i]*V[i] for i in r3)
    for i in r3:
        g[0,i+1]=g[i+1,0]=lo[i]
        for j in r3: g[i+1,j+1]=h[i,j]
    for c in r4:
        dl=[sum(dh[c][i,j]*V[j]+h[i,j]*dV[c][j] for j in r3) for i in r3]
        k[c][0,0]=-2*N*dN[c]+sum(dl[i]*V[i]+lo[i]*dV[c][i] for i in r3)
        for i in r3:
            k[c][0,i+1]=k[c][i+1,0]=dl[i]
            for j in r3: k[c][i+1,j+1]=dh[c][i,j]
    L,_=lag(g,k,4)
    q=inv(h); sh=mp.sqrt(mp.det(h))
    E=mp.matrix(3,3)
    for i in r3:
        for j in r3: E[i,j]=(dh[0][i,j]-sum(V[l]*dh[l+1][i,j]+h[l,j]*dV[i+1][l]+h[i,l]*dV[j+1][l] for l in r3))/2
    qE=q*E; th=sum(qE[i,i] for i in r3); KK=sum((qE*qE)[i,i] for i in r3)
    L3,G3=lag(h,dh[1:],3)
    fl=[sh*sum(q[a,b]*G3[c][a][b]-q[c,b]*G3[a][a][b] for a in r3 for b in r3) for c in r3]
    A=sh/N*(KK-th**2)+N*L3-sum(dN[i+1]*fl[i] for i in r3)
    # F = sh/N ; dF
    dF=[sh/N*(sum((q*dh[c])[i,i] for i in r3)/2-dN[c]/N) for c in r4]
    F=sh/N; dv=sum(dV[i+1][i] for i in r3)
    c1=dF[0]*dv-sum(dF[i+1]*dV[0][i] for i in r3)
    c2=F*(dv**2-sum(dV[i+1][j]*dV[j+1][i] for i in r3 for j in r3))+sum(V[j]*dF[j+1] for j in r3)*dv-sum(V[j]*dF[i+1]*dV[j+1][i] for i in r3 for j in r3)
    return abs(L-A+c1-c2)/(1+abs(L)),abs(1/mp.sqrt(-inv(g)[0,0])/N-1),abs(mp.sqrt(-mp.det(g))/(N*sh)-1)
pts=[2*pi*mp.mpf(k)/5 for k in range(5)]

def seven():
    """S7's world: N = cosh(k z), Y' = N s, even flux, flat slices, k^2 = 8 pi G P s, Lambda = -8 pi G W(P): every free field's equation, slopes of slopes by differences"""
    s=mp.mpf(9)/10; p=c['a0']/(4*pi*c['G'])*flux(s/c['a0']); k=mp.sqrt((4 if MUT else 8)*pi*c['G']*p*s); W7=lambda q: mp.quad(slope,[0,c['a0']*c['D0']/(4*pi*c['G']),p])+s*(q-p)+stiff/2*(q-p)**2; L7=-8*pi*c['G']*W7(p); ix=[(i,j) for i in r3 for j in range(i,3)]; W0=W7(p)
    def L(f,df):                                                      # f: N, V, h, Y, P; df[q]: slopes of N, V, h, Y
        N,V,Y,P=f[0],f[1:4],f[10],f[11:14]; full=lambda v: [[v[ix.index((min(i,j),max(i,j)))] for j in r3] for i in r3]; h=full(f[4:10]); g=mp.matrix(4,4); kk=[mp.matrix(4,4) for _ in r4]; lo=[sum(h[i][j]*V[j] for j in r3) for i in r3]; g[0,0]=-N**2+sum(lo[i]*V[i] for i in r3)
        for i in r3:
            g[0,i+1]=g[i+1,0]=lo[i]
            for j in r3: g[i+1,j+1]=h[i][j]
        for q in r4:
            dh,dV=full(df[q][4:10]),df[q][1:4]; dl=[sum(dh[i][j]*V[j]+h[i][j]*dV[j] for j in r3) for i in r3]; kk[q][0,0]=-2*N*df[q][0]+sum(dl[i]*V[i]+lo[i]*dV[i] for i in r3)
            for i in r3:
                kk[q][0,i+1]=kk[q][i+1,0]=dl[i]
                for j in r3: kk[q][i+1,j+1]=dh[i][j]
        l,G=lag(g,kk,4); I=inv(g); lap=1/mp.sqrt(-I[0,0]); dI=[-(I*kk[q]*I) for q in r4]; th=sum(-(lap**3/2*dI[a][0,0])*I[a,0]-lap*dI[a][a,0] for a in r4)+sum(G[a][a][b]*-(lap*I[b,0]) for a in r4 for b in r4); v=N*mp.sqrt(mp.det(mp.matrix(h)))
        return (l-lam*v*th**2-2*L7*v)/(16*pi*c['G'])+v*(sum(P[i]*df[i+1][10] for i in r3)/N-(W0+s*(mp.sqrt(sum(h[i][j]*P[i]*P[j] for i in r3 for j in r3))-p)))
    def at(z):
        C,S=mp.cosh(k*z),mp.sinh(k*z); return [C]+[0]*3+[int(i==j) for i,j in ix]+[s*S/k,0,0,p],[[mp.mpf(0)]*11 for _ in r3]+[[k*S]+[mp.mpf(0)]*9+[s*C]]
    e=mp.mpf(10)**-14; out=[]
    def by(z,i,q=None):
        r=[]
        for t in (e,-e):
            f,df=at(z)
            if q is None: f[i]+=t
            else: df[q][i]+=t
            r.append(L(f,df))
        return (r[0]-r[1])/(2*e)
    for z in (mp.mpf(0),mp.mpf(3)/10,mp.mpf(-7)/10): out+=[abs(by(z,i)-(0 if i>10 else (by(z+e,i,3)-by(z-e,i,3))/(2*e))) for i in range(14)]
    ok(max(out)<1e-10,"S7's world at rest, three places, 14 fields: its equations hold to %s; the push's slope there is %s"%(mp.nstr(max(out),1),mp.nstr(s,3)))
def job(a):
    E, l, r = a; return (dens(E, l, r) + dens(E, l, -r) - 2 * dens(E, l, 0)) / (2 * r * r)
def waves():
    rs = np.random.default_rng(10); pi = np.pi; lam = .4; G, s = float(c["G"]), float(s0); P, st = float(carry), float(stiff); n_ = np.array([float(v) for v in n]); w3 = lam / (1 + (0 if MUT else 1.5 * lam)); cc = lam / (2 + 3 * lam)
    n1 = 16; ax = np.arange(n1) * 2 * pi / n1; X = np.stack(np.meshgrid(ax, ax, ax, indexing="ij")); fr = np.fft.fftfreq(n1, 1 / n1); kk = np.stack(np.meshgrid(fr, fr, fr, indexing="ij")); F = np.fft.fftn; D = lambda f, i: np.fft.ifftn(1j * kk[i] * F(f)).real; lap = lambda f: sum(D(D(f, i), i) for i in range(3)); one = n_[:, None, None, None]
    Q = [(np.array(q, float), rs.uniform(0, 6), rs.normal(), rs.normal()) for q in ((1, 0, 0), (2, -1, 1), (0, 3, 1), (1, 2, -2), (-3, 1, 2))]; xi = [(np.array(q, float), rs.uniform(0, 6), rs.normal(size=3), rs.normal(size=3)) for q in ((1, 1, 0), (0, 2, 1))]; gw = (np.array([0, 0, 2.]), .7, np.array([[1, .5, 0], [.5, -1, 0], [0, 0, 0]]))
    def at(t):
        z = np.zeros; a, u = z((n1,) * 3), z((n1,) * 3); p, pt = z((3,) + (n1,) * 3), z((3,) + (n1,) * 3); S, St, Stt = (z((3, 3) + (n1,) * 3) for _ in range(3)); B, Bt = z((3,) + (n1,) * 3), z((3,) + (n1,) * 3)
        for q, d, A0, B0 in Q:
            qn = q @ n_; qa = q - qn * n_; sd = q @ q - qn ** 2; q2 = q @ q; o = (qn ** 2 + P * st / s * sd) * w3 * q2 ** 2 / (8 * pi * G * P * s * sd); w = np.sqrt(o); A, A1 = A0 * np.cos(w * t) + B0 / w * np.sin(w * t), -A0 * w * np.sin(w * t) + B0 * np.cos(w * t); C, Si = np.cos(np.tensordot(q, X, 1) + d), np.sin(np.tensordot(q, X, 1) + d)
            v = -s / (st * sd + s / P * qn ** 2) * (sd * n_ - qn * qa); fn = v @ n_; a += A * C; u += (s + (st - s / P) * fn) * qn / q2 * A * Si; p += np.multiply.outer(v, A * C); pt += np.multiply.outer(v, A1 * C); T = 2 / o * (np.outer(q, q) - cc * q2 * np.eye(3)); S += np.multiply.outer(T, A * C); St += np.multiply.outer(T, A1 * C); Stt += np.multiply.outer(T, -o * A * C)
        for q, d, e, g in xi:                                              # other names: places moved by (e + g t^2) sin
            Sx, Cx = np.sin(np.tensordot(q, X, 1) + d), np.cos(np.tensordot(q, X, 1) + d); f, f1, f2 = e + g * t * t, 2 * g * t, 2 * g; sy = lambda h: np.multiply.outer(np.outer(q, h) + np.outer(h, q), Cx); S += sy(f); St += sy(f1); Stt += sy(f2); B += np.multiply.outer(f1, Sx); Bt += np.multiply.outer(f2, Sx)
        q, d, e = gw; Cx = np.cos(np.tensordot(q, X, 1) + d); S += np.multiply.outer(e, (1 + .3 * t) * Cx); St += np.multiply.outer(e, .3 * Cx); return a, u, p, pt, S, St, Stt, B, Bt
    R3 = range(3); res = []; en = []; rates = []
    for t in (0, .37, 1.9, 40.):
        a, u, p, pt, S, St, Stt, B, Bt = at(t); ra = lambda S1, B1: np.stack([np.stack([(S1[i, j] - D(B1[j], i) - D(B1[i], j)) / 2 for j in R3]) for i in R3]); r, rt = ra(St, B), ra(Stt, Bt); sw, swt = sum(r[i, i] for i in R3), sum(rt[i, i] for i in R3); de = np.eye(3); pn = np.tensordot(n_, p, 1); big = 1 + abs(S).max() + abs(Stt).max()
        bent = sum(D(D(S[i, j], j), i) - D(D(S[j, j], i), i) for i in R3 for j in R3)
        res += [abs(bent - 16 * pi * G * s * pn).max() / big, max(abs(sum(D(r[i, j] - de[i, j] * (1 + lam) * sw, i) for i in R3)).max() for j in R3) / big, max(abs(rt[i, j] - de[i, j] * (1 + lam) * swt - D(D(a, j), i) + de[i, j] * lap(a)).max() for i in R3 for j in R3) / big, abs(sum(D(p[i], i) for i in R3)).max(), max(abs(D(u, i) - s * a * n_[i] - st * pn * n_[i] - s / P * (p[i] - pn * n_[i])).max() for i in R3)]
        en.append((st / 2 * pn ** 2 + s / P / 2 * ((p ** 2).sum(0) - pn ** 2) + lam * (1 + 1.5 * lam) / (16 * pi * G) * sw ** 2).mean()); rates.append((r, sw))
    c4 = max(abs(((r - rates[0][0]) ** 2).sum((0, 1)).mean() / ((w - rates[0][1]) ** 2).mean() / (1 + 2 * lam + 1.5 * lam ** 2) - 1) for r, w in rates[1:])
    ok(max(res) < 1e-10 and np.ptp(en) / en[0] < 1e-10 and c4 < 1e-10, "five waves, a gravity wave and other names of the places at once obey the equations to %.0e; energy %.6f the same at four times to %.0e; bending against swelling as in S4 (c) to %.0e" % (max(res), en[0], np.ptp(en) / en[0], c4))
def patches():
    pi = np.pi; c0, kpc, a0, D0, eps = 2.99792458e8, 3.0856775814913673e19, 9.3603e-11 / 2.99792458e8 ** 2, .08 / 1.08, .003; car = lambda x: a0 / (4 * pi) * (max(D0, x / (a0 + x)) + eps * x / a0); sti = lambda x: 4 * pi / ((a0 / (a0 + x)) ** 2 + eps); wk = lambda l: l if MUT else l / (1 + 1.5 * l); e, ti = [], []
    for (E, wl, an), k3 in {(.3, 10, 45): 6.31151e12, (.3, 10, 80): 3.65094e12, (10., 1, 45): 1.89745e13}.items():
        s, q2 = E * a0, (2 * pi / (wl * kpc)) ** 2; sd = q2 * np.sin(np.radians(an)) ** 2; qn2 = q2 - sd; one = qn2 + car(s) * sti(s) / s * sd; o = one * wk(1e-3) * q2 ** 2 / (8 * pi * car(s) * s * sd); e.append(abs(o / q2 / k3 - 1)); ti.append(one / o)
    ok(max(e) < 1e-5, "om at lam = 0.001 against STA1B's three patches, full action with gravity and matter free: worst %.0e; what short leaves out, the tilt of the slices, is at most %.0e of it" % (max(e), max(ti)))
    s = .3 * a0; q2 = (2 * pi / (10 * kpc)) ** 2; ke2 = ka2 = q2 / 2; p = car(s); g = -(ke2 / sti(s) + p / s * ka2) * wk(1e-3) / (8 * pi) * q2 ** 2 / (p * p * ke2) * c0 ** 2
    ok(abs(g / -1.8113e-10 - 1) < 1e-3, "RFM3's equations (Old) at 0.3 a0, 10 kpc, 45 degrees: omega^2 = %.5g per s^2, EWG1 found -1.8113e-10" % g)
if __name__ == "__main__":
    e = [test() for _ in range(6)]; ok(max(max(x) for x in e) < 1e-25, "six random metrics with random slopes: lapse N, sqrt(-g) = N sqrt(h), and gravity's part is the lapse, drift and shape form plus two curls, to %s" % mp.nstr(max(max(x) for x in e), 1))
    waves(); patches(); seven()
    l, r = mp.mpf("1e-4"), mp.mpf("1e-13"); grid = [(a, q, u, v) for a in pts for q in pts for u in pts for v in pts]; S = sum(soft(E) for E in grid) / len(grid)
    with Pool(4) as pool: T = sum(pool.map(job, [(E, l, r) for E in grid], chunksize=20)) / len(grid)
    ok(abs(T / S - 1) < 1e-4, "the whole action, all ten parts of the metric and two kinds of matter moved, on a home with bent slices, l = 1e-4: even part over r^2 = %s, soft %s, off by %s" % (mp.nstr(T, 8), mp.nstr(S, 8), mp.nstr(T / S - 1, 2)))
    LG.append("\n%d of %d pass\nTermination line: LCC10; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled." % (len(LG) - bad, len(LG))); print(LG[-1])
    open(os.path.join(HERE, "lcc10_known%s.out" % ("_MUTATE" if MUT else "")), "w").write("\n".join(LG) + "\n"); sys.exit(bool(bad))
