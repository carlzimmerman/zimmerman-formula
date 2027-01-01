#!/usr/bin/env python3
"""TOR1, part A: this lane's own evaluation of the push energy of RULES.md section 2, its slope (the height) and the slope of that (the pull of push and wall).
F[g] = a0^2/(4 pi G) * integral over space of U(|D_0 + D_g|) - U(|D_0|) - b S(|D_g|).
No expansion about a middle, no Fourier sums, nothing of the field routines of lbl1.py or second.py. The pull D of every calm bit is summed directly at the middles of the cells of nested cubic
grids (each next one twice as wide with cells twice as wide), F is the sum over the cells, and height and pull are the exact slopes of that sum.
A bit is a soft ball with weight (1 - r^2/L^2)^2 inside L = 3 s, which has the same spread as a Gaussian of smoothing length s. Units kpc, km/s, Msun."""
import ctypes, hashlib, os, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); BOX = os.path.join(HERE, "..", "..", "_external_data", "tor1")
G, A0, D0, EPS, B = 4.30197e-6, 3490.54, 0.0740741, 0.003, 0.0752; E1 = D0/(1-D0); KF = A0**2/(4*np.pi*G)
SRC = r"""
#include <math.h>
#include <stdlib.h>
/* D at np points from n bits; SoA floats, origin near the galaxy; q(r) = (share of the ball inside r)/r^3 */
void field(long np,const float*px,const float*py,const float*pz,long n,const float*x,const float*y,const float*z,const float*m,float L,double*D){
  const float i2=1/(L*L),C=13.125f/(L*L*L),a=1.f/3,b=.4f,c=1.f/7;
  for(long p=0;p<np;p++){double s0=0,s1=0,s2=0;const float X=px[p],Y=py[p],Z=pz[p];
    for(long k=0;k<n;k+=512){long e=k+512<n?k+512:n;float t0=0,t1=0,t2=0;
      for(long i=k;i<e;i++){float dx=X-x[i],dy=Y-y[i],dz=Z-z[i],r2=dx*dx+dy*dy+dz*dz,u=r2*i2,in=C*(a-u*(b-c*u)),ri=1/sqrtf(r2+1e-12f),out=ri*ri*ri,q=m[i]*(u<1?in:out);
        t0+=q*dx;t1+=q*dy;t2+=q*dz;}
      s0+=t0;s1+=t1;s2+=t2;}
    D[3*p]=s0;D[3*p+1]=s1;D[3*p+2]=s2;}}
/* slope of F at n places: H = sum over cells of w P.(c - x) q, and the pull -grad H. Q = w P, SoA floats */
void slope(long np,const float*px,const float*py,const float*pz,const float*Qx,const float*Qy,const float*Qz,long n,const float*x,const float*y,const float*z,float L,double*H,double*A){
  const float i2=1/(L*L),C=13.125f/(L*L*L),a=1.f/3,b=.4f,c=1.f/7;
  for(long i=0;i<n;i++){double h=0,g0=0,g1=0,g2=0;const float X=x[i],Y=y[i],Z=z[i];
    for(long k=0;k<np;k+=512){long e=k+512<np?k+512:np;float th=0,t0=0,t1=0,t2=0;
      for(long p=k;p<e;p++){float dx=px[p]-X,dy=py[p]-Y,dz=pz[p]-Z,r2=dx*dx+dy*dy+dz*dz,u=r2*i2,in=C*(a-u*(b-c*u)),ri=1/sqrtf(r2+1e-12f),i3=ri*ri*ri,q=u<1?in:i3,dq=u<1?C*i2*(-.8f+4*c*u):-3*i3*ri*ri,s=Qx[p]*dx+Qy[p]*dy+Qz[p]*dz;
        th+=q*s;t0+=Qx[p]*q+s*dq*dx;t1+=Qy[p]*q+s*dq*dy;t2+=Qz[p]*q+s*dq*dz;}
      h+=th;g0+=t0;g1+=t1;g2+=t2;}
    H[i]=h;A[3*i]=g0;A[3*i+1]=g1;A[3*i+2]=g2;}}
"""
def _lib():
    fl = ["-O3", "-ffast-math", "-mcpu=native", "-fPIC", "-shared"]; os.makedirs(BOX+"/so", exist_ok=True); so = os.path.join(BOX, "so", "e_"+hashlib.sha1((SRC+str(fl)).encode()).hexdigest()[:12]+".so")
    if not os.path.exists(so): t = f"{so}.{os.getpid()}"; subprocess.run(["cc", *fl, "-x", "c", "-", "-o", t, "-lm"], input=SRC.encode(), check=True); os.rename(t, so)
    return ctypes.CDLL(so)
# the same two sums on the graphics processor (MLX), float32 with sums in steps; checked against the C above in known.py. GPU = False goes back to C
GPU = True
try: import mlx.core as mx
except Exception: GPU = False
_M = {}
def _gpu():
    if not _M:
        q = "float3 d={d}; float r2=dot(d,d),u=r2*i2,ri=rsqrt(r2+1e-12f),i3=ri*ri*ri,q=u<1.f?C*(1.f/3-u*(.4f-u/7)):i3;"
        head = "const float L=par[0],i2=1/(L*L),C=13.125f/(L*L*L); uint p=thread_position_in_grid.x,n=cnt[0];"
        _M["f"] = mx.fast.metal_kernel(name="tor1_field", input_names=["pt", "bi", "par", "cnt"], output_names=["o"], source=head+"float3 X=float3(pt[3*p],pt[3*p+1],pt[3*p+2]),s=0; for(uint k=0;k<n;k+=256){uint e=min(k+256,n);float3 t=0; for(uint i=k;i<e;i++){"+q.format(d="X-float3(bi[4*i],bi[4*i+1],bi[4*i+2])")+" t+=(bi[4*i+3]*q)*d;} s+=t;} o[3*p]=s.x;o[3*p+1]=s.y;o[3*p+2]=s.z;")
        _M["s"] = mx.fast.metal_kernel(name="tor1_slope", input_names=["pt", "ce", "par", "cnt"], output_names=["o"], source=head+"float3 X=float3(pt[3*p],pt[3*p+1],pt[3*p+2]); float4 s2=0; for(uint K=0;K<n;K+=65536){uint E=min(K+65536,n);float4 s1=0; for(uint k=K;k<E;k+=256){uint e=min(k+256,E);float4 t=0; for(uint i=k;i<e;i++){"+q.format(d="float3(ce[6*i],ce[6*i+1],ce[6*i+2])-X")+" float3 Q=float3(ce[6*i+3],ce[6*i+4],ce[6*i+5]); float dq=u<1.f?C*i2*(-.8f+4*u/7):-3*i3*ri*ri,s=dot(Q,d); t+=float4(q*s,Q*q+(s*dq)*d);} s1+=t;} s2+=s1;} o[4*p]=s2.x;o[4*p+1]=s2.y;o[4*p+2]=s2.z;o[4*p+3]=s2.w;")
    return _M
def _run(k, pts, src, width, L, out):
    n = len(src); pts = np.asarray(pts, np.float32).reshape(-1, 3); o = np.zeros((len(pts), out)); b = mx.array(np.asarray(src, np.float32).ravel()); par, cnt = mx.array(np.array([L], np.float32)), mx.array(np.array([n], np.uint32)); step = max(int(4e9//max(n, 1)), 256)
    for a in range(0, len(pts), step):
        q = pts[a:a+step]; r = _gpu()[k](inputs=[mx.array(q.ravel()), b, par, cnt], grid=(len(q), 1, 1), threadgroup=(min(len(q), 256), 1, 1), output_shapes=[(len(q)*out,)], output_dtypes=[mx.float32])[0]; mx.eval(r); o[a:a+step] = np.array(r).reshape(-1, out)
    return o
LIB = _lib(); _p = lambda a: a.ctypes.data_as(ctypes.c_void_p); _l, _f = ctypes.c_long, ctypes.c_float
def E(x):
    """D = E/(1+E) + eps E solved for E above the soft step, (D - D0)/eps on it, nil below D0; the smaller of the two"""
    x = np.asarray(x, float); q = 1+EPS-x; return np.where(x <= D0, 0., np.minimum(np.maximum(x-D0, 0)/EPS, (x-1-EPS+np.sqrt(q*q+4*EPS*x))/(2*EPS)))
def U(x):
    """integral of E from 0. On the upper branch E D less the integral of D over E"""
    x = np.asarray(x, float); e = E(x); xs = D0+EPS*E1; W = lambda e, d: e*d-(e-np.log1p(e)+.5*EPS*e*e); return np.where(x <= D0, 0., np.where(x <= xs, .5*np.maximum(x-D0, 0)**2/EPS, .5*EPS*E1**2+W(e, x)-W(E1, xs)))
def S(x): t = np.clip(2*np.asarray(x, float)/D0-1, 0, 1); return t*t*(3-2*t)
def bS1(x): t = np.clip(2*np.asarray(x, float)/D0-1, 0, 1); return 12*B*t*(1-t)/D0
# ---- the cluster's loose charge, RULES.md section 5
_RL = np.array([50, 150, 250, 400, 600, 720, 960, 1360, 2000.]); _LO = [0, .0015, .0126, .0534, .2683]; _LO = {"P": _LO+[.297, .371, .440, .611], "J": _LO+[.275, .347, .463, .605]}
_lR = np.linspace(np.log(.05), np.log(3e4), 60001); _R = np.exp(_lR); _mu = lambda x: np.log1p(x)-x/(1+x); MCL = 5e14*_mu(_R/320)/_mu(5.); _rho = 5e14/(4*np.pi*320.**3*_mu(5.))/(_R/320*(1+_R/320)**2)
def loose(set_):
    y = 4*np.pi*_R**3*_rho*6/7*np.interp(_R, _RL, _LO[set_]); m = np.concatenate([[0], np.cumsum(.5*(y[1:]+y[:-1])*np.diff(_lR))]); return G*m/(_R**2*A0)
class Grid:
    """cells of nested cubes round the galaxy's middle: half-width A cells h, then 2A cells 2h, ... up to the half-width top; cen: the middle as seen from the cluster's middle, None: no cluster"""
    def __init__(s, A, h, top, cen=None, set_="P", off=(0, 0, 0)):
        P, W = [], []; a, d = A, h
        while True:
            n = int(round(2*a/d)); u = -a+d*(np.arange(n)+.5); x = np.stack(np.meshgrid(u, u, u, indexing="ij"), -1).reshape(-1, 3); k = np.ones(len(x), bool) if a == A else (np.abs(x) > a/2).any(1); P.append(x[k]); W.append(np.full(k.sum(), d**3))
            if a >= top: break
            a *= 2; d *= 2
        s.x = np.concatenate(P)+np.array(off, float); s.w = np.concatenate(W); s.p = [np.ascontiguousarray(s.x[:, i], np.float32) for i in range(3)]; s.h = h
        if cen is None: s.L = None
        else: q = s.x+cen; R = np.linalg.norm(q, axis=1)+1e-9; s.L = (np.interp(np.log(R), _lR, loose(set_))/R)[:, None]*q; s.UL = U(np.linalg.norm(s.L, axis=1))
    def D(s, x, m, sm):
        x = np.asarray(x, np.float32).reshape(-1, 3); m = np.broadcast_to(np.float32(np.asarray(m)*G/A0), len(x)).copy(); o = np.zeros((len(s.x), 3)); q = [np.ascontiguousarray(x[:, i]) for i in range(3)]
        if len(x) and GPU: return _run("f", s.x, np.c_[x, m], 4, 3*sm, 3)
        if len(x): LIB.field(_l(len(s.x)), *map(_p, s.p), _l(len(x)), *map(_p, q), _p(m), _f(3*sm), _p(o))
        return o
    def f(s, D):
        """push and wall part of F in each cell, times its volume"""
        d = np.einsum("ij,ij->i", D, D); T = D if s.L is None else D+s.L; t = d if s.L is None else np.einsum("ij,ij->i", T, T); p, w = np.zeros(len(d)), np.zeros(len(d))
        k = np.flatnonzero(t > D0*D0); p[k] = KF*s.w[k]*U(np.sqrt(t[k])); k = np.flatnonzero(d > D0*D0/4); w[k] = -KF*s.w[k]*B*S(np.sqrt(d[k]))
        if s.L is not None and s.UL.any(): p -= KF*s.w*s.UL
        return p, w
    def F(s, D): a, b = s.f(D); return float(a.sum()), float(b.sum())
    def slope(s, D, x, sm, part=3):
        """height H = dF/dm at the places x and the pull -grad H of push (part 1), wall (part 2) or both (3) there"""
        d = np.sqrt((D**2).sum(1))+1e-30; T = D if s.L is None else D+s.L; t = np.sqrt((T**2).sum(1))+1e-30; P = np.zeros_like(D)
        if part & 1: P += (E(t)/t)[:, None]*T
        if (part & 1) and s.L is not None: l = np.sqrt((s.L**2).sum(1))+1e-30; P -= (E(l)/l)[:, None]*s.L
        if part & 2: P -= (bS1(d)/d)[:, None]*D
        k = (P != 0).any(1); Q = P[k]*(A0/(4*np.pi)*s.w[k])[:, None]; x = np.asarray(x, np.float32).reshape(-1, 3); q = [np.ascontiguousarray(x[:, i]) for i in range(3)]; H, a = np.zeros(len(x)), np.zeros((len(x), 3)); pp = [np.ascontiguousarray(c[k]) for c in s.p]; Q = [np.ascontiguousarray(Q[:, i], np.float32) for i in range(3)]
        if GPU and len(x) and k.any(): r = _run("s", x, np.c_[s.x[k], np.stack(Q, 1)], 6, 3*sm, 4); return r[:, 0], r[:, 1:]
        LIB.slope(_l(int(k.sum())), *map(_p, pp), *map(_p, Q), _l(len(x)), *map(_p, q), _f(3*sm), _p(H), _p(a)); return H, a
# ---- the lone halo on the law, in one dimension, RULES.md section 5
def law(gal, n=40001):
    """r, D(r), edge, mass of the calm charge, and F (push, wall) and the height by integrals over r"""
    Ms, Re = {"3e10": (3e10, 3.), "1e11": (1e11, 5.)}[gal]; a = Re/1.8153; r = np.geomspace(1e-3, 3e3, n); ms = Ms*np.minimum((r/(r+a))**2/(60/61)**2, 1); g = G*ms/(r*r*A0); e = np.geomspace(E1, 1e9, 400001); d = np.maximum(D0, e/(1+e))+EPS*e; de = e-d
    i = np.argmax(g < de[0]) if (g < de[0]).any() else n; D = np.interp(g, de, d); redge = np.exp(np.interp(-np.log(de[0]), -np.log(g), np.log(r))); De = d[0]; M = De*A0*redge**2/G; D = np.where(r <= redge, D, De*(redge/r)**2)
    lr = np.log(r); I = lambda y: np.sum(.5*(y[1:]+y[:-1])*np.diff(lr)); out = lambda y: (lambda c: c[-1]-c)(np.concatenate([[0], np.cumsum(.5*(y[1:]+y[:-1])*np.diff(lr))]))
    return dict(r=r, D=D, edge=redge, M=M, Re=Re, Ms=Ms, push=KF*4*np.pi*I(U(D)*r**3), wall=-KF*4*np.pi*B*I(S(D)*r**3), Y=out(A0*E(D)*r), W=out(A0*bS1(D)*r), ms=ms)
def law_smoothed(gal, s):
    """added after KA1 missed at s = 5 (DEPARTURES.md): the same one-dimensional integrals for the law smoothed with the same soft ball: pull of every shell of the smooth halo, averaged over its angles; height read through the ball as well"""
    q = law(gal); L = 3*s; n = 3000; u = (np.arange(n)+.5)/n; r = q["r"]; M = q["D"]*A0*r*r/G; k = r <= q["edge"]; sh = np.interp(u*q["M"], M[k], r[k]); dm = q["M"]/n; mu, w = np.polynomial.legendre.leggauss(96); R = np.concatenate([np.linspace(.25, q["edge"]*1.8, 900), np.geomspace(q["edge"]*1.81, 2500, 200)]); D = np.empty(len(R))
    for i, a in enumerate(R): d2 = a*a+sh[:, None]**2-2*a*sh[:, None]*mu; v = d2/L**2; ker = np.where(v < 1, 13.125/L**3*(1/3-.4*v+v*v/7), 1/np.maximum(d2, 1e-9)**1.5); D[i] = G/A0*dm*.5*((a-sh[:, None]*mu)*ker*w).sum()
    I = lambda y: np.concatenate([[0], np.cumsum(.5*(y[1:]+y[:-1])*np.diff(R))]); out = lambda y: I(y)[-1]-I(y); H = out(A0*(E(D)-bS1(D))); wall = -KF*4*np.pi*B*I(S(D)*R*R)[-1]
    x, wx = np.polynomial.legendre.leggauss(24); x = .5*(x+1)*L; wx = wx*.5*L*x*x*(1-x*x/L**2)**2; wx /= wx.sum()
    def Hs(r0): return float(sum(wx[i]*.5*(w*np.interp(np.sqrt(r0*r0+x[i]**2+2*r0*x[i]*mu), R, H)).sum() for i in range(24)))
    return dict(edge=q["edge"], wall=wall, Hs=Hs, D=D, R=R)
