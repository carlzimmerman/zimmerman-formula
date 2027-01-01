#!/usr/bin/env python3
"""SFW1: LBL1's law at the place with "at rest" measured against the galaxy's own stars. LBL1's frozen program lbl1.py is used as it is; the one change is the frame of the galaxy's kind: carried by the pull of its stars in place of its push,
u = j/e, Laplace e = rho_s f_s, Laplace j = rho_s f_s v_s, f_s the depth of the stars' own well (LBL1's frame has rho_k Y_k there, mass times depth of push). Summed over all 8,000 star bits at every cold bit each time labels are decided, no expansion. Labels read with shapes to l = 6.
python3 -B sfw1.py run GAL ORB DRAW OUT.json          alt, set P, 10,000 cold bits
python3 -B sfw1.py frame SNAPSHOT.npz ...             that field at the calm bits against the velocity of the stars' middle"""
import ctypes, hashlib, json, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, "..", "..", "_external_data", "sfw1"); sys.path.insert(0, os.path.join(HERE, "..", "LBL1_the_label_from_fields")); sys.dont_write_bytecode = True
import numpy as np, lbl1 as L
C = r"""
#include <math.h>
#include <stdlib.h>
/* frame carried by the stars' pull at n places; ns stars; softening a */
void frame(int ns,const double*x,const double*v,const double*m,int n,const double*X,double*u,double a){
  float*q=malloc(3*ns*sizeof(float)),*w=malloc(ns*sizeof(float));double o[3]={0,0,0};for(int c=0;c<3;c++){for(int i=0;i<ns;i++)o[c]+=x[3*i+c];o[c]/=ns;}
  for(int i=0;i<ns;i++)for(int c=0;c<3;c++)q[i+c*ns]=x[3*i+c]-o[c];
  float a2=a*a,*q0=q,*q1=q+ns,*q2=q+2*ns;
  for(int i=0;i<ns;i++){float f=0,p0=q0[i],p1=q1[i],p2=q2[i];for(int j=0;j<ns;j++){float d0=q0[j]-p0,d1=q1[j]-p1,d2=q2[j]-p2;f+=1.f/sqrtf(d0*d0+d1*d1+d2*d2+a2);}w[i]=m[i]*(f-1/a);}
  for(int k=0;k<n;k++){float p0=X[3*k]-o[0],p1=X[3*k+1]-o[1],p2=X[3*k+2]-o[2],e=0,j0=0,j1=0,j2=0;
    for(int j=0;j<ns;j++){float d0=q0[j]-p0,d1=q1[j]-p1,d2=q2[j]-p2,g=w[j]/sqrtf(d0*d0+d1*d1+d2*d2+a2);e+=g;j0+=g*(float)v[3*j];j1+=g*(float)v[3*j+1];j2+=g*(float)v[3*j+2];}
    u[3*k]=j0/e;u[3*k+1]=j1/e;u[3*k+2]=j2/e;}
  free(q);free(w);}
"""
def lib():
    so = os.path.join(DATA, "so", "frame_"+hashlib.sha256(C.encode()).hexdigest()[:12]+".dylib")
    if not os.path.exists(so):
        os.makedirs(os.path.dirname(so), exist_ok=True); t = f"{so[:-6]}.{os.getpid()}"; open(t+".c", "w").write(C)
        subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-shared", "-fPIC", "-o", t+".dylib", t+".c"], check=True); os.replace(t+".dylib", so); os.remove(t+".c")
    return ctypes.CDLL(so)
def frame(x, v, m, X):
    x, v, m, X = (np.ascontiguousarray(a, float) for a in (x, v, m, X)); u = np.zeros_like(X); p = lambda a: a.ctypes.data_as(ctypes.c_void_p)
    LIB.frame(len(x), p(x), p(v), p(m), len(X), p(X), p(u), ctypes.c_double(.3)); return u
LIB = lib(); old, loc = L.Sim.__init__, L.Sim.local
def local(s, lf=None, flow=False):
    q = loc(s, lf, flow)
    if s.rule == "orig": return q
    c = slice(s.ns, None); X, V = s.x[c], s.v[c]; t = s.x[s.ns].tobytes()+s.x[-1].tobytes()
    if getattr(s, "_t", None) != t: s._t, s._u = t, frame(s.x[:s.ns], s.v[:s.ns], s.m[:s.ns], X)
    q["u1"][:] = s._u; q["w1"] = np.linalg.norm(V-q["u1"], axis=1); q["rest1"] = 6*q["w1"] <= q["v1"]
    q["open"] = 6*np.linalg.norm(q["u1"]-q["u2"], axis=1) <= np.minimum(q["v1"], q["v2"]); return q
def new(s, *a, **k): old(s, *a, **k); s.lf = 6
L.Sim.__init__, L.Sim.local = new, local
if __name__ == "__main__":
    a = sys.argv
    if a[1:2] == ["run"]:
        r = L.run("P", a[2], a[3], 10000, int(a[4]), rule="place_t", grid=dict(lm=6, ns=256, nth=16), snap=a[5][:-5]); r["rule"] = "place_t, shapes to l = 6, the stars' frame"
        json.dump(r, open(a[5]+".tmp", "w")); os.replace(a[5]+".tmp", a[5])
    elif a[1:2] == ["frame"]:
        for f in a[2:]:
            z = np.load(f); n = 8000; x, v, m = z["x"][:n], z["v"][:n], z["m"][:n]; X = z["x"][n:].astype(float); r = np.linalg.norm(X, axis=1); d = np.linalg.norm(frame(x, v, m, X), axis=1); g = z["st"][n:] == 1; V = z["vg"][-len(X):]
            for lo, hi in ((0, 10), (10, 30), (30, 60), (60, 100), (100, 1e4)):
                k = g & (r >= lo) & (r < hi)
                if k.sum() > 5: print(f"{os.path.basename(f)} {lo:g} to {hi:g} kpc: {k.sum()} calm bits; the field moves against the stars' middle by {np.median(d[k]):.1f} km/s (largest {d[k].max():.1f}); a sixth of the round speed there {np.median(V[k])/6:.1f}")
    else: sys.exit(__doc__)
