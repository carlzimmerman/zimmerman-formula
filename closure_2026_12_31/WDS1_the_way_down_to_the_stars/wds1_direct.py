#!/usr/bin/env python3
"""WDS1, added later (DEPARTURES.md, 8): the same law and program, but climb, frame and own pull of the galaxy's calm charge are summed bit by bit at the place of each bit, not read from shapes to l = 6 about the galaxy's middle. Depth of push and wall stay as they were.
python3 -B wds1_direct.py run SET GAL ORB DRAW OUT.json   |   test   |   grade"""
import ctypes, hashlib, json, math, os, subprocess, sys
a = sys.argv[:]; sys.argv = ["x"]; import numpy as np, wds1 as W
L = W.L; D0, EPS, A0, G = L.D0, .003, 3490.54, L.G
C = r"""
#include <math.h>
#include <stdlib.h>
/* at n places: sums over ns calm bits, the bit at the place itself left out. o: climb, frame (3), pull (3) */
void dirs(int ns,const double*x,const double*v,const double*m,const double*Y,int n,const double*X,double*o,double a,double b){
  float*q=malloc(8*(ns+1)*sizeof(float));double c[3]={0,0,0};for(int d=0;d<3;d++){for(int i=0;i<ns;i++)c[d]+=x[3*i+d];c[d]/=(ns?ns:1);}
  for(int i=0;i<ns;i++){for(int d=0;d<3;d++){q[i+d*ns]=x[3*i+d]-c[d];q[i+(4+d)*ns]=v[3*i+d];}q[i+3*ns]=m[i];q[i+7*ns]=m[i]*Y[i];}
  float a2=a*a,b2=b*b,*x0=q,*x1=q+ns,*x2=q+2*ns,*w=q+3*ns,*v0=q+4*ns,*v1=q+5*ns,*v2=q+6*ns,*y=q+7*ns;
  for(int k=0;k<n;k++){float p0=X[3*k]-c[0],p1=X[3*k+1]-c[1],p2=X[3*k+2]-c[2],P=0,e=0,J0=0,J1=0,J2=0,g0=0,g1=0,g2=0;
    for(int j=0;j<ns;j++){float d0=x0[j]-p0,d1=x1[j]-p1,d2=x2[j]-p2,r=d0*d0+d1*d1+d2*d2,h=r>0?1.f/sqrtf(r+a2):0.f,l=y[j]*h,z=r+b2,s=w[j]/(z*sqrtf(z));P+=w[j]*h;e+=l;J0+=l*v0[j];J1+=l*v1[j];J2+=l*v2[j];g0+=s*d0;g1+=s*d1;g2+=s*d2;}
    double*O=o+7*k;O[0]=P;if(e>0){O[1]=J0/e;O[2]=J1/e;O[3]=J2/e;}else O[1]=O[2]=O[3]=0;O[4]=g0;O[5]=g1;O[6]=g2;}
  free(q);}
"""
so = os.path.join(W.DATA, "wds1", "so", "dirs_"+hashlib.sha256(C.encode()).hexdigest()[:12]+".dylib")
if not os.path.exists(so):
    t = f"{so[:-6]}.{os.getpid()}"; open(t+".c", "w").write(C); subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-shared", "-fPIC", "-o", t+".dylib", t+".c"], check=True); os.replace(t+".dylib", so); os.remove(t+".c")
LIB = ctypes.CDLL(so); PT = lambda q: q.ctypes.data_as(ctypes.c_void_p)
def dirs(x, v, m, Y, X, soft=.3, gs=3.):
    x, v, m, Y, X = (np.ascontiguousarray(q, float) for q in (x, v, m, Y, X)); o = np.zeros((len(X), 7)); LIB.dirs(len(x), PT(x), PT(v), PT(m), PT(Y), len(X), PT(X), PT(o), ctypes.c_double(soft), ctypes.c_double(gs)); return o
Eh = lambda x: 2*x/((1+EPS-x)+np.sqrt((1+EPS-x)**2+4*EPS*x))
FAR = 30.        # kpc: inside this the own pull stays as read by shapes (the sums there are softened by 3 kpc)
def local(s, lf=None, flow=False):
    q = W.loc(s, lf, flow)
    if s.rule == "orig": return q
    c = slice(s.ns, None); X, V, st = s.x[c], s.v[c], s.st[c]; g = st == 1; r = np.sqrt(((X-s.cen)**2).sum(1)+L.SOFT**2)
    if g.any():
        o = dirs(X[g], V[g], s.m[c][g], np.maximum(q["Y1"][g], 0), X); q["P1"] = G*o[:, 0]; q["u1"] = o[:, 1:4].copy(); D = G*np.linalg.norm(o[:, 4:], axis=1)/A0
        q["D1"] = np.where(r > FAR, D, q["D1"]); q["g1"] = A0*Eh(q["D1"]); q["v1"] = np.sqrt(q["g1"]*r); q["w1"] = np.linalg.norm(V-q["u1"], axis=1)
        q["rest1"] = 6*q["w1"] <= q["v1"]; q["open"] = 6*np.linalg.norm(q["u1"]-q["u2"], axis=1) <= np.minimum(q["v1"], q["v2"])
    t = s.x[s.ns].tobytes()+s.x[-1].tobytes()+np.count_nonzero(g).to_bytes(4, "big")
    if getattr(s, "_t", None) != t: s._t, s._no = t, ~W.leads_down(s.x[:s.ns], s.m[:s.ns], X, s.m[c], g, 4/3*s.Re)
    q["P1"][s._no] = -1e30; q["D1"][s._no] = 0; return q
L.Sim.local = local
if a[1:2] == ["run"]:
    r = L.run(a[2], a[3], a[4], 10000, int(a[5]), rule="place_t", grid=dict(lm=6, ns=256, nth=16), snap=a[6][:-5]); r["rule"] = "place_t, climb, frame and own pull bit by bit, and the way down to the stars"
    json.dump(r, open(a[6]+".tmp", "w")); os.replace(a[6]+".tmp", a[6])
elif a[1:2] == ["test"]:
    for gal in ("3e10", "1e11"):
        s = L.Sim("P", gal, "alone", 10000, 1, rule="place_t", grid=dict(lm=6, ns=256, nth=16)); s.force(); q0 = W.loc(s); q1 = local(s); k = np.isfinite(q1["P1"]) & (q1["P1"] > 0); w = np.abs(q1["P1"][k]/q0["P1"][k]-1)
        print(gal, f"alone: climb bit by bit against shapes: middle miss {np.median(w):.4f}, 95 in 100 below {np.quantile(w, .95):.4f}; own pull beyond {FAR:.0f} kpc: middle miss {np.median(np.abs(q1['D1']/q0['D1']-1)[np.linalg.norm(s.x[s.ns:]-s.cen, axis=1) > FAR]):.4f}; at rest {q0['rest1'].mean():.3f} {q1['rest1'].mean():.3f}; no way down {1-k.mean():.4f}")
elif a[1:2] == ["grade"]:
    J = lambda f: json.load(open(os.path.join(W.DATA, f)))["out"]; X = lambda f: os.path.exists(os.path.join(W.DATA, f)); m = lambda o, i, k="all": np.mean([u[k][i] for u in o[-5:]])
    print("WDS1, climb, frame and own pull bit by bit: mass over the lone galaxy (RULES.md's, same set and draw), dex, mean of the last five outputs: 4/3 Re, 10, 30, 100, 300 kpc | without the cluster's label at 4/3 Re | end: galaxy's, cluster's, broken. Lines -0.035 to +0.045 on 4/3 Re. Alt. No vote, added later. Information only; adopts nothing; kappa = 1/2, 5.41, L* FITTED")
    for S in "PJ":
        for g, o in W.GAL:
            for d in (1, 2):
                b = f"{'lbl1' if S == 'P' else 'tor1'}/runs/{S}_{g}_alone_d{d}_orig.json"; b = b if X(b) else f"wds1/runs/{S}_{g}_alone_d{d}_orig.json"
                for n, f in (("bit by bit", f"wds1/runs/{S}_{g}_{o}_d{d}_direct.json"), ("shapes to l = 6", f"wds1/runs/{S}_{g}_{o}_d{d}_way.json")):
                    if not (X(f) and X(b) and X(f"wds1/runs/{S}_{g}_{o}_d{d}_direct.json")): continue
                    r, q = J(f), J(b); z = [math.log10(m(r, i)/m(q, i)) for i in range(5)]; e = r[-1]["share"]
                    print(f"  set {S} {g} {o:9s} draw {d} {n:16s} "+" ".join(f"{v:+.3f}" for v in z)+f" | {math.log10((m(r, 0)-m(r, 0, 'C'))/m(q, 0)):+.3f} | {e[0]:.3f} {e[1]:.3f} {e[2]:.3f} | {'inside' if -.035 <= z[0] <= .045 else 'OUTSIDE'}")
else: sys.exit(__doc__)
