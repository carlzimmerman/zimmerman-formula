#!/usr/bin/env python3
"""WDS1, added later (DEPARTURES.md, 9): the same law and program as wds1.py and wds1_J.py, with the way down looked at more closely. The net of 24 neighbours can end at a place where no neighbour lies lower though the pull still leads on. So every foot that is not in the stars is followed on, step by step along the pull itself (steps of at most 5 kpc, halved where no step leads lower, until 0.02 kpc).
And with the cluster's climb put right (lbl1_fix.py, number 11): from its settled charge alone, as the law has it.
python3 -B wds1_feet.py run SET GAL ORB DRAW OUT.json   |   test FILE.npz ...   |   grade"""
import ctypes, hashlib, json, math, os, subprocess, sys
a = sys.argv[:]; sys.argv = ["x"]; import numpy as np, wds1 as W, lbl1_fix
from scipy.spatial import cKDTree
L = W.L
C = r"""
#include <math.h>
#include <stdlib.h>
static int ns,nc;static float*q;static const double a2=.09,b2=9;
static double pot(const double*z,const double*own,double mo,double*g){double P=0,S[3]={0,0,0};float a=z[0],b=z[1],c=z[2];int n=ns+nc;const float*X=q,*Y=q+n,*Z=q+2*n,*M=q+3*n;
  for(int k=0;k<2;k++){int lo=k?ns:0,hi=k?n:ns;float e=k?b2:a2,p=0,sx=0,sy=0,sz=0;for(int j=lo;j<hi;j++){float u=X[j]-a,v=Y[j]-b,w=Z[j]-c,r=1.f/sqrtf(u*u+v*v+w*w+e),t=M[j]*r,t3=t*r*r;p+=t;sx+=t3*u;sy+=t3*v;sz+=t3*w;}P-=p;S[0]+=sx;S[1]+=sy;S[2]+=sz;}
  if(own){double d[3],r=b2;for(int k=0;k<3;k++){d[k]=own[k]-z[k];r+=d[k]*d[k];}r=1/sqrt(r);P+=mo*r;for(int k=0;k<3;k++)S[k]-=mo*r*r*r*d[k];}   /* a calm bit's own share left out */
  for(int k=0;k<3;k++)g[k]=S[k];return P;}
void descend(int ns_,int nc_,const double*xs,const double*ms,const double*xc,const double*mc,int n,const double*X,const int*calm,double R,int*ok,double*foot){
  ns=ns_;nc=nc_;int N=ns+nc;q=malloc(16*(size_t)N);for(int i=0;i<N;i++){for(int c=0;c<3;c++)q[i+(size_t)c*N]=i<ns?xs[3*i+c]:xc[3*(i-ns)+c];q[i+3*(size_t)N]=i<ns?ms[i]:mc[i-ns];}
  for(int i=0;i<n;i++){double z[3],own[3],g[3],P,l=2.5;for(int c=0;c<3;c++)z[c]=own[c]=X[3*i+c];const double*w=calm[i]?own:0;P=pot(z,w,mc[0],g);ok[i]=0;
    for(int k=0;k<6000;k++){if(z[0]*z[0]+z[1]*z[1]+z[2]*z[2]<R*R){ok[i]=1;break;}double s=sqrt(g[0]*g[0]+g[1]*g[1]+g[2]*g[2]);if(!(s>0)||l<.02)break;double y[3],h[3];for(int c=0;c<3;c++)y[c]=z[c]+l*g[c]/s;double Q=pot(y,w,mc[0],h);if(Q<P){P=Q;for(int c=0;c<3;c++){z[c]=y[c];g[c]=h[c];}l=fmin(1.3*l,5);}else l*=.5;}
    for(int c=0;c<3;c++)foot[3*i+c]=z[c];}
  free(q);}
"""
so = os.path.join(W.DATA, "wds1", "so", "desc_"+hashlib.sha256(C.encode()).hexdigest()[:12]+".dylib")
if not os.path.exists(so):
    t = f"{so[:-6]}.{os.getpid()}"; open(t+".c", "w").write(C); subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-shared", "-fPIC", "-o", t+".dylib", t+".c"], check=True); os.replace(t+".dylib", so); os.remove(t+".c")
LIB = ctypes.CDLL(so); PT = lambda q: q.ctypes.data_as(ctypes.c_void_p)
def descend(xs, ms, X, m, calm, R, who):
    cen = np.median(xs, axis=0); c = lambda q, t=float: np.ascontiguousarray(q, t); xs, ms, xc, mc, Y, k = c(xs-cen), c(ms*L.G), c(X[calm]-cen), c(m[calm]*L.G), c(X[who]-cen), c(calm[who], np.int32); ok = np.zeros(len(Y), np.int32); foot = np.zeros((len(Y), 3))
    LIB.descend(len(xs), len(xc), PT(xs), PT(ms), PT(xc), PT(mc), len(Y), PT(Y), PT(k), ctypes.c_double(R), PT(ok), PT(foot)); return ok > 0, foot
COUNT = np.zeros(3, int)      # calls, feet outside the stars, of these led on to the stars
def leads_down(xs, ms, X, m, calm, R):
    cen = np.median(xs, axis=0); Q = np.vstack([X, cen]); p = W.phi(xs, ms, Q, .3)+W.phi(X[calm], m[calm], Q, 3., 1); n = len(Q)
    d, j = cKDTree(Q).query(Q, k=W.NEAR+1); s = (p[j]-p[:, None])/np.maximum(d, 1e-3); s[j == np.arange(n)[:, None]] = 0; nxt = j[np.arange(n), s.argmin(1)]
    while True:
        two = nxt[nxt]
        if (two == nxt).all(): break
        nxt = two
    ok = np.linalg.norm(Q-cen, axis=1) < R; f = np.unique(nxt[:-1]); f = f[~ok[f]]; COUNT[:2] += 1, len(f)
    if len(f): g, _ = descend(xs, ms, X, m, calm, R, f); ok[f] = g; COUNT[2] += g.sum()
    return ok[nxt[:-1]]
NET = W.leads_down; W.leads_down = leads_down
if a[1:2] == ["run"]:
    r = L.run(a[2], a[3], a[4], 10000, int(a[5]), rule="place_t", grid=dict(lm=6, ns=256, nth=16), snap=a[6][:-5]); r["rule"] = "place_t, shapes to l = 6, and the way down to the stars, every foot followed by steps, the cluster's climb from its settled charge alone"; r["feet"] = COUNT.tolist()
    json.dump(r, open(a[6]+".tmp", "w")); os.replace(a[6]+".tmp", a[6])
elif a[1:2] == ["test"]:
    rng = np.random.default_rng(1); print("stored states: share of the galaxy's calm bits without a way down, by the net alone, by the net with its feet followed on, and by steps from 1,200 bits themselves; how often net alone and net with feet agree with the steps")
    for f in a[2:]:
        z = np.load(f); n = len(z["x"])-len(z["l_H1"]); x, m, calm = np.float64(z["x"]), np.float64(z["m"]), z["st"][n:] == 1; R = 4/3*W.RE["1e11" if "1e11" in f else "3e10"]; A = (x[:n], m[:n], x[n:], m[n:], calm, R); q, u = NET(*A), leads_down(*A); g = np.flatnonzero(calm); w = rng.permutation(g)[:1200]; k, _ = descend(*A, w)
        print(f"  {os.path.basename(f)[:-4]:36s} {1-q[g].mean():.3f} {1-u[g].mean():.3f} {1-k.mean():.3f} | {(q[w] == k).mean():.3f} {(u[w] == k).mean():.3f}", flush=True)
elif a[1:2] == ["grade"]:
    J = lambda f: json.load(open(os.path.join(W.DATA, f))); X = lambda f: os.path.exists(os.path.join(W.DATA, f)); m = lambda o, i, k="all": np.mean([u[k][i] for u in o[-5:]])
    print("WDS1, every foot followed by steps and the cluster's climb put right: mass over the lone galaxy (RULES.md's, same set and draw), dex, mean of the last five outputs: 4/3 Re, 10, 30, 100, 300 kpc | without the cluster's label at 4/3 Re | end: galaxy's, cluster's, broken. Lines -0.035 to +0.045 on 4/3 Re. Alt. No vote, added later. Information only; adopts nothing; kappa = 1/2, 5.41, L* FITTED")
    for S in "PJ":
        for g, o in W.GAL+(("3e10", "alone"), ("1e11", "alone")):
            for d in (1, 2):
                b = f"{'lbl1' if S == 'P' else 'tor1'}/runs/{S}_{g}_alone_d{d}_orig.json"; b = b if X(b) else f"wds1/runs/{S}_{g}_alone_d{d}_orig.json"
                for n, f in (("put right", f"wds1/runs/{S}_{g}_{o}_d{d}_feet.json"), ("as it was", f"wds1/runs/{S}_{g}_{o}_d{d}_way.json"), ("as it was, by bit", f"wds1/runs/{S}_{g}_{o}_d{d}_direct.json"), ("LBL3, blind", f"lbl3/runs/way_{g}_{o}_N10000_d{d}.json")):
                    if not (X(f) and X(b) and X(f"wds1/runs/{S}_{g}_{o}_d{d}_feet.json")) or n[:4] == "LBL3" and S == "J": continue
                    r = J(f)["out"]; q = J(b)["out"] if n[:4] != "LBL3" else J(f"lbl3/runs/way_{g}_alone_N10000_d{d}.json")["out"]; z = [math.log10(m(r, i)/m(q, i)) for i in range(5)]; e = r[-1]["share"]
                    print(f"  set {S} {g} {o:9s} draw {d} {n:16s} "+" ".join(f"{v:+.3f}" for v in z)+f" | {math.log10((m(r, 0)-m(r, 0, 'C'))/m(q, 0)):+.3f} | {e[0]:.3f} {e[1]:.3f} {e[2]:.3f} | {'inside' if -.035 <= z[0] <= .045 else 'OUTSIDE'}")
else: sys.exit(__doc__)
