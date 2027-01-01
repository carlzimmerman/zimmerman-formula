#!/usr/bin/env python3
"""WDS1: LBL1's law at the place, with one line more: the galaxy holds a bit only if the pull of the galaxy itself (its stars and its calm charge) leads from there down to its stars. LBL1's frozen program lbl1.py is used as it is.
The way down: a net of all cold bits and the middle of the stars; from each point to that of its 24 nearest neighbours to which the slope is steepest, until no neighbour lies lower. It must end within 4/3 Re of the middle of the stars. No number of it is physics.
python3 -B wds1.py run GAL ORB DRAW OUT.json [LMAX]      alt, set P, 10,000 cold bits; shapes to LMAX (6) in labels and forces
python3 -B wds1.py grade | test"""
import ctypes, hashlib, json, math, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, "..", "..", "_external_data"); sys.path.insert(0, os.path.join(HERE, "..", "LBL1_the_label_from_fields")); sys.dont_write_bytecode = True
import numpy as np, lbl1 as L
from scipy.spatial import cKDTree
C = r"""
#include <math.h>
#include <stdlib.h>
/* sum of m/sqrt(d^2+a^2) over ns sources at n places; a source that lies exactly at the place is left out if own != 0 */
void phi(int ns,const double*x,const double*m,int n,const double*X,double*g,double a,int own){
  float*q=malloc(4*(ns+1)*sizeof(float));double o[3]={0,0,0};for(int c=0;c<3;c++){for(int i=0;i<ns;i++)o[c]+=x[3*i+c];o[c]/=(ns?ns:1);}
  for(int i=0;i<ns;i++){for(int c=0;c<3;c++)q[i+c*ns]=x[3*i+c]-o[c];q[i+3*ns]=m[i];}
  float a2=a*a,*q0=q,*q1=q+ns,*q2=q+2*ns,*w=q+3*ns,e=own?0.f:-1.f;
  for(int k=0;k<n;k++){float p0=X[3*k]-o[0],p1=X[3*k+1]-o[1],p2=X[3*k+2]-o[2],s=0;
    for(int j=0;j<ns;j++){float d0=q0[j]-p0,d1=q1[j]-p1,d2=q2[j]-p2,r=d0*d0+d1*d1+d2*d2;s+=r>e?w[j]/sqrtf(r+a2):0.f;}
    g[k]=s;}
  free(q);}
"""
RE = {"3e10": 3., "1e11": 5.}; NEAR = 24
def lib():
    so = os.path.join(DATA, "wds1", "so", "phi_"+hashlib.sha256(C.encode()).hexdigest()[:12]+".dylib")
    if not os.path.exists(so):
        os.makedirs(os.path.dirname(so), exist_ok=True); t = f"{so[:-6]}.{os.getpid()}"; open(t+".c", "w").write(C)
        subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-shared", "-fPIC", "-o", t+".dylib", t+".c"], check=True); os.replace(t+".dylib", so); os.remove(t+".c")
    return ctypes.CDLL(so)
LIB = lib()
def phi(x, m, X, a, own=0):
    x, m, X = (np.ascontiguousarray(q, float) for q in (x, m, X)); g = np.empty(len(X)); p = lambda q: q.ctypes.data_as(ctypes.c_void_p)
    LIB.phi(len(x), p(x), p(m), len(X), p(X), p(g), ctypes.c_double(a), own); return -L.G*g
def leads_down(xs, ms, X, m, calm, R):
    """for every cold bit at X: does the pull of stars (xs, ms) and calm bits (calm) lead from there down to within R of the middle of the stars?"""
    cen = np.median(xs, axis=0); Q = np.vstack([X, cen]); p = phi(xs, ms, Q, .3)+phi(X[calm], m[calm], Q, 3., 1); n = len(Q)
    d, j = cKDTree(Q).query(Q, k=NEAR+1); s = (p[j]-p[:, None])/np.maximum(d, 1e-3); s[j == np.arange(n)[:, None]] = 0; nxt = j[np.arange(n), s.argmin(1)]
    while True:
        two = nxt[nxt]
        if (two == nxt).all(): break
        nxt = two
    return np.linalg.norm(Q[nxt[:-1]]-cen, axis=1) < R
LF = 6; old, loc = L.Sim.__init__, L.Sim.local
def new(s, *a, **k): old(s, *a, **k); s.lf = LF
def local(s, lf=None, flow=False):
    q = loc(s, lf, flow)
    if s.rule == "orig": return q
    c = slice(s.ns, None); t = s.x[s.ns].tobytes()+s.x[-1].tobytes()+np.count_nonzero(s.st[c] == 1).to_bytes(4, "big")
    if getattr(s, "_t", None) != t: s._t, s._no = t, ~leads_down(s.x[:s.ns], s.m[:s.ns], s.x[c], s.m[c], s.st[c] == 1, 4/3*s.Re)
    q["P1"][s._no] = -1e30; q["D1"][s._no] = 0; return q      # not held by the galaxy, and let go by rule 6 in the next touch that can pay
L.Sim.__init__, L.Sim.local = new, local
GAL = (("3e10", "round500"), ("1e11", "o1000_150"), ("1e11", "round500"), ("3e10", "o1000_150"))
def grade():
    J = lambda f: json.load(open(os.path.join(DATA, f)))["out"]; m = lambda o, i: np.mean([u["all"][i] for u in o[-5:]])
    print("WDS1: mass over the lone galaxy (RULES.md's, same draw), dex, mean of the last five outputs: 4/3 Re, 10, 30, 100, 300 kpc | end: galaxy's, cluster's, broken. Lines -0.035 to +0.045 on 4/3 Re. Alt, set P. No vote. Information only; adopts nothing; kappa = 1/2, 5.41, L* FITTED")
    for gal, orb in GAL+(("3e10", "alone"), ("1e11", "alone")):
        for d in (1, 2):
            a = f"lbl1/runs/P_{gal}_alone_d{d}_orig.json"
            if not os.path.exists(os.path.join(DATA, a)): a = f"wds1/runs/P_{gal}_alone_d{d}_orig.json"
            for n, f in (("way down, l = 6", f"wds1/runs/P_{gal}_{orb}_d{d}_way.json"), ("way down, l = 10", f"wds1/runs/P_{gal}_{orb}_d{d}_way_l10.json"), ("without it (LBL1, l = 6)", f"lbl1/runs_l6/L6_{gal}_{orb}_d{d}_place_t.json"), ("RULES.md", f"lbl1/runs/P_{gal}_{orb}_d{d}_orig.json")):
                if not (os.path.exists(os.path.join(DATA, f)) and os.path.exists(os.path.join(DATA, a))): continue
                r, b = J(f), J(a); q = [math.log10(m(r, i)/m(b, i)) for i in range(5)]; o = r[-1]; lo = min(math.log10(np.mean([u["all"][0] for u in r[i:i+5]])/np.mean([u["all"][0] for u in b[i:i+5]])) for i in range(len(r)-4))
                print(f"  {gal} {orb:9s} draw {d} {n:25s} "+" ".join(f"{z:+.3f}" for z in q)+f" | {o['share'][0]:.3f} {o['share'][1]:.3f} {o['share'][2]:.3f} | lowest mean of five {lo:+.3f} | let go in touches {o['letgo'][0]:.0f} | {'inside' if -.035 <= q[0] <= .045 else 'OUTSIDE'}")
def test():
    """known answers of the way down itself: two lumps of calm charge 200 kpc apart, stars in one of them, or in both"""
    r = np.random.default_rng(1); ball = lambda n, R, c: c+R*r.random(n)[:, None]*(lambda u: u/np.linalg.norm(u, axis=1)[:, None])(r.normal(size=(n, 3)))
    st = ball(2000, 3, [0, 0, 0]); X = np.vstack([ball(3000, 60, [0, 0, 0]), ball(5000, 60, [200, 0, 0])]); m = np.full(8000, 5e7); calm = np.ones(8000, bool); a = leads_down(st, np.full(2000, 1e7), X, m, calm, 4.)
    print(f"stars in the smaller lump: leads down to them from {a[:3000].mean():.4f} of it and from {a[3000:].mean():.4f} of the other"); st2 = st+[200, 0, 0]; b = leads_down(st2, np.full(2000, 1e7), X, m, calm, 4.); print(f"stars in the larger: {b[:3000].mean():.4f} of the smaller, {b[3000:].mean():.4f} of it")
    Y = X+[5000., -3000, 700]; print("moved as a whole: same answer for", np.mean(leads_down(st+[5000., -3000, 700], np.full(2000, 1e7), Y, m, calm, 4.) == a)); c = leads_down(st, np.full(2000, 1e3), X[:3000], m[:3000], calm[:3000], 4.); print(f"a halo round very few stars (a millionth of it): {c.mean():.4f} leads down to them")
if __name__ == "__main__":
    a = sys.argv
    if a[1:2] == ["run"]:
        LF = int(a[6]) if len(a) > 6 else 6
        r = L.run("P", a[2], a[3], 10000, int(a[4]), rule="place_t", grid=dict(lm=LF, ns=256, nth=16 if LF <= 6 else 2*LF+6), snap=a[5][:-5]); r["rule"] = f"place_t, shapes to l = {LF}, and the way down to the stars"
        json.dump(r, open(a[5]+".tmp", "w")); os.replace(a[5]+".tmp", a[5])
    elif a[1:2] == ["grade"]: grade()
    elif a[1:2] == ["test"]: test()
    else: sys.exit(__doc__)
