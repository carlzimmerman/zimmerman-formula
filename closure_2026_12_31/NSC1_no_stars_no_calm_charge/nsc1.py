#!/usr/bin/env python3
"""NSC1: LBL1's law at the place, with one line more: the galaxy holds a bit only where its own stars pull with y0 a0 or more, y0 = E1 - D(E1) = 0.005686, the edge of a halo of the law. LBL1's frozen program lbl1.py is used as it is.
python3 -B nsc1.py run GAL ORB DRAW OUT.json [LMAX]      alt, set P, 10,000 cold bits; shapes to LMAX (6) in labels and forces
python3 -B nsc1.py grade"""
import ctypes, hashlib, json, math, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, "..", "..", "_external_data"); sys.path.insert(0, os.path.join(HERE, "..", "LBL1_the_label_from_fields")); sys.dont_write_bytecode = True
import numpy as np, lbl1 as L
C = r"""
#include <math.h>
#include <stdlib.h>
/* size of the pull of ns stars at n places, over G; softening a */
void pull(int ns,const double*x,const double*m,int n,const double*X,double*g,double a){
  float*q=malloc(4*ns*sizeof(float));double o[3]={0,0,0};for(int c=0;c<3;c++){for(int i=0;i<ns;i++)o[c]+=x[3*i+c];o[c]/=ns;}
  for(int i=0;i<ns;i++){for(int c=0;c<3;c++)q[i+c*ns]=x[3*i+c]-o[c];q[i+3*ns]=m[i];}
  float a2=a*a,*q0=q,*q1=q+ns,*q2=q+2*ns,*w=q+3*ns;
  for(int k=0;k<n;k++){float p0=X[3*k]-o[0],p1=X[3*k+1]-o[1],p2=X[3*k+2]-o[2],s0=0,s1=0,s2=0;
    for(int j=0;j<ns;j++){float d0=q0[j]-p0,d1=q1[j]-p1,d2=q2[j]-p2,r=1.f/sqrtf(d0*d0+d1*d1+d2*d2+a2),f=w[j]*r*r*r;s0+=f*d0;s1+=f*d1;s2+=f*d2;}
    g[k]=sqrt((double)s0*s0+(double)s1*s1+(double)s2*s2);}
  free(q);}
"""
E1 = L.D0/(1-L.D0); Y0 = E1-(E1/(1+E1)+L.EPS*E1)
def lib():
    so = os.path.join(DATA, "nsc1", "so", "pull_"+hashlib.sha256(C.encode()).hexdigest()[:12]+".dylib")
    if not os.path.exists(so):
        os.makedirs(os.path.dirname(so), exist_ok=True); t = f"{so[:-6]}.{os.getpid()}"; open(t+".c", "w").write(C)
        subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-shared", "-fPIC", "-o", t+".dylib", t+".c"], check=True); os.replace(t+".dylib", so); os.remove(t+".c")
    return ctypes.CDLL(so)
LIB = lib()
def stars_pull(x, m, X):
    x, m, X = (np.ascontiguousarray(a, float) for a in (x, m, X)); g = np.empty(len(X)); p = lambda a: a.ctypes.data_as(ctypes.c_void_p)
    LIB.pull(len(x), p(x), p(m), len(X), p(X), p(g), ctypes.c_double(.3)); return L.G*g/L.A0
LF = 6; old, loc = L.Sim.__init__, L.Sim.local
def new(s, *a, **k): old(s, *a, **k); s.lf = LF
def local(s, lf=None, flow=False):
    q = loc(s, lf, flow)
    if s.rule == "orig": return q
    t = s.x[s.ns].tobytes()+s.x[-1].tobytes()
    if getattr(s, "_t", None) != t: s._t, s._far = t, stars_pull(s.x[:s.ns], s.m[:s.ns], s.x[s.ns:]) < Y0
    q["P1"][s._far] = -1e30; q["D1"][s._far] = 0; return q      # not held by the galaxy, and let go by rule 6 in the next touch that can pay
L.Sim.__init__, L.Sim.local = new, local
GAL = (("3e10", "round500"), ("1e11", "o1000_150"), ("1e11", "round500"), ("3e10", "o1000_150"))
def grade():
    m = lambda f, i: np.mean([o["all"][i] for o in json.load(open(os.path.join(DATA, f)))["out"][-5:]]); ok = []
    print("NSC1: mass over the lone galaxy (RULES.md's, same draw), dex, mean of the last five outputs: 4/3 Re, 10, 30, 100, 300 kpc | end: galaxy's, cluster's, broken. Lines -0.035 to +0.045 on 4/3 Re. Alt, set P. No vote. Information only; adopts nothing; kappa = 1/2, 5.41, L* FITTED")
    for gal, orb in GAL+(("3e10", "alone"), ("1e11", "alone")):
        for d in (1, 2):
            a = f"lbl1/runs/P_{gal}_alone_d{d}_orig.json"
            if not os.path.exists(os.path.join(DATA, a)): a = f"nsc1/runs/P_{gal}_alone_d{d}_orig.json"
            for n, f in (("line 8, l = 6", f"nsc1/runs/P_{gal}_{orb}_d{d}_reach.json"), ("line 8, l = 10", f"nsc1/runs/P_{gal}_{orb}_d{d}_reach_l10.json"), ("without it (LBL1, l = 6)", f"lbl1/runs_l6/L6_{gal}_{orb}_d{d}_place_t.json"), ("RULES.md", f"lbl1/runs/P_{gal}_{orb}_d{d}_orig.json")):
                if not (os.path.exists(os.path.join(DATA, f)) and os.path.exists(os.path.join(DATA, a))): continue
                q = [math.log10(m(f, i)/m(a, i)) for i in range(5)]; o = json.load(open(os.path.join(DATA, f)))["out"][-1]
                lo = min(math.log10(np.mean([u["all"][0] for u in json.load(open(os.path.join(DATA, f)))["out"][i:i+5]])/np.mean([u["all"][0] for u in json.load(open(os.path.join(DATA, a)))["out"][i:i+5]])) for i in range(47))
                print(f"  {gal} {orb:9s} draw {d} {n:25s} "+" ".join(f"{z:+.3f}" for z in q)+f" | {o['share'][0]:.3f} {o['share'][1]:.3f} {o['share'][2]:.3f} | lowest mean of five {lo:+.3f} | let go in touches {o['letgo'][0]:.0f} | {'inside' if -.035 <= q[0] <= .045 else 'OUTSIDE'}")
if __name__ == "__main__":
    a = sys.argv
    if a[1:2] == ["run"]:
        LF = int(a[6]) if len(a) > 6 else 6
        r = L.run("P", a[2], a[3], 10000, int(a[4]), rule="place_t", grid=dict(lm=LF, ns=256, nth=16 if LF <= 6 else 2*LF+6), snap=a[5][:-5]); r["rule"] = f"place_t, shapes to l = {LF}, and the stars' reach"
        json.dump(r, open(a[5]+".tmp", "w")); os.replace(a[5]+".tmp", a[5])
    elif a[1:2] == ["grade"]: grade()
    else: sys.exit(__doc__)
