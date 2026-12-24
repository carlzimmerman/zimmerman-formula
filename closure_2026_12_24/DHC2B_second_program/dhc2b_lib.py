"""DHC2B library: GWP14B's independent program (read only) with DHC2's clause put into its meeting (FROZEN_CRITERIA.md section 2). Its sources are read, changed in the few places listed in PATCH, written to _external_data/dhc2b and built there.
hold > 0: a calm shell in a meeting at w_b or faster breaks only if its speed is at least hold times the round speed of its place. hold = 0: GWP14B as it was. hold < 0 (sabotage): only a slower one breaks.
Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, types, subprocess; sys.dont_write_bytecode = True
for v_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v_, "1")
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); B = ROOT + "/closure_2026_12_23/GWP14B_blind_drag_and_breaking"; OLD = ROOT + "/_external_data/gwp14b"; BIG = ROOT + "/_external_data/dhc2b"; os.makedirs(BIG, exist_ok=True)
END = "DHC2B; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"
PATCH = {
 "meet.h": [("double q,heat,broke;", "double q,heat,broke,hold,vf2;const double*vc2;long held;"),
            ("static double xrnd(XC*x)", "static int xgo(XC*x,int i,double v,double u){if(x->hold==0)return 1;double s=v*v+u*u,l=x->hold*x->hold*(x->vc2?x->vc2[i]:x->vf2);int g=x->hold>0?s>=l:s<l;if(!g)x->held++;return g;}\nstatic double xrnd(XC*x)"),
            ("if(ci){f[i]=2;bi[nb++]=i;}if(cj&&both){f[j]=2;bi[nb++]=j;}", "if(ci&&xgo(x,i,v[i],ui)){f[i]=2;bi[nb++]=i;}if(cj&&both&&xgo(x,j,v[j],uj)){f[j]=2;bi[nb++]=j;}")],
 "shell.c": [("dtmax,k,wb,wid,seed,q;", "dtmax,k,wb,wid,seed,q,hold;"),
             ("X.both0=p->both0;", "X.both0=p->both0;X.hold=p->hold;double*vc2=malloc(n*8);X.vc2=vc2;"),
             ("xs[s]=st[i];}\n", "xs[s]=st[i];vc2[s]=p->G*pm[s]/k[s].r;}\n"),
             ("free(rt);free(got);", "free(rt);free(got);free(vc2);")],
 "gal.c": [('P("trials",trial)', 'P("trials",trial)P("hold",X.hold)'), ("X.wb=wbk*KMS;", "X.wb=wbk*KMS;X.vf2=sqrt(G*MB*A0);")],
 "model.py": [("os.path.join(HERE, '..', '..', '_external_data', 'gwp14b')", "'%s'" % BIG), ("os.path.join(HERE, 'shell.c')", "os.path.join(EXT, 'shell.c')"), ("os.path.join(HERE, 'meet.h')", "os.path.join(EXT, 'meet.h')"),
              ("k wb wid seed q'", "k wb wid seed q hold'"), ("dtmax=.02, rmin=10.):", "dtmax=.02, rmin=10., hold=0.):"), ("wb * VK, wid, seed, q, push, 1, 1, 1,", "wb * VK, wid, seed, q, hold, push, 1, 1, 1,"), ("wb * VK, wid, seed, q, 1, 0, 0, 1,", "wb * VK, wid, seed, q, 0., 1, 0, 0, 1,")]}
BOX = """
/* known answer 2: a gas in one place; every shell has passed the centre; no push. a of n shells lie still, the others move outward at w */
void box(int n,int a,double w,double wb,double hold,double vc2_,double k,double vol,double r,double h,int trials,double seed,double*o){static XC X;memset(&X,0,sizeof X);X.g=88172645463325252ULL*(2*(uint64_t)seed+1);for(int i=0;i<20;i++)xrnd(&X);
  X.G=1e-30;X.a0=1;X.D0=.5;X.sl=.003;X.k=k;X.wb=wb;X.wid=.05;X.r0=r*.5;X.law=2;X.q=.15;X.hold=hold;double*q=malloc(9*n*8);double*R=q,*v=q+n,*L=q+2*n,*m=q+3*n,*f=q+4*n,*C=q+5*n,*y=q+6*n,*yo=q+7*n,*c=q+8*n;int*bi=malloc(n*4);char*st=malloc(n);X.vc2=c;
  double lw=log(1.05),z=floor(log(r/X.r0)/lw),lo=X.r0*exp(lw*z),hi=X.r0*exp(lw*(z+1)),V=4*M_PI/3*(hi*hi*hi-lo*lo*lo);o[0]=o[1]=0;
  for(int t=0;t<trials;t++){for(int i=0;i<n;i++){R[i]=lo+(hi-lo)*(i+.5)/n;int j=(int)((i*7919L)%n);v[i]=j<a?0:w;L[i]=0;m[i]=vol*V/n;f[i]=1;st[i]=2;c[i]=vc2_;}xmeet14(&X,n,R,v,L,m,f,st,h,bi,C,y,yo);for(int i=0;i<n;i++)if(f[i]==0){int j=(int)((i*7919L)%n);o[j<a?0:1]+=1;}}
  o[0]/=(double)trials*a;o[1]/=(double)trials*(n-a);free(q);free(bi);free(st);}
"""
def text(name):
    s = open(os.path.join(B, name)).read()
    for a, b in PATCH[name]: assert s.count(a) == 1, (name, a, s.count(a)); s = s.replace(a, b)
    return s
def put(name, s):
    p = os.path.join(BIG, name)
    if not os.path.exists(p) or open(p).read() != s: open(p + ".tmp", "w").write(s); os.replace(p + ".tmp", p)
for n_ in ("meet.h", "shell.c", "gal.c"): put(n_, text(n_) + (BOX if n_ == "shell.c" else ""))
GAL = BIG + "/gal"
if not os.path.exists(GAL) or os.path.getmtime(GAL) < max(os.path.getmtime(BIG + "/gal.c"), os.path.getmtime(BIG + "/meet.h")): subprocess.check_call(["/usr/bin/clang", "-O3", "-mcpu=native", "-w", "-o", GAL + ".tmp", BIG + "/gal.c"]); os.replace(GAL + ".tmp", GAL)
M = types.ModuleType("model"); M.__file__ = os.path.join(B, "model.py"); sys.modules["model"] = M; exec(compile(text("model.py"), M.__file__, "exec"), M.__dict__)   # so that grid.py, score.py and groups.py run on the changed program
sys.path.insert(0, B); import grid as GD, groups as GP, score as SC, galrun as GN
EE = GD.EE; E3 = (.4, .25, .6); FO = ("canonical", "alt"); KD = ("XCOP", "CLASH")
VAR = dict(h6=dict(hold=1 / 6), h3=dict(hold=1 / 3), h6s2=dict(hold=1 / 6, seed=2), h6s3=dict(hold=1 / 6, seed=3), h2=dict(hold=.5), h1=dict(hold=1.)); GD.VARS.update(VAR); GP.V.update(VAR)
ours = lambda v: BIG if v in VAR else OLD
def name(kind, foot, e, v): return os.path.join(ours(v), f'cl_{v}_{kind}_{"canonical" if v.startswith("ctrl") else foot}_{e}.npz')
def gname(v, st, f, e): return os.path.join(ours(v), f"grp_{v}_{st}_{f}_{e}.npz")
GD.name = SC.name = name; GP.fn = gname
