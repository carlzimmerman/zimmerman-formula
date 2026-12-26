"""HOD3B library: GWP14B's program (read only) with DHC2B's changes (settled charge, hold) and HOD3's floor put into its meeting (FROZEN_CRITERIA.md). Sources are read, changed in the places listed, written to _external_data/hod3b and built there.
Floor for a pair in which both are calm: w_c^2 = fcon^2 + lam y + (sm y)^2, y the mean depth of the push at the two places at the start of the step. Below it they pass and nothing changes; letter = 0: only if also slower than w_b.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, types; sys.dont_write_bytecode = True
for v_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v_, "1")
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); B = ROOT + "/closure_2026_12_23/GWP14B_blind_drag_and_breaking"; OLD = ROOT + "/_external_data/gwp14b"; D2 = ROOT + "/_external_data/dhc2b"; BIG = ROOT + "/_external_data/hod3b"; os.makedirs(BIG, exist_ok=True)
END = "HOD3B; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
s_ = open(ROOT + "/closure_2026_12_24/DHC2B_second_program/dhc2b_lib.py").read(); e_ = dict(BIG=BIG); exec(s_[s_.index("PATCH = {"):s_.index('\nBOX = """')], e_); PATCH = e_["PATCH"]   # DHC2B's own list of changes, not retyped
MORE = {
 "meet.h": [("const double*vc2;long held;", "const double*vc2;long held;double lam,sm,fcon,yh,ysum;int letter;long pass,pfast,below,cc,ccfast;"),
            ("if(w2<0)w2=0;\n      int slow=w2<x->wb*x->wb;if(slow&&!(ci&&cj))continue;",
             "if(w2<0)w2=0;\n      if(ci&&cj){int fast=w2>=x->wb*x->wb;x->cc++;x->ccfast+=fast;if(yf){double ym=.5*(yf[i]+yf[j]),F2=x->fcon*x->fcon+x->lam*ym+x->sm*x->sm*ym*ym;if(w2<F2){x->below+=fast;if(!fast||x->letter){x->pass++;x->pfast+=fast;x->ysum+=ym;continue;}}}}\n      int slow=w2<x->wb*x->wb;if(slow&&!(ci&&cj))continue;"),
            ("if(x->k<=0||h<=0)return 0;long nm=0;int nb=0,p=0;const double lw=log(1+x->wid),qa=", "if(x->k<=0||h<=0)return 0;static double*yf0=0;static int nyf=0;double*yf=0;if(x->lam>0||x->sm>0||x->fcon>0){if(nyf<n){free(yf0);yf0=malloc(n*8);nyf=n;}yf=yf0;if(x->yh>0)for(int i=0;i<n;i++)yf[i]=x->yh;else xdepth(x,n,r,m,f,C,yf);}\n  long nm=0;int nb=0,p=0;const double lw=log(1+x->wid),qa=")],
 "shell.c": [("seed,q,hold;", "seed,q,hold,lam,sm,fcon;"), ("both0,allfree;} P;", "both0,allfree,letter;} P;"), ("X.hold=p->hold;", "X.hold=p->hold;X.lam=p->lam;X.sm=p->sm;X.fcon=p->fcon;X.letter=p->letter;"),
             ("hh[7]=X.heat;}", "hh[7]=X.heat;}hh[8]=X.pass;hh[9]=X.pfast;hh[10]=X.below;hh[11]=X.pass?X.ysum/X.pass:0;hh[12]=X.cc;hh[13]=X.ccfast;")],
 "model.py": [("k wb wid seed q hold'", "k wb wid seed q hold lam sm fcon'"), ("both0 allfree'", "both0 allfree letter'"), ("rmin=10., hold=0.):", "rmin=10., hold=0., lam=0., s_v=0., fcon=0., letter=1):"),
              ("seed, q, hold, push,", "seed, q, hold, lam, s_v / 900. / VK, fcon * VK, push,"), ("cancel, rdir, both0, allfree)\n    o = call", "cancel, rdir, both0, allfree, letter)\n    o = call"), ("seed, q, 0., 1, 0, 0, 1,", "seed, q, 0., 0., 0., 0., 1, 0, 0, 1,"), ("call.led = np.zeros(8)", "call.led = np.zeros(14)")]}
BOX = """
/* known answer 2: calm and free charge in one place, one-direction speed spread s, depth yh given by hand; every trial a fresh gas and one short step. o: touches, warmth, breakings of calm on calm, of free on calm, passes, below the floor at w_b or more */
static double gs(XC*x){return sqrt(-2*log(1-xrnd(x)))*cos(2*M_PI*xrnd(x));}
void fbox(int n,double s,double fi,double wb,double lam,double sm,double fcon,double yh,int letter,double odds,int trials,double seed,double*o){static XC X;memset(&X,0,sizeof X);X.g=88172645463325252ULL*(2*(uint64_t)seed+1);for(int i=0;i<20;i++)xrnd(&X);
  X.G=1e-30;X.a0=1;X.D0=.5;X.sl=.003;X.k=1;X.wb=wb;X.wid=.05;X.r0=50;X.law=2;X.q=.15;X.lam=lam;X.sm=sm;X.fcon=fcon;X.yh=yh;X.letter=letter;double*q=malloc(8*n*8);double*R=q,*v=q+n,*L=q+2*n,*m=q+3*n,*f=q+4*n,*C=q+5*n,*y=q+6*n,*yo=q+7*n;int*bi=malloc(n*4);char*st=malloc(n);
  double lw=log(1.05),z=15,lo=X.r0*exp(lw*z),hi=X.r0*exp(lw*(z+1)),V=4*M_PI/3*(hi*hi*hi-lo*lo*lo);
  for(int t=0;t<trials;t++){for(int i=0;i<n;i++){R[i]=lo+(hi-lo)*(i+.5)/n;v[i]=s*gs(&X);L[i]=s*sqrt(-2*log(1-xrnd(&X)))*R[i];m[i]=V/n;f[i]=xrnd(&X)<fi;st[i]=2;}xmeet14(&X,n,R,v,L,m,f,st,odds,bi,C,y,yo);}
  o[0]=X.soft;o[1]=X.warm;o[2]=X.brk-X.bfree;o[3]=X.bfree;o[4]=X.pass;o[5]=X.below;free(q);free(bi);free(st);}
/* known answer 4: the depth itself */
void depth(int n,double G,double a0,double D0,double sl,const double*r,const double*m,const double*f,double*y){static XC X;memset(&X,0,sizeof X);X.G=G;X.a0=a0;X.D0=D0;X.sl=sl;double*C=malloc(n*8);xdepth(&X,n,r,m,f,C,y);free(C);}
"""
def text(name):
    s = open(os.path.join(B, name)).read()
    for a, b in PATCH[name] + MORE[name]: assert s.count(a) == 1, (name, a, s.count(a)); s = s.replace(a, b)
    return s
def put(name, s):
    p = os.path.join(BIG, name)
    if not os.path.exists(p) or open(p).read() != s: open(p + ".tmp", "w").write(s); os.replace(p + ".tmp", p)
put("meet.h", text("meet.h")); put("shell.c", text("shell.c") + BOX)
M = types.ModuleType("model"); M.__file__ = os.path.join(B, "model.py"); sys.modules["model"] = M; exec(compile(text("model.py"), M.__file__, "exec"), M.__dict__)
sys.path.insert(0, B); import grid as GD, groups as GP, score as SC
E3 = (.4, .25, .6); KD = ("XCOP", "CLASH"); VAL = dict(Y1=dict(lam=.1), Y2=dict(lam=.2), S2=dict(s_v=2.)); LABEL = dict(Y1="Y 0.1", Y2="Y 0.2", S2="S 2"); READ = dict(L="LETTER", O="SLOW ONLY")
ROW = dict(s1={}, s2=dict(seed=2), s3=dict(seed=3), h6=dict(hold=1 / 6)); BASE = dict(s1="vote", s2="seed2", s3="seed3", h6="h6")
VAR = {f"{v}{r}_{w}": dict(letter=int(r == "L"), **VAL[v], **ROW[w]) for w in ROW for r in READ for v in VAL}; GD.VARS.update(VAR); GP.V.update(VAR)
ours = lambda v: BIG if v in VAR else D2 if v == "h6" else OLD
def name(kind, foot, e, v): return os.path.join(ours(v), f'cl_{v}_{kind}_{"canonical" if v.startswith("ctrl") else foot}_{e}.npz')
def gname(v, st, f, e): return os.path.join(ours(v), f"grp_{v}_{st}_{f}_{e}.npz")
GD.name = SC.name = name; GP.fn = gname
