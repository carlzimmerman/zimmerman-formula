"""Saving a run and going on from the save: owh9.m and owh10.m with one more block, nothing else (DEPARTURES.md, D8).

    python3 -B saves.py build            writes and compiles the saving programs of OWH9 and OWH10
    python3 -B saves.py test             the saving program against the old one, and a killed and resumed run against one never stopped, byte for byte

At the head of a step at which the cubes are cut anew the program writes everything it carries from step to step, every SAVE_EVERY seconds. If the file named by SAVE is there at the start, the run goes on from it.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
OUT = os.path.join(ROOT, "_external_data", "owh9", "saves")
SRC = {"owh9": os.path.join(HERE, "owh9.m"), "owh10": os.path.join(ROOT, "closure_2026_12_25", "OWH10_empty_space_lies_lower_in_a_halo", "owh10.m")}
EVERY = 600

HEAD = r"""#include <unistd.h>
#include <time.h>
static FILE*DF_=0;static long long DO_=0;static FILE*SF_=0;static int SW_=0;
static void S_(void*p,size_t n){if((SW_?fwrite(p,1,n,SF_):fread(p,1,n,SF_))!=n){printf("save broken\n");fflush(stdout);_exit(9);}}
#define V_(z) S_(&z,sizeof(z))
"""
STATE = r"""  const char*sv_=getenv("SAVE"),*ky_=getenv("KEY");double ev_=getenv("SAVE_EVERY")?atof(getenv("SAVE_EVERY")):600;time_t last_=time(0);
#define ALL_ {char k_[1024]={0};strncpy(k_,ky_?ky_:"",1023);S_(k_,1024);if(strncmp(k_,ky_?ky_:"",1023)){printf("save of another run\n");fflush(stdout);_exit(9);}\
  long long oo_=0;if(SW_){fflush(stdout);fsync(1);oo_=lseek(1,0,SEEK_CUR);DO_=0;if(DF_){fflush(DF_);fsync(fileno(DF_));DO_=ftell(DF_);}}V_(oo_);V_(DO_);if(!SW_){fflush(stdout);if(lseek(1,0,SEEK_END)<oo_){printf("text shorter than the save\n");fflush(stdout);_exit(9);}ftruncate(1,oo_);lseek(1,oo_,SEEK_SET);}\
  V_(N);S_(t,4*N);S_(k,4*N);S_(x,24*N);S_(v,24*N);S_(m,8*N);S_(u,8*N);S_(as_,24*N);S_(ae,24*N);V_(X);V_(c);V_(V);V_(soft);V_(brk);V_(joins);V_(rests);V_(cross);V_(warmth);V_(no);V_(ord);V_(anc);\
  V_(CUTS);V_(efl);V_(jump);V_(jumpa);V_(eP);V_(eF);V_(stiff);V_(ncb);V_(cb);V_(pos);V_(np_);V_(nleaf);S_(px_,sizeof(px_));V_(Lmax_);S_(fN,16*(size_t)np_);S_(fW,4*(size_t)np_);S_(fR,4*(size_t)np_);S_(hk[0],8*(size_t)HS);\
  V_(MN_);V_(fells);V_(back);V_(held);V_(undone);V_(RF);V_(pairs);V_(nch);V_(paid);V_(owed);V_(lent);V_(poor);V_(fell);V_(gain);V_(owmax);\
  V_(sc);V_(E0);V_(emax);V_(rm);V_(sp);V_(cnt);V_(tt);V_(nb);V_(P0);V_(step);V_(bind);V_(wo);V_(mnr);V_(far);V_(farm);V_(nstep);V_(owedt);}
  if(sv_&&(SF_=fopen(sv_,"rb"))){SW_=0;ALL_ fclose(SF_);if(DO_){DF_=fopen(getenv("SNAP"),"r+b");if(DF_)fseek(DF_,0,SEEK_END);if(!DF_||ftell(DF_)<DO_){printf("places shorter than the save\n");fflush(stdout);_exit(9);}fflush(DF_);ftruncate(fileno(DF_),DO_);fseek(DF_,DO_,SEEK_SET);}fprintf(stderr,"goes on from t %.4f\n",tt);}
"""
SAVE = r"""if(step&&step%RC==0){if(sv_&&difftime(time(0),last_)>=ev_){last_=time(0);char n_[2048];snprintf(n_,2048,"%s.new",sv_);SF_=fopen(n_,"wb");if(SF_){SW_=1;ALL_ fflush(SF_);fsync(fileno(SF_));fclose(SF_);rename(n_,sv_);}}recut();fastf();}"""


def patch(s):
    def rep(s, a, b):
        assert s.count(a) == 1, (s.count(a), a)
        return s.replace(a, b)
    s = rep(s, "#include <math.h>\n", "#include <math.h>\n" + HEAD)
    s = rep(s, "  while(tt<tend){if(step&&step%RC==0){recut();fastf();}", STATE + "  while(tt<tend){" + SAVE)
    return rep(s, 'if(!df)df=fopen(getenv("SNAP"),"wb");', 'if(!df){df=DF_?DF_:fopen(getenv("SNAP"),"wb");DF_=df;}')


def exe(n):
    return os.path.join(OUT, n + "_saving")


def build():
    os.makedirs(OUT, exist_ok=True)
    for n, p in SRC.items():
        open(exe(n) + ".m", "w").write(patch(open(p).read()))
        subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-fobjc-arc", "-w", "-I", os.path.join(ROOT, "closure_2026_12_23", "GWP14B_blind_drag_and_breaking"), "-framework", "Metal", "-framework", "Foundation", "-o", exe(n), exe(n) + ".m"], check=True)


def env(p, a, every=EVERY):
    return {**os.environ, "SNAP": p + ".snap", "SAVE": p + ".save", "KEY": " ".join(a.split()), "SAVE_EVERY": str(every)}


def run(n, a, p):
    """run arguments a of program n into p.txt and p.snap; go on from p.save if it is there"""
    go = os.path.exists(p + ".save") and os.path.exists(p + ".txt")
    if not go and os.path.exists(p + ".save"):
        os.remove(p + ".save")
    with open(p + ".txt", "r+" if go else "w") as f:
        r = subprocess.run([exe(n)] + a.split(), stdout=f, stderr=subprocess.DEVNULL, env=env(p, a))
    if "\nRUN" in open(p + ".txt").read():
        if os.path.exists(p + ".save"):
            os.remove(p + ".save")
    else:
        print(time.strftime("%H:%M"), p.split("/")[-1], "STOPPED without an end, code", r.returncode, flush=True)
