"""SFW1, section 3: LBL2's four falls with "at rest" measured against each galaxy's own stars. LBL2's program with one change: the frame of halo q is carried by the pull of its stars (mass times depth of their own well, over distance) in place of its push.

    python3 -B sfw1_falls.py build | known | run [WORKERS] [NAMES] | grade

Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(HERE, "..", "LBL2_two_halos_fall_together_under_the_field_label"))
import lbl2 as B

E = os.path.join(B.ROOT, "_external_data", "sfw1")
B.RUNS, B.EXE = os.path.join(E, "falls"), os.path.join(E, "sfw1_falls")

STARS = r"""/* ---- SFW1: the frame of halo q carried by the pull of its own stars: u = sum w v / sum w, w = m f / distance, f the depth of the stars' own well. frame=0 is LBL2's */
static int FR=0,ST_[3];static float SB[3][7][NM];
static void starhead(void){const float e2=ES*ES;for(int q=1;q<3;q++){int n=0;for(int i=0;i<N;i++)if(t[i]==0&&k[i]==q){for(int d=0;d<3;d++){SB[q][d][n]=x[i][d];SB[q][3+d][n]=v[i][d];}SB[q][6][n]=m[i];n++;}ST_[q]=n;static float f[NM];
    for(int i=0;i<n;i++){float s=0;for(int j=0;j<n;j++)if(j!=i){float a=SB[q][0][j]-SB[q][0][i],b=SB[q][1][j]-SB[q][1][i],g=SB[q][2][j]-SB[q][2][i];s+=SB[q][6][j]/sqrtf(a*a+b*b+g*g+e2);}f[i]=s;}for(int i=0;i<n;i++)SB[q][6][i]*=f[i];}}
static void starf(const double*z,int q,double*u_){const float X0=z[0],Y0_=z[1],Z0=z[2],e2=ES*ES;const float(*s)[NM]=SB[q];float e=0,a=0,b=0,g=0;for(int j=0;j<ST_[q];j++){float ex=s[0][j]-X0,ey=s[1][j]-Y0_,ez=s[2][j]-Z0,w=s[6][j]/sqrtf(ex*ex+ey*ey+ez*ez+e2);e+=w;a+=w*s[3][j];b+=w*s[4][j];g+=w*s[5][j];}u_[0]=a/e;u_[1]=b/e;u_[2]=g/e;}
"""


def patch(s):
    s = B.patch(s)
    s = B.rep(s, "static void heads(void){if(YOK)return;", STARS + "static void heads(void){if(YOK)return;if(FR)starhead();")
    s = B.rep(s, "o->vr=sqrt(sqrt(R2)*A0*xE(o->D,D0,SL));}", "o->vr=sqrt(sqrt(R2)*A0*xE(o->D,D0,SL));if(FR)starf(z,q,o->u);}")
    return B.rep(s, 'P_("rule",RULE)', 'P_("rule",RULE)P_("frame",FR)')


def build():
    os.makedirs(B.RUNS, exist_ok=True)
    c = os.path.join(E, "sfw1_falls.m")
    open(c, "w").write(patch(open(os.path.join(B.OLD, "owh10.m")).read()))
    subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-fobjc-arc", "-w", "-I", os.path.join(B.ROOT, "closure_2026_12_23", "GWP14B_blind_drag_and_breaking"), "-framework", "Metal", "-framework", "Foundation", "-o", B.EXE, c], check=True)


jobs = lambda: {n.replace("_field", "_stars"): a + " frame=1" for n, a in B.jobs("vote").items()}

if __name__ == "__main__":
    a = sys.argv[1:] or [""]
    if a[0] == "build":
        build()
    elif a[0] == "known":   # the frames at the start of a fall against the halo's own mean velocity: last number of each FIELD line; and frame=0 is LBL2's program
        for n, j in jobs().items():
            if n.startswith("1e10"):
                for f in (" frame=1", " frame=0"):
                    o = subprocess.run([B.EXE] + (j.replace(" frame=1", f) + " test=7").split(), capture_output=True, text=True).stdout
                    L = [l.split() for l in o.split("\n") if l.startswith("FIELD")]
                    print(n, f.strip(), "bits", len(L), "frame against the halo's mean velocity, km/s, largest:", max(float(l[-1]) for l in L), "round speed there:", " ".join("%.0f" % float(l[-2]) for l in L[:12]))
    elif a[0] == "run":
        J = [(n, j) for n, j in jobs().items() if len(a) < 3 or n in a[2:]]
        with ThreadPoolExecutor(int(a[1]) if len(a) > 1 else 2) as ex:
            list(ex.map(B.one, J))
    elif a[0] == "grade":
        print("SFW1, LBL2's four falls with the stars' frame. Alt. LBL2's lines: 0.10 dex at ten radii, smaller kind 0.05 or less, energy 0.05. No vote. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled")
        for n in jobs():
            r = B.read(n) if os.path.exists(os.path.join(B.RUNS, n + ".txt")) else None
            if r is None:
                print("  %-18s not in" % n)
                continue
            w = "NO READING" if r["stray"] >= .05 else "INSIDE" if r["ok"] and r["share"] <= .05 else "OUTSIDE"
            print("  %-18s %s: worst %+.3f dex at %.0f kpc; smaller kind %.3f of the calm bits (0.05 at t = %s); calm %.3f of the start; galaxies %.1f kpc apart; energy strays %.4f; %s; fast touches %d" % (n, w, r["worst"], r["at"], r["share"], r["when"], r["calm"], r["apart"], r["stray"], r["labels"], r["brk"]))
    else:
        sys.exit(__doc__)
