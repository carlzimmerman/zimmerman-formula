"""WDS1, section 3 (b): LBL2's four falls with line 8, "way down": halo q holds a bit only if the pull of q itself (its stars and its calm charge) leads down from there to its stars. LBL2's program with that one change; letting go for this reason has to be paid by the two bits that touch.

    python3 -B wds1_falls.py build | known | run [WORKERS] [NAMES] | grade

Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(HERE, "..", "LBL2_two_halos_fall_together_under_the_field_label"))
import lbl2 as B

E = os.path.join(B.ROOT, "_external_data", "wds1")
B.RUNS, B.EXE = os.path.join(E, "falls"), os.path.join(E, "wds1_falls")

WAYS = r"""/* ---- WDS1: the way down. Nodes: all calm bits and the middle of the stars of q. Potential of q's stars (softened ES) and calm charge (3 kpc, a bit's own share left out). From each node to that of the 24 nearest to which the slope is steepest. DN[q][i] = 1 if the foot lies where half of q's stars are */
static int WAY=0;static unsigned char DN[3][NM];static long unled=0,wgo=0,wpoor=0;
static void ways(void){static float nx[3][NM+1],p[NM+1],s_[4][NM],dd[NM+1];static int id[NM+1],nb[NM+1][25],to[NM+1];int n=0;for(int i=0;i<N;i++)if(t[i]==1){for(int d=0;d<3;d++)nx[d][n]=x[i][d];id[n++]=i;}
  for(int q=1;q<3;q++){for(int d=0;d<3;d++)nx[d][n]=c[q][d];int M=n+1,g=0;static double rs[NM];int ns_=0;for(int i=0;i<N;i++)if(t[i]==0&&k[i]==q){for(int d=0;d<3;d++)s_[d][g]=x[i][d];s_[3][g++]=m[i];double r=0;for(int d=0;d<3;d++)r+=(x[i][d]-c[q][d])*(x[i][d]-c[q][d]);rs[ns_++]=sqrt(r);}
    int gs=g;qsort_b(rs,ns_,sizeof(double),^(const void*a,const void*b){double z=*(double*)a-*(double*)b;return z<0?-1:z>0;});double RH=rs[ns_/2];for(int a=0;a<n;a++)if(k[id[a]]==q){for(int d=0;d<3;d++)s_[d][g]=nx[d][a];s_[3][g++]=m[id[a]];}
    for(int a=0;a<M;a++){float X0=nx[0][a],Y0_=nx[1][a],Z0=nx[2][a],e=ES*ES,f=0,h=0;for(int j=0;j<gs;j++){float u_=s_[0][j]-X0,w=s_[1][j]-Y0_,z=s_[2][j]-Z0;f+=s_[3][j]/sqrtf(u_*u_+w*w+z*z+e);}for(int j=gs;j<g;j++){float u_=s_[0][j]-X0,w=s_[1][j]-Y0_,z=s_[2][j]-Z0,r=u_*u_+w*w+z*z;h+=r>0?s_[3][j]/sqrtf(r+9.f):0.f;}p[a]=-G*(f+h);}
    for(int a=0;a<M;a++){float X0=nx[0][a],Y0_=nx[1][a],Z0=nx[2][a];for(int j=0;j<M;j++){float u_=nx[0][j]-X0,w=nx[1][j]-Y0_,z=nx[2][j]-Z0;dd[j]=u_*u_+w*w+z*z;}
      float top[24];int ti[24],c_=0;for(int j=0;j<M;j++){if(j==a)continue;if(c_==24&&dd[j]>=top[23])continue;int l=c_<24?c_++:23;while(l>0&&top[l-1]>dd[j]){top[l]=top[l-1];ti[l]=ti[l-1];l--;}top[l]=dd[j];ti[l]=j;}
      float best=0;to[a]=a;for(int l=0;l<c_;l++){float s=(p[ti[l]]-p[a])/fmaxf(sqrtf(top[l]),1e-3f);if(s<best){best=s;to[a]=ti[l];}}}
    for(int go=1;go;){go=0;for(int a=0;a<M;a++){int b=to[to[a]];if(b!=to[a]){to[a]=b;go=1;}}}
    for(int a=0;a<n;a++){int b=to[a];double r=0;for(int d=0;d<3;d++)r+=(nx[d][b]-nx[d][n])*(nx[d][b]-nx[d][n]);DN[q][id[a]]=sqrt(r)<RH;if(k[id[a]]==q&&!DN[q][id[a]])unled++;}}}
/* a calm bit that its own halo does not hold for this reason is let go if the two that touch can pay for its climb; w2_ is the square of their speed against each other now */
static int pays(int i,int j,double w2_){double a=dep(k[i],i);if(a>=0){wgo++;return 1;}if(w2_+4*a<0){wpoor++;return 0;}double f=1-sqrt(1+4*a/w2_);for(int d=0;d<3;d++){double z=v[i][d]-v[j][d];v[i][d]-=.5*f*z;v[j][d]+=.5*f*z;}u[i]-=a;wgo++;return 1;}
"""


def patch(s):
    s = B.patch(s)
    s = B.rep(s, "static inline double sq3(", WAYS + "static inline double sq3(")
    s = B.rep(s, "YOK=0;if(RULE&&no[1]&&no[2])heads();", "YOK=0;if(RULE&&no[1]&&no[2]){heads();if(WAY)ways();}int ON=WAY&&RULE==1&&no[1]&&no[2];")
    # held by its own, held by the other: the way down has to lead to its stars. let go: at once if the field there is weak (LBL2), or by payment if the way leads elsewhere
    s = B.rep(s, "int oi=36*sq3(ia.u,ib.u)", "int ui=ON&&!DN[A][i],uj=ON&&!DN[B][j];if(ON){hi=hi&&!ui;hj=hj&&!uj;hi2=hi2&&DN[B][i];hj2=hj2&&DN[A][j];}int oi=36*sq3(ia.u,ib.u)")
    s = B.rep(s, "lj=!hj&&!mj&&jb.D<.5*D0;dd=1;}", "lj=!hj&&!mj&&jb.D<.5*D0;if(ui&&!mi)li=2;if(uj&&!mj)lj=2;dd=1;}")
    s = B.rep(s, "if(RULE==1){if(li)LG[nlg++]=i;if(lj)LG[nlg++]=j;}continue;}", "if(RULE==1){double z2=w2*(1-X.q)*(1-X.q);if(li==2){li=pays(i,j,z2);z2=sq3(v[i],v[j]);}if(lj==2)lj=pays(j,i,z2);if(li)LG[nlg++]=i;if(lj)LG[nlg++]=j;}continue;}")
    s = B.rep(s, "if(!ot){u[i]+=.5*E;u[j]+=.5*E;continue;}", "if(!ot){u[i]+=.5*E;u[j]+=.5*E;if(ON){if(!DN[k[i]][i]&&pays(i,j,sq3(v[i],v[j])))LG[nlg++]=i;if(!DN[k[j]][j]&&pays(j,i,sq3(v[i],v[j])))LG[nlg++]=j;}continue;}")
    s = B.rep(s, 'P_("rule",RULE)', 'P_("rule",RULE)P_("way",WAY)')
    return B.rep(s, 'printf("LABELS rule %d:', 'printf("WAY %d: bit-rounds that do not lead to their stars %ld, let go for it %ld, could not pay %ld\\n",WAY,unled,wgo,wpoor);printf("LABELS rule %d:')


def build():
    os.makedirs(B.RUNS, exist_ok=True)
    c = os.path.join(E, "wds1_falls.m")
    open(c, "w").write(patch(open(os.path.join(B.OLD, "owh10.m")).read()))
    subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-fobjc-arc", "-w", "-I", os.path.join(B.ROOT, "closure_2026_12_23", "GWP14B_blind_drag_and_breaking"), "-framework", "Metal", "-framework", "Foundation", "-o", B.EXE, c], check=True)


jobs = lambda: {n.replace("_field", "_way"): a + " way=1" for n, a in B.jobs("vote").items()}

if __name__ == "__main__":
    a = sys.argv[1:] or [""]
    if a[0] == "build":
        build()
    elif a[0] == "run":
        J = [(n, j) for n, j in jobs().items() if len(a) < 3 or n in a[2:]]
        with ThreadPoolExecutor(int(a[1]) if len(a) > 1 else 2) as ex:
            list(ex.map(B.one, J))
    elif a[0] == "grade":
        print("WDS1, LBL2's four falls with the way down. Alt. LBL2's lines: 0.10 dex at ten radii, smaller kind 0.05 or less, energy 0.05. No vote. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled")
        for n in jobs():
            r = B.read(n) if os.path.exists(os.path.join(B.RUNS, n + ".txt")) else None
            if r is None:
                print("  %-18s not in" % n)
                continue
            w = "NO READING" if r["stray"] >= .05 else "INSIDE" if r["ok"] and r["share"] <= .05 else "OUTSIDE"
            way = [l for l in open(os.path.join(B.RUNS, n + ".txt")) if l.startswith("WAY")]
            print("  %-18s %s: worst %+.3f dex at %.0f kpc; smaller kind %.3f of the calm bits (0.05 at t = %s); calm %.3f of the start; galaxies %.1f kpc apart; energy strays %.4f; %s; fast touches %d; %s" % (n, w, r["worst"], r["at"], r["share"], r["when"], r["calm"], r["apart"], r["stray"], r["labels"], r["brk"], way[-1].strip() if way else ""))
    else:
        sys.exit(__doc__)
