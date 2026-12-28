"""GRH7: OWH10's three-dimensional program with the two lines of meetings it does not have: a slow touch heals broken charge (GRH6's T3), and w_b is given. Broken charge breaks nothing there already.
owh10.m is read only; each piece is found exactly once; the saving patch of OWH9 is put on as there. python3 -B grh7_build.py -> grh7.m here, program in _external_data/grh7.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); OUT = os.path.join(ROOT, "_external_data", "grh7"); os.makedirs(OUT + "/runs", exist_ok=True)
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_24", "OWH9_a_push_that_sees_every_lump")); import saves
def rep(s, a, b):
    assert s.count(a) == 1, (s.count(a), a[:90]); return s.replace(a, b)
s = open(os.path.join(ROOT, "closure_2026_12_25", "OWH10_empty_space_lies_lower_in_a_halo", "owh10.m")).read()
s = rep(s, "static void mk(TR*r,int cls,int leaf){", "static int HEAL=0;static double WHS=.5,BRO=0;static long healed=0,notpaid=0;static void mk(TR*r,int cls,int leaf){")
s = rep(s, "if(cls==3?t[i]==1:q==cls)", "if(cls==3?t[i]==1||(HEAL&&t[i]==2):q==cls)")
# a broken and a calm bit, slower than w_b/2: it settles in its partner's halo. What the whole energy rises by is paid from the motion left after the drag, or nothing happens
s = rep(s, "if(t[i]!=1||t[j]!=1)continue;double w2=0,dv[3];for(int q=0;q<3;q++){dv[q]=v[i][q]-v[j][q];w2+=dv[q]*dv[q];}pairs++;", """if(!HEAL&&(t[i]!=1||t[j]!=1))continue;if(t[i]!=1&&t[j]!=1)continue;double w2=0,dv[3];for(int q=0;q<3;q++){dv[q]=v[i][q]-v[j][q];w2+=dv[q]*dv[q];}pairs++;
      if(t[i]!=1||t[j]!=1){if(w2>=WHS*WHS*X.wb*X.wb)continue;int S=t[i]==1?j:i,P=S==i?j:i;double A=.25*w2;sums();double b_=eF[1]+eF[2];t[S]=1;k[S]=k[P];lists();own();double dF=eF[1]+eF[2]-b_,Y=dF/m[S],L=(1-X.q)*(1-X.q)*A-(Y>0?Y:0);
        if(L<0){t[S]=2;lists();own();notpaid++;continue;}double f=A>0?1-sqrt(L/A):0;for(int q=0;q<3;q++){v[i][q]-=.5*f*dv[q];v[j][q]+=.5*f*dv[q];}double g=A-L-Y;u[i]+=.5*g;u[j]+=.5*g;warmth+=m[i]*g;soft++;healed++;ch=1;RF+=dF;paid+=dF;if(SIZE)masses();continue;}""")
s = rep(s, 'P_("bag",BG)', 'P_("heal",HEAL)P_("whs",WHS)P_("bro",BRO)P_("bag",BG)')
s = rep(s, 'printf("%s%.4f",g?",":"",-wo[g]/cnt);', 'printf("%s%.4f",g?",":"",-wo[g]/cnt);if(HEAL){double a=0,b=0;for(int i=0;i<N;i++){double r2=0;for(int d=0;d<3;d++)r2+=(x[i][d]-sc[d])*(x[i][d]-sc[d]);if(t[i]&&r2<RL*RL){a+=m[i];b+=(t[i]==2)*m[i];}}printf(" healed=%ld notpaid=%ld broken=%.5f",healed,notpaid,b/a);}')
# known answer: a share BRO of the calm bits starts broken
s = rep(s, "  if(JOINT)for(int i=0;i<N;i++)if(t[i]==1)k[i]=1;", "  if(BRO>0)for(int i=0;i<N;i++)if(t[i]==1&&U01()<BRO)t[i]=2;\n  if(JOINT)for(int i=0;i<N;i++)if(t[i]==1)k[i]=1;")
s = saves.patch(s); open(os.path.join(HERE, "grh7.m"), "w").write(s)
subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-fobjc-arc", "-w", "-I", os.path.join(ROOT, "closure_2026_12_23", "GWP14B_blind_drag_and_breaking"), "-framework", "Metal", "-framework", "Foundation", "-o", OUT + "/grh7", os.path.join(HERE, "grh7.m")], check=True); print("built")
