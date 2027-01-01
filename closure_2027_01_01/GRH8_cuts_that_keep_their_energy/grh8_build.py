"""GRH8: GRH7's program with one change, off unless close=1. Each time the cubes are cut anew, the energy that the cut moves is taken from
(or given to) the warmth of the calm bits, in proportion to each bit's warmth, so that the books close at each cut, as they already do at
each breaking. What warmth cannot pay is carried as owed. In these runs warmth pays for nothing that moves a bit, so the motion should not
change (known answer 2). grh7.m is read only; each piece is found exactly once. python3 -B grh8_build.py -> grh8.m here, program in _external_data/grh8.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); OUT = os.path.join(ROOT, "_external_data", "grh8"); os.makedirs(OUT + "/runs", exist_ok=True)
def rep(s, a, b):
    assert s.count(a) == 1, (s.count(a), a[:90]); return s.replace(a, b)
s = open(os.path.join(ROOT, "closure_2026_12_27", "GRH7_a_real_fall_at_3e11", "grh7.m")).read()
s = rep(s, "static void recut(void){own();double E=eP+eF[1]+eF[2];cut();own();E=eP+eF[1]+eF[2]-E;jump+=E;jumpa+=fabs(E);}",
        "static int CLOSE=0;static double ctaken=0,cowed=0;\n/* GRH8: with close=1 what a cut moves is paid from (or to) the calm bits' warmth, in proportion to it; what warmth cannot pay is owed */\n"
        "static void recut(void){own();double E=eP+eF[1]+eF[2];cut();own();E=eP+eF[1]+eF[2]-E;jump+=E;jumpa+=fabs(E);"
        "if(CLOSE){double o=E+cowed,w=0;for(int i=0;i<N;i++)if(t[i]==1)w+=m[i]*u[i];double f=0;if(w>0){f=o/w;if(f>1)f=1;}for(int i=0;i<N;i++)if(t[i]==1)u[i]*=1-f;ctaken+=f*w;cowed=o-f*w;}}")
s = rep(s, 'P_("heal",HEAL)', 'P_("close",CLOSE)P_("heal",HEAL)')
s = rep(s, "V_(CUTS);V_(efl);V_(jump);V_(jumpa);", "V_(CUTS);V_(efl);V_(jump);V_(jumpa);V_(ctaken);V_(cowed);")
s = rep(s, 'printf("\\nCUBES cut %d times, %d points at the end, energy moved by the cuts %+.5f of binding in all, %.5f summed without sign\\n",CUTS,np_,jump/bind,jumpa/bind);',
        'printf("\\nCUBES cut %d times, %d points at the end, energy moved by the cuts %+.5f of binding in all, %.5f summed without sign; paid from the warmth %+.5f, owed %+.5f\\n",CUTS,np_,jump/bind,jumpa/bind,ctaken/bind,cowed/bind);')
open(os.path.join(HERE, "grh8.m"), "w").write(s)
subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-fobjc-arc", "-w", "-I", os.path.join(ROOT, "closure_2026_12_23", "GWP14B_blind_drag_and_breaking"), "-framework", "Metal", "-framework", "Foundation", "-o", OUT + "/grh8", os.path.join(HERE, "grh8.m")], check=True); print("built")
