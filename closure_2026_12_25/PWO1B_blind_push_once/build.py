"""PWO1B build: GWP14B's galaxy program with the state written out at given times; free.c. Information only; adopts nothing."""
import os, subprocess
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(H, '..', '..'); S = os.path.join(R, 'closure_2026_12_23', 'GWP14B_blind_drag_and_breaking'); E = os.path.join(R, '_external_data', 'pwo1b')
def rep(s, a, b): assert s.count(a) == 1, (s.count(a), a); return s.replace(a, b)
if __name__ == '__main__':
    s = open(S + '/gal.c').read()
    s = rep(s, 'int main(int c,char**av){', '''static int nd=0,kd=0;static double dt_[32];static char*dfile=0;
static void dump(double t,double RL){char fn[600];snprintf(fn,600,"%s_%g.bin",dfile,t);FILE*g=fopen(fn,"wb");double h[8]={t,N,MB,AH,A0,RL,X.warm,X.heat};fwrite(h,8,8,g);for(int i=0;i<N;i++){double z[6]={s[i].r,s[i].v,s[i].m,s[i].L,s[i].f,s[i].st};fwrite(z,8,6,g);}fclose(g);}
int main(int c,char**av){''')
    s = rep(s, 'if(!hit){printf("unknown', 'if(!strncmp(k,"dump=",5)){hit=1;dfile=e+1;}if(!strncmp(k,"at=",3)){hit=1;char*p=e+1;while(*p){dt_[nd++]=strtod(p,&p);if(*p==44)p++;}}if(!hit){printf("unknown')
    s = rep(s, 'if(t+dt>tend)dt=tend-t+1e-9;', 'if(t+dt>tend)dt=tend-t+1e-9;int hit=0;if(kd<nd&&t+dt>=dt_[kd]-1e-12){dt=dt_[kd]-t;hit=1;}')
    s = rep(s, 'meetall(dt);accel(an,wn);t+=dt;st++;', 'meetall(dt);accel(an,wn);t+=dt;st++;if(hit)dump(dt_[kd++],RL);')
    s = rep(s, 'energy(o);double fs=0;', 'if(dfile)dump(t,0);energy(o);double fs=0;')
    open(E + '/gal_dump.c', 'w').write(s)
    c = ['/usr/bin/clang', '-O3', '-mcpu=native', '-w']
    subprocess.check_call(c + ['-I', S, '-o', E + '/gal', E + '/gal_dump.c']); subprocess.check_call(c + ['-ffast-math', '-o', E + '/free', H + '/free.c'])
