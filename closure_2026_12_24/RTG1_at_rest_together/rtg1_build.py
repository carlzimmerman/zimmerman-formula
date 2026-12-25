"""RTG1: CLB1's program (itself HOP4's hop4a.c, read only) with one more rule. join=1: a calm bit that is at rest in BOTH halos goes over to the one that holds the greater part of the calm charge there,
if the warmth of the calm charge lying there (its own and the greater part's in the leaf) pays. join=0: CLB1's program. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__)); E = os.path.normpath(H + '/../../_external_data/rtg1'); sys.path.insert(0, H + '/../CLB1_two_repairs_together')
import clb1_build
from clb1_build import halo, HAL
OLD = 'if(w>=0&&u[p]>=w){k[p]=g;fl[p]=1;jl[nj]=p;jo_[nj]=-1;jpay[nj++]=w;joins++;rested++;paid+=mc*w;warm-=mc*w;u[p]-=w;}'
NEW = OLD + r'''
      else if(JOIN&&w>=0&&(READ==2?SPO(p,g):SPD(p,g))<REST2){double have=fmax(u[p],0);int best=-1;for(int s2=lo;s2<hi;s2++){int t=kp[s2].p;if(f[t]&&!fl[t]&&k[t]==g&&u[t]>0){have+=u[t];if(best<0||u[t]>u[best])best=t;}}
        if(best>=0&&have>=w){double share=w/have;for(int s2=lo;s2<hi;s2++){int t=kp[s2].p;if(f[t]&&!fl[t]&&k[t]==g&&u[t]>0)u[t]-=share*u[t];}if(u[p]>0)u[p]-=share*u[p];k[p]=g;fl[p]=1;jl[nj]=p;jo_[nj]=best;jpay[nj++]=w;joins++;together++;paid+=mc*w;warm-=mc*w;}}'''
BOX = r'''  if(test==11){ /* known answer 2: 10 bits of the greater halo with warmth 1 each, 4 of the lesser with none, price 3; the lesser halo moves at boxv km/s and its bits rest in it */
    Zk[1]=Zk[2]=0;Vk[1]=0;Vk[2]=boxv*KMS;dtm=1e-12;nj=0;double a=0,b=0;long go=0;for(int s=0;s<14;s++){kp[s].p=s;f[s]=1;fl[s]=0;k[s]=s<10?1:2;u[s]=s<10?1:0;dep1[s]=3;dep2[s]=0;vR[s]=vp[s]=0;vz[s]=k[s]==2?Vk[2]:0;a+=u[s];}
    leaf(0,14,0,1,0,1);for(int s=0;s<14;s++){b+=u[s];if(s>=10&&k[s]==1)go++;}printf("BOX2 at %.0f km/s against a line of %.1f: %ld of 4 go over; warmth %.12f to %.12f, price paid %.12f\n",boxv,sqrt(REST2)/KMS,go,a,b,paid/mc);return 0;}
'''
PATCH = [('static double BR2=0,', 'static int JOIN=0,LEAF=14;static long together=0;static double BR2=0,'), (OLD, NEW), ('P("brest",brest)', 'P("brest",brest)P("join",JOIN)P("leaf",LEAF)P("boxv",boxv)'), ('double brest=0,', 'double boxv=0,brest=0,'), ('  if(test==9||test==10){', BOX + '  if(test==9||test==10){'),
 ('if(m<=14){leaf(', 'if(m<=LEAF){leaf('), ('  while(T-->0){int a=lo+', '#define SPO(p,a) ({double*w=sv[a];double n_=w[3]>0?w[3]:1,x_=vR[p]-w[0]/n_,y_=vz[p]-w[1]/n_,w_=vp[p]-w[2]/n_;x_*x_+y_*y_+w_*w_;})\n  while(T-->0){int a=lo+'), ('printf("CLAUSE spared=%ld', '{double w_=0,n_=0;for(int p=0;p<N;p++)if(k[p]&&f[p]&&home[p]>=0){double d_=z[p]-zS;if(R[p]*R[p]+d_*d_<.01*RL*RL){w_+=u[p];n_++;}}printf("TOGETHER %ld of %ld joins; warmth per calm bit inside a tenth of R %.0f (km/s)^2, %.0f bits\\n",together,joins,w_/fmax(n_,1)/KMS/KMS,n_);}printf("CLAUSE spared=%ld')]
def text():
    s = clb1_build.text()
    for a, b in PATCH: assert s.count(a) == 1, (s.count(a), a); s = s.replace(a, b)
    return s
if __name__ == '__main__':
    os.makedirs(E, exist_ok=True); open(E + '/rtg1.c', 'w').write(text())
    subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-ffast-math', '-w', '-DACCELERATE_NEW_LAPACK', '-o', E + '/rtg1.new', E + '/rtg1.c', '-framework', 'Accelerate', '-lm']); os.replace(E + '/rtg1.new', E + '/rtg1'); print('built')
