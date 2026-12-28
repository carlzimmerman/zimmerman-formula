/* CLO1: shells of calm charge round a galaxy of 1e11 Msun inside a cluster. Calm shells feel gravity and the push a0 E(D), are slowed at the rate nu, and are freed at a given time; freed shells feel gravity alone and keep a sideways motion of s times the round speed of the place where they were freed (DHC1's setting).
   The middle is a wall at rc: a shell that reaches it turns back with its speed, so no step has to follow it through the centre.
   usage: clo1_shells file   (text: N dt T Re rc a0 Ms b core s, then N lines: r m nu tfree) -> mean mass inside Re over the last tenth of T */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define G 4.30091e-6
#define D0 .0741
#define EPS .003
static double E(double D){ if(D<D0)return 0; double lo=(D-D0)/EPS; if(lo<=D0/(1-D0))return lo; double b=1+EPS-D; return(-b+sqrt(b*b+4*EPS*D))/(2*EPS); }
int main(int c,char**a){ FILE*f=fopen(a[1],"r"); int N; double dt,T,Re,rc,a0,Ms,b,core,sw; if(!f||fscanf(f,"%d %lf %lf %lf %lf %lf %lf %lf %lf %lf",&N,&dt,&T,&Re,&rc,&a0,&Ms,&b,&core,&sw)!=10)return 1;
  double*x=malloc(N*8),*v=calloc(N,8),*m=malloc(N*8),*nu=malloc(N*8),*tf=malloc(N*8),*A=calloc(N,8),*r0=malloc(N*8),*n0=malloc(N*8),*L2=calloc(N,8); int*k=malloc(N*sizeof(int));
  for(int i=0;i<N;i++){ if(fscanf(f,"%lf %lf %lf %lf",x+i,m+i,nu+i,tf+i)!=4)return 1; k[i]=i; r0[i]=x[i]; n0[i]=nu[i]; }
  long n=(long)(T/dt+.5),rec=0; double S=0,lr=log(r0[N-1]/r0[0])/(N-1);
  for(long s=0;s<=n;s++){ double t=s*dt; if(s)for(int i=0;i<N;i++){ v[i]+=.5*dt*A[i]; x[i]+=dt*v[i]; if(x[i]<rc){ x[i]=2*rc-x[i]; v[i]=-v[i]; } }
    for(int i=1;i<N;i++){ int q=k[i]; double r=x[q]; int j=i-1; while(j>=0&&x[k[j]]>r){k[j+1]=k[j];j--;} k[j+1]=q; }
    double M=core,C=core,in=core+Ms*Re*Re/((Re+b)*(Re+b)); for(int i=0;i<N;i++){ int q=k[i]; double r=x[q],w=r*r; int calm=tf[q]>t; M+=.5*m[q]; if(calm)C+=.5*m[q]; double g=G*(M+Ms*r*r/((r+b)*(r+b)))/w; if(calm)g-=a0*E(G*C/w/a0); else { if(L2[q]==0)L2[q]=sw*sw*r*w*g; g-=L2[q]/(r*w); } A[q]=-g; M+=.5*m[q]; if(calm)C+=.5*m[q]; if(r<Re)in+=m[q];
      if(s){ v[q]+=.5*dt*A[q]; if(calm){ int z=(int)(log((r>r0[0]?r:r0[0])/r0[0])/lr); v[q]*=exp(-dt*n0[z<N?z:N-1]); } } }
    if(t>.9*T){S+=in;rec++;} }
  printf("%.8g\n",S/rec); return 0; }
