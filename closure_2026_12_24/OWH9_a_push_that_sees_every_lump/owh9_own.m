/* ---- OWH9 (FROZEN_CRITERIA.md, section 2): the calm charge's own pull and push, with no middles and no harmonics.
   Space is a cube cut into eight again and again where it holds more than NREF calm bits, neighbours never more than one cut apart. Every smallest cube (side h) that holds a bit has 2 x 2 x 2 points of measure, an empty one every other of the eight, turned about from cube to cube.
   At a point the pull d_q of halo q's calm charge is the sum over its bits of G m s (s^2+2.5 e^2)/(s^2+e^2)^(5/2), e = BL h (BV h in empty cubes), and never so small that one bit alone pulls with more than 0.8/EM^2 a0.
   A cube once cut stays cut until it holds KEEP of what it was cut for. Energy, one sum over all points of volume w:
   w { a0^2/(4 pi G) [U(|d_1|/a0) + U(|d_2|/a0)] - |d_1+d_2|^2/(8 pi G) }. Every bit feels its exact slope; the mean force, which comes only from the cubes standing still in space, is taken off.
   The sums run on the graphics chip in single precision; energies are added up in double */
static int NCT=1,EPT=4,NREF=8,RC=4,CUTS=0;static double ETA=.3,HMIN=2e-5,RS=1,LB=.2,HP=4,EPS=0,BL=.5,BV=.25,HM=.25,EM=2,KEEP=.5,efl=0,HALF=2048,jump=0,jumpa=0;
static double eP=0,eF[3],stiff=0;static int cb[NM],ncb=0,pos[NM],np_=0,nleaf=0;static float px_[NM][3];
#define MAXN 1200000
#define CH 16
typedef struct{uint32_t n1,n,np,ch;float a0,D0,SL,G,c,w;}PM;static PM pm_;
static id<MTLDevice> DV;static id<MTLCommandQueue> QU;static id<MTLComputePipelineState> KF,KB,KP;static id<MTLBuffer> bB,bN,bW,bD1,bD2,bG1,bG2,bA,bO,bR,bS;
static float *fB,*fN,*fW,*fD[3],*fA,*fO,*fR,*fS;
static NSString*SRC=@"#include <metal_stdlib>\nusing namespace metal;\n"
"struct PM{uint n1,n,np,ch;float a0,D0,SL,G,c,w;};\n"
"static inline float EE(float D,float D0,float e){if(D<=D0)return 0;float E=(D-D0)/e;if(E<=D0*(1+E))return E;float B=1+e-D,S=sqrt(B*B+4*e*D);return B>0?2*D/(B+S):(S-B)/(2*e);}\n"
"static inline float UU(float D,float D0,float e){float E=EE(D,D0,e);if(E<=0)return 0;float E0=D0/(1-D0),w=.5f*e*E*E;if(E<=E0)w+=D0*E;else w+=D0*E0+(E-E0)-log((1+E)/(1+E0));return E*D-w;}\n"
"static inline float KK(float r,float e){float w=rsqrt(r+e),v=w*w;return (r+2.5f*e)*v*v*w;}\n"
"kernel void field(device const float4*B[[buffer(0)]],device const float4*N[[buffer(1)]],device const float*W[[buffer(2)]],constant PM&p[[buffer(3)]],device float4*D1[[buffer(4)]],device float4*D2[[buffer(5)]],device float4*G1[[buffer(6)]],device float4*G2[[buffer(7)]],device const float*R[[buffer(8)]],device float*S[[buffer(9)]],uint i[[thread_position_in_grid]]){\n"
" float3 x=N[i].xyz;float e=N[i].w;float3 a=0,b=0;for(uint j=0;j<p.n1;j++){float3 s=B[j].xyz-x;a+=B[j].w*KK(dot(s,s),e)*s;}for(uint j=p.n1;j<p.n;j++){float3 s=B[j].xyz-x;b+=B[j].w*KK(dot(s,s),e)*s;}\n"
" a*=p.G;b*=p.G;float A=length(a)+1e-12f,C=length(b)+1e-12f,Ea=EE(A/p.a0,p.D0,p.SL),Eb=EE(C/p.a0,p.D0,p.SL),c=W[i]*p.c;float3 s=a+b;float fa=c*p.a0*Ea/A,fb=c*p.a0*Eb/C;\n"
" D1[i]=float4(a,0);D2[i]=float4(b,0);G1[i]=float4(fa*a-c*s,fa);G2[i]=float4(fb*b-c*s,fb);\n"
" float h=1e-3f;S[i]=R[i]*max((EE(A/p.a0+h,p.D0,p.SL)-Ea)/h,(EE(C/p.a0+h,p.D0,p.SL)-Eb)/h);}\n"
"kernel void back(device const float4*B[[buffer(0)]],device const float4*N[[buffer(1)]],constant PM&p[[buffer(3)]],device const float4*D1[[buffer(4)]],device const float4*D2[[buffer(5)]],device const float4*G1[[buffer(6)]],device const float4*G2[[buffer(7)]],device float4*A[[buffer(8)]],device float2*O[[buffer(9)]],uint i[[thread_position_in_grid]]){\n"
" uint b=i%p.n,k=i/p.n,lo=(ulong)p.np*k/p.ch,hi=(ulong)p.np*(k+1)/p.ch;float3 x=B[b].xyz,a=0;float2 o=0;device const float4*g=b<p.n1?G1:G2;\n"
" for(uint j=lo;j<hi;j++){float3 s=x-N[j].xyz;float r=dot(s,s),e=N[j].w,w=rsqrt(r+e),v=w*w,w3=(r+2.5f*e)*v*v*w;float3 q=g[j].xyz;a-=w3*q-(3*r+10.5f*e)*v*v*v*w*dot(q,s)*s;o+=w3*float2(G1[j].w*dot(D1[j].xyz,s),G2[j].w*dot(D2[j].xyz,s));}\n"
" A[b*p.ch+k]=float4(p.G*a,0);O[b*p.ch+k]=p.G*o;}\n"
/* what a bit's going over costs beyond the slope: its own push where it arrives and where it leaves */
"kernel void price(device const float4*B[[buffer(0)]],device const float4*N[[buffer(1)]],device const float*W[[buffer(2)]],constant PM&p[[buffer(3)]],device const float4*D1[[buffer(4)]],device const float4*D2[[buffer(5)]],device float*O[[buffer(6)]],uint i[[thread_position_in_grid]]){\n"
" uint b=i%p.n,k=i/p.n,lo=(ulong)p.np*k/p.ch,hi=(ulong)p.np*(k+1)/p.ch;float3 x=B[b].xyz;float o=0,m=B[b].w*p.G/p.a0;bool f=b<p.n1;\n"
" for(uint j=lo;j<hi;j++){float3 s=x-N[j].xyz;s*=m*KK(dot(s,s),N[j].w);float3 u=(f?D1[j].xyz:D2[j].xyz)/p.a0,v=(f?D2[j].xyz:D1[j].xyz)/p.a0;float U=length(u)+1e-12f,V=length(v)+1e-12f;\n"
"  float r=UU(length(u-s),p.D0,p.SL)-UU(U,p.D0,p.SL)+EE(U,p.D0,p.SL)*dot(u,s)/U+UU(length(v+s),p.D0,p.SL)-UU(V,p.D0,p.SL)-EE(V,p.D0,p.SL)*dot(v,s)/V;o+=W[j]*r;}\n"
" O[b*p.ch+k]=o;}\n";
static double Ueng(double D){double E=xE(D,D0,SL);if(E<=0)return 0;double E0=D0/(1-D0),w=.5*SL*E*E;if(E<=E0)w+=D0*E;else w+=D0*E0+(E-E0)-log((1+E)/(1+E0));return E*D-w;}
static void setup(void){NSError*e=nil;DV=MTLCreateSystemDefaultDevice();if(!DV){printf("no graphics chip\n");exit(5);}QU=[DV newCommandQueue];MTLCompileOptions*o=[MTLCompileOptions new];id<MTLLibrary> l=[DV newLibraryWithSource:SRC options:o error:&e];if(!l){printf("%s\n",[[e description] UTF8String]);exit(5);}
  KF=[DV newComputePipelineStateWithFunction:[l newFunctionWithName:@"field"] error:&e];KB=[DV newComputePipelineStateWithFunction:[l newFunctionWithName:@"back"] error:&e];KP=[DV newComputePipelineStateWithFunction:[l newFunctionWithName:@"price"] error:&e];
#define BUF(b,f,n) b=[DV newBufferWithLength:(n)*4 options:MTLResourceStorageModeShared];f=(float*)b.contents
  BUF(bB,fB,4*NM);BUF(bN,fN,4*MAXN);BUF(bW,fW,MAXN);BUF(bD1,fD[1],4*MAXN);BUF(bD2,fD[2],4*MAXN);bG1=[DV newBufferWithLength:16*MAXN options:0];bG2=[DV newBufferWithLength:16*MAXN options:0];BUF(bA,fA,4*NM*CH);BUF(bO,fO,2*NM*CH);BUF(bR,fR,MAXN);BUF(bS,fS,MAXN);}
/* ---- the cubes */
#define HS (1<<21)
static uint64_t *hk[3];static int32_t *hv;static uint64_t *rl_[24];static int nr[24],cr[24];static int hused=0;
static inline uint64_t ky(int L,int64_t a,int64_t b,int64_t c){return ((uint64_t)(L+1)<<57)|((uint64_t)a<<38)|((uint64_t)b<<19)|(uint64_t)c;}
static inline int slot(uint64_t*T,uint64_t z){uint64_t h=z*0x9E3779B97F4A7C15ULL;int i=(int)(h>>43);while(T[i]&&T[i]!=z)i=(i+1)&(HS-1);return i;}
static int addr_(int L,int64_t a,int64_t b,int64_t c){uint64_t z=ky(L,a,b,c);int i=slot(hk[0],z);if(hk[0][i])return 0;hk[0][i]=z;if(nr[L]==cr[L]){cr[L]=cr[L]?2*cr[L]:1024;rl_[L]=realloc(rl_[L],8*cr[L]);}rl_[L][nr[L]++]=z;return 1;}
static int Lmax_=0;
static void divide(int L,int64_t a,int64_t b,int64_t c,int*ix,int n){double h=2*HALF/(1<<L);if(L>=3){if(h<=HM*1.0001||h*BL<=efl||L>=18)return;int was=0;if(CUTS){uint64_t z=ky(L,a,b,c);was=hk[2][slot(hk[2],z)]==z;}if(n<=(was?KEEP*NREF:NREF))return;}addr_(L,a,b,c);if(L>Lmax_)Lmax_=L;
  double m0=-HALF+(a+.5)*h,m1=-HALF+(b+.5)*h,m2=-HALF+(c+.5)*h;int*t_=malloc(sizeof(int)*(n+1)),s[9]={0};unsigned char*o=malloc(n+1);
  for(int j=0;j<n;j++){float*p=px_[ix[j]];o[j]=(p[0]>=m0)|(p[1]>=m1)<<1|(p[2]>=m2)<<2;s[o[j]+1]++;}for(int g=0;g<8;g++)s[g+1]+=s[g];int q[8];memcpy(q,s,sizeof(q));for(int j=0;j<n;j++)t_[q[o[j]]++]=ix[j];memcpy(ix,t_,sizeof(int)*n);free(t_);free(o);
  for(int g=0;g<8;g++)divide(L+1,2*a+(g&1),2*b+(g>>1&1),2*c+(g>>2),ix+s[g],s[g+1]-s[g]);}
static inline int inside(const double*z){return fabs(z[0])<HALF*.999&&fabs(z[1])<HALF*.999&&fabs(z[2])<HALF*.999;}
static void cut(void){static int ix[NM];if(!hk[0]){hk[0]=calloc(HS,8);hk[1]=calloc(HS,8);hk[2]=calloc(HS,8);hv=malloc(HS*4);}
  {uint64_t*z=hk[2];hk[2]=hk[0];hk[0]=z;}memset(hk[0],0,8*HS);memset(hk[1],0,8*HS);memset(nr,0,sizeof(nr));Lmax_=0;
  double mx=0;int n=0;for(int i=0;i<N;i++)if(t[i]==1&&inside(x[i])){if(m[i]>mx)mx=m[i];for(int d=0;d<3;d++)px_[i][d]=x[i][d];ix[n++]=i;}
  efl=EM*sqrt(G*mx/A0);divide(0,0,0,0,ix,n);
  for(int L=Lmax_;L>0;L--)for(int g=0;g<nr[L];g++){uint64_t z=rl_[L][g];int64_t a=z>>38&0x7ffff,b=z>>19&0x7ffff,c=z&0x7ffff,M=(int64_t)1<<L;for(int u=-1;u<2;u++)for(int v_=-1;v_<2;v_++)for(int w=-1;w<2;w++){int64_t A=a+u,B=b+v_,C=c+w;if(A<0||B<0||C<0||A>=M||B>=M||C>=M)continue;addr_(L-1,A>>1,B>>1,C>>1);}}
  nleaf=0;static uint64_t*lf=0;static int*cnt=0;if(!lf){lf=malloc(8*(MAXN/8+8));cnt=malloc(4*(MAXN/8+8));}
  for(int L=0;L<=Lmax_;L++)for(int g=0;g<nr[L];g++){uint64_t z=rl_[L][g];int64_t a=z>>38&0x7ffff,b=z>>19&0x7ffff,c=z&0x7ffff;for(int o=0;o<8;o++){uint64_t y=ky(L+1,2*a+(o&1),2*b+(o>>1&1),2*c+(o>>2));if(hk[0][slot(hk[0],y)])continue;if(nleaf>=MAXN/8){printf("too many cubes\n");exit(6);}int s=slot(hk[1],y);hk[1][s]=y;hv[s]=nleaf;cnt[nleaf]=0;lf[nleaf++]=y;}}
  double mb_=0;for(int j=0;j<n;j++){int i=ix[j];mb_+=m[i];for(int L=1;L<=Lmax_+1;L++){double h=2*HALF/(1<<L);uint64_t y=ky(L,(int64_t)((x[i][0]+HALF)/h),(int64_t)((x[i][1]+HALF)/h),(int64_t)((x[i][2]+HALF)/h));int s=slot(hk[1],y);if(hk[1][s]){cnt[hv[s]]++;break;}}}if(n)mb_/=n;
  np_=0;const double g_=.5/sqrt(3.);for(int l=0;l<nleaf;l++){uint64_t z=lf[l];int L=(int)(z>>57)-1;double h=2*HALF/(1<<L),C[3]={-HALF+((z>>38&0x7ffff)+.5)*h,-HALF+((z>>19&0x7ffff)+.5)*h,-HALF+((z&0x7ffff)+.5)*h},e=fmax((cnt[l]?BL:BV)*h,efl);
    int par=(int)((z>>38^z>>19^z)&1),pts=cnt[l]?8:EPT;
    for(int o=0;o<8;o++){if(pts==4&&(((o^o>>1^o>>2)&1)!=par))continue;if(pts==1&&o)break;float*p=fN+4*np_;{const double g=pts==1?0:g_;p[0]=C[0]+(o&1?g:-g)*h;p[1]=C[1]+(o&2?g:-g)*h;p[2]=C[2]+(o&4?g:-g)*h;}p[3]=e*e;fW[np_]=h*h*h/pts;fR[np_]=cnt[l]>=4?4*M_PI*G*cnt[l]*mb_/(h*h*h):0;np_++;}}CUTS++;}
/* ---- the sums */
static int NOPUSH=0,potok=0,prcok=0;
static void order(void){ncb=0;for(int q=1;q<3;q++){for(int j=0;j<no[q];j++){int i=ord[q][j];if(!inside(x[i])){pos[i]=-1;continue;}pos[i]=ncb;cb[ncb++]=i;}if(q==1)pm_.n1=ncb;}for(int j=0;j<ncb;j++){int i=cb[j];for(int d=0;d<3;d++)fB[4*j+d]=x[i][d];fB[4*j+3]=m[i];}
  pm_.n=ncb;pm_.np=np_;pm_.ch=CH;pm_.a0=A0;pm_.D0=NOPUSH?1e6:D0;pm_.SL=SL;pm_.G=G;pm_.c=1/(4*M_PI*G);}
#define ENC(k,n,wd) [z setComputePipelineState:k];[z dispatchThreads:MTLSizeMake(n,1,1) threadsPerThreadgroup:MTLSizeMake(wd,1,1)]
static void run(int f,int b,int p){@autoreleasepool{id<MTLCommandBuffer> c=[QU commandBuffer];
    if(f){id<MTLComputeCommandEncoder> z=[c computeCommandEncoder];id<MTLBuffer> v[]={bB,bN,bW,nil,bD1,bD2,bG1,bG2,bR,bS};for(int i=0;i<10;i++)if(i==3)[z setBytes:&pm_ length:sizeof(PM) atIndex:3];else [z setBuffer:v[i] offset:0 atIndex:i];ENC(KF,pm_.np,32);[z endEncoding];}
    if(b){id<MTLComputeCommandEncoder> z=[c computeCommandEncoder];id<MTLBuffer> v[]={bB,bN,nil,nil,bD1,bD2,bG1,bG2,bA,bO};for(int i=0;i<10;i++)if(i==3)[z setBytes:&pm_ length:sizeof(PM) atIndex:3];else if(i!=2)[z setBuffer:v[i] offset:0 atIndex:i];ENC(KB,(NSUInteger)pm_.n*CH,32);[z endEncoding];}
    if(p){id<MTLComputeCommandEncoder> z=[c computeCommandEncoder];id<MTLBuffer> v[]={bB,bN,bW,nil,bD1,bD2,bO};for(int i=0;i<7;i++)if(i==3)[z setBytes:&pm_ length:sizeof(PM) atIndex:3];else [z setBuffer:v[i] offset:0 atIndex:i];ENC(KP,(NSUInteger)pm_.n*CH,32);[z endEncoding];}
    [c commit];[c waitUntilCompleted];if(c.error){printf("graphics chip: %s\n",[[c.error description] UTF8String]);exit(5);}}}
static double PO[3][NM],PR_[NM];
static void sums(void){double a=0,b=0,c=0;const double iG=1/(4*M_PI*G);const int e=no[1]>0,f=no[2]>0;for(int n=0;n<np_;n++){const float*p=fD[1]+4*n,*q=fD[2]+4*n;double w=fW[n]*iG,s=0;for(int d=0;d<3;d++)s+=((double)p[d]+q[d])*((double)p[d]+q[d]);a-=.5*w*s;
    if(e){double y=sqrt((double)p[0]*p[0]+(double)p[1]*p[1]+(double)p[2]*p[2])/A0;if(y>D0)b+=w*A0*A0*Ueng(y);}if(f){double y=sqrt((double)q[0]*q[0]+(double)q[1]*q[1]+(double)q[2]*q[2])/A0;if(y>D0)c+=w*A0*A0*Ueng(y);}}eP=a;eF[1]=b;eF[2]=c;}
static void own(void){if(!np_)cut();order();run(1,0,0);sums();potok=prcok=0;}
static void own_(int o){own();}
/* the push's potential of each halo at every bit; what going over costs, the bit's own push included, per unit of its mass */
static void prices(int full){if(!potok){run(0,1,0);for(int j=0;j<ncb;j++){double a=0,b=0;for(int g=0;g<CH;g++){a+=fO[2*(j*CH+g)];b+=fO[2*(j*CH+g)+1];}PO[1][j]=a;PO[2][j]=b;}potok=1;}
  if(full&&!prcok){run(0,0,1);const double f=A0*A0/(4*M_PI*G);for(int j=0;j<ncb;j++){double a=0;for(int g=0;g<CH;g++)a+=fO[j*CH+g];int i=cb[j],o=k[i];PR_[j]=PO[3-o][j]-PO[o][j]+f*a/m[i];}prcok=1;}}
static double dep(int q,int i){if(pos[i]<0)return 0;prices(0);return PO[q][pos[i]];}
static double prc(int i){if(pos[i]<0)return 1e30;prices(1);return PR_[pos[i]];}
/* bit i goes over to halo q: the change of the push's energy, summed anew over all points with the pulls as they now are */
static inline float kk(float r,float e){float v=1/(r+e);return (r+2.5f*e)*v*v*sqrtf(v);}
static double shift(int i,int q){const float s0=x[i][0],s1=x[i][1],s2=x[i][2],gm=G*m[i],ia=1/A0;const float*a=fD[k[i]],*b=fD[q];static float *v[4];if(!v[0])for(int g=0;g<4;g++)v[g]=malloc(4*MAXN);
  for(int n=0;n<np_;n++){const float*p=fN+4*n;float X=s0-p[0],Y=s1-p[1],Z=s2-p[2],w=gm*kk(X*X+Y*Y+Z*Z,p[3]);X*=w;Y*=w;Z*=w;const float*A=a+4*n,*B=b+4*n;float A1=A[0]-X,A2=A[1]-Y,A3=A[2]-Z,B1=B[0]+X,B2=B[1]+Y,B3=B[2]+Z;
    v[0][n]=ia*sqrtf(A[0]*A[0]+A[1]*A[1]+A[2]*A[2]);v[1][n]=ia*sqrtf(A1*A1+A2*A2+A3*A3);v[2][n]=ia*sqrtf(B[0]*B[0]+B[1]*B[1]+B[2]*B[2]);v[3][n]=ia*sqrtf(B1*B1+B2*B2+B3*B3);}
  double y=0;for(int n=0;n<np_;n++){double z=0;if(v[0][n]>D0||v[1][n]>D0)z+=Ueng(v[1][n])-Ueng(v[0][n]);if(v[2][n]>D0||v[3][n]>D0)z+=Ueng(v[3][n])-Ueng(v[2][n]);y+=fW[n]*z;}return y*A0*A0/(4*M_PI*G);}
static void carry(int i,int q){const float s0=x[i][0],s1=x[i][1],s2=x[i][2],gm=G*m[i];float*a=fD[k[i]],*b=fD[q];
  for(int n=0;n<np_;n++){const float*p=fN+4*n;float X=s0-p[0],Y=s1-p[1],Z=s2-p[2],w=gm*kk(X*X+Y*Y+Z*Z,p[3]);a[4*n]-=X*w;a[4*n+1]-=Y*w;a[4*n+2]-=Z*w;b[4*n]+=X*w;b[4*n+1]+=Y*w;b[4*n+2]+=Z*w;}}
static int RAW=0;
static void fastf(void){if(!np_)cut();order();run(1,1,0);double S[3]={0},M=0;stiff=0;for(int i=0;i<N;i++)as_[i][0]=as_[i][1]=as_[i][2]=0;
  for(int j=0;j<ncb;j++){int i=cb[j];double a=0,b=0;for(int g=0;g<CH;g++){const float*p=fA+4*(j*CH+g);for(int d=0;d<3;d++)as_[i][d]+=p[d];a+=fO[2*(j*CH+g)];b+=fO[2*(j*CH+g)+1];}PO[1][j]=a;PO[2][j]=b;M+=m[i];for(int d=0;d<3;d++)S[d]+=m[i]*as_[i][d];}
  if(!RAW)for(int j=0;j<ncb;j++)for(int d=0;d<3;d++)as_[cb[j]][d]-=S[d]/M;potok=1;prcok=0;float z=0;for(int n=0;n<np_;n++)if(fS[n]>z)z=fS[n];stiff=z;
  for(int q=1;q<3;q++)for(int j=0;j<no[q];j++){int i=ord[q][j];if(pos[i]>=0)continue;double r2=0;for(int d=0;d<3;d++)r2+=x[i][d]*x[i][d];for(int d=0;d<3;d++)as_[i][d]=-G*M*x[i][d]/(r2*sqrt(r2));}}
/* new cubes; what that does to the energy is added up */
static void recut(void){own();double E=eP+eF[1]+eF[2];cut();own();E=eP+eF[1]+eF[2]-E;jump+=E;jumpa+=fabs(E);}
