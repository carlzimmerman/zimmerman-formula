// The runner extracts the unchanged cosmological sheet and baryon-capture helpers.
#include "capture_helpers.hpp"
#include <iomanip>
#include <string>

struct Envelope {
  double step,width,cut,ratio0,sat,inv_m2,csq;
  int size,half;
  Vec counts,kernel,den,amp,chem,quant,mforce,qforce;
  Envelope(double h,double sigma,double cutoff,double physical_mass,double scale,double delta,double c):
    step(h),width(sigma),cut(cutoff),ratio0(scale),sat(delta),
    inv_m2(1./(physical_mass*physical_mass)),csq(c*c),
    size(int(std::ceil(cut/h))+int(6*sigma/h)+6),half(int(std::ceil(5*sigma/h))),
    counts(size),kernel(2*half+1),den(size),amp(size),chem(size),quant(size),mforce(size),qforce(size) {
    double norm=0.;
    for(int k=-half;k<=half;++k){double p=k*h/sigma;norm+=(kernel[k+half]=std::exp(-p*p/2));}
    for(double &x:kernel)x/=norm;
  }
  // Add d(q^3) over a branch whose physical radii increase from l to r.
  void piece(double l,double r,double ql,double qr) {
    if(r<l){std::swap(l,r);std::swap(ql,qr);}
    if(l>=size*step)return;
    int start=int(l/step),end=std::min(size-1,int(r/step));double last=ql;
    if(l==r){counts[start]+=Gravity::cube_diff(ql,qr);return;}
    for(int j=start;j<=end;++j){
      double rr=std::min(r,(j+1)*step);
      double qnext=ql+((rr-l)/(r-l))*(qr-ql);
      counts[j]+=Gravity::cube_diff(last,qnext);last=qnext;
    }
  }
  double odd_amp(int j) const {
    if(j<0)return -odd_amp(-1-j);
    return (j+.5)*step*amp[std::min(j,size-1)];
  }
  // 3D Gaussian on spherical scalars: convolve the odd extension of r*density, then divide by r.
  void field(const Vec &x,const Vec &q,double a) {
    std::fill(counts.begin(),counts.end(),0.);
    for(size_t i=1;i<x.size();++i){
      double l=x[i-1]*a,r=x[i]*a;
      if(l*r<0){double qm=q[i-1]+(q[i]-q[i-1])*l/(l-r);
        piece(std::abs(l),0.,q[i-1],qm);piece(0.,std::abs(r),qm,q[i]);}
      else piece(std::abs(l),std::abs(r),q[i-1],q[i]);
    }
    const double ext=std::abs(x.back())*a,bg=1./(a*a*a);
    for(int j=0;j<size;++j){
      double l=step*j,r=l+step;
      if(r>ext)counts[j]+=Gravity::cube_diff(std::max(l,ext),r)*bg;
      counts[j]/=Gravity::cube_diff(l,r);
    }
    for(int j=0;j<size;++j) {
      double v=0.;
      for(int k=-half;k<=half;++k){int n=j+k,idx=n<0?-1-n:n;
        v+=kernel[k+half]*(n+.5)*(idx<size?counts[idx]:bg);}
      den[j]=v/(j+.5);
      if(!(den[j]>0))throw std::runtime_error("nonpositive smoothed charge");
      double u=ratio0*den[j], H=std::hypot(1.,u);
      double gap=sat/(H*(H+u)), qD=1.+sat-gap;
      chem[j]=-csq*gap/(1.+sat);
      amp[j]=std::sqrt(den[j]/qD);
    }
    for(int j=0;j<size;++j){
      double d=den[j],u=ratio0*d,H=std::hypot(1.,u),qD=1.+sat*u/H;
      double fD=(1.-sat*(u/H)/(H*H*qD))/(2.*qD*amp[j]);
      double lap=(-odd_amp(j+2)+16*odd_amp(j+1)-30*odd_amp(j)+16*odd_amp(j-1)-odd_amp(j-2))/(12*step*step*(j+.5)*step);
      quant[j]=-csq/(1+sat)*inv_m2*fD*lap;
    }
    mforce[0]=qforce[0]=0.;
    for(int j=1;j<size;++j){
      mforce[j]=-(chem[j]-chem[j-1])/step;qforce[j]=-(quant[j]-quant[j-1])/step;
    }
  }
  double sample(const Vec &arr,double r,bool face) const{
    double x=std::clamp(r/step-(face?0.:.5),0.,double(size-2));int j=int(x);
    return arr[j]+(x-j)*(arr[j+1]-arr[j]);
  }
  double taper(double r) const {
    if(r<=.875*cut)return 1.;
    if(r>=cut)return 0.;
    double v=(cut-r)/(.125*cut);return v*v*(3.-2.*v);
  }
};

double third(const Vec &x,double a){
  std::vector<std::pair<double,int>> media;
  for(size_t i=1;i+1<x.size();++i){
    double l=(x[i]-x[i-1])*x[i],r=(x[i+1]-x[i])*x[i];
    if(l>0 && r<0)media.emplace_back(std::abs(x[i]),2);
    if(l<0 && r>0)media.emplace_back(std::abs(x[i]),-2);
  }
  std::sort(media.begin(),media.end(),[](auto l,auto r){return l.first>r.first;});
  int n=1;for(auto &p:media){if(n==5&&p.second==2)return a*p.first;n+=p.second;}return 0.;
}

int main(int argc,char **argv){
  if(argc!=4)return 2;
  std::ifstream in(argv[1]),times(argv[2]);std::ofstream out(argv[3],std::ios::binary);
  int n;double dt,dr,eps,G,rho,ratio,ti,H0,om,energy,on,h,sigma,cut,mass,ratio0,sat,c;
  in>>n>>dt>>dr>>eps>>G>>rho>>ratio>>ti>>H0>>om>>energy>>on>>h>>sigma>>cut>>mass>>ratio0>>sat>>c;
  Vec q(n);State dark(n),bary(n);
  for(int i=0;i<n;++i)in>>q[i]>>dark.x[i]>>dark.p[i]>>bary.x[i]>>bary.p[i];
  if(!in||!out)return 3;
  Background bg{H0,om};CaptureGravity gravity(dr,eps,G,rho*energy,ratio/energy,0.,ti,q);
  Sink sink(2.,.9,q,rho*ratio);Envelope env(h,sigma,cut,mass,ratio0,sat,c);
  Vec chem(n),quant(n),grav(n),dc(n),dq(n),abs_c(n),abs_q(n),density(n);
  auto field=[&](double t){
    double a=bg.a(t);gravity.field_capture(a,t,dark,bary,sink);env.field(dark.x,q,a);
    for(int i=0;i<n;++i){
      double r=a*std::abs(dark.x[i]), s=(dark.x[i]<0?-1.:1.)*env.taper(r);
      chem[i]=a*s*env.sample(env.mforce,r,true);quant[i]=a*s*env.sample(env.qforce,r,true);
      density[i]=env.sample(env.den,r,false);grav[i]=dark.force[i];
      dark.force[i]+=on*(chem[i]+quant[i]);
    }
  };
  auto save=[&](int event,double t){
    double header[]={double(event),t,sink.mass};
    out.write(reinterpret_cast<const char*>(header),sizeof(header));
    for(auto *v:{&dark.x,&dark.p,&bary.x,&sink.when,&chem,&quant,&grav,&dc,&dq,&abs_c,&abs_q,&density})
      out.write(reinterpret_cast<const char*>(v->data()),sizeof(double)*n);
  };
  auto integrate_force=[&](double half){
    for(int i=0;i<n;++i){
      dc[i]+=half*chem[i];dq[i]+=half*quant[i];
      abs_c[i]+=half*std::abs(chem[i]);abs_q[i]+=half*std::abs(quant[i]);
    }
  };
  double t=ti,target;field(t);bool dark_cross=false,bary_cross=false,resolved=false;
  while(times>>target){
    while(target-t>1e-12){
      double dt0=std::min(dt,target-t),a0=bg.a(t),a1=bg.a(t+dt0),am=bg.a(t+dt0/2);
      double drift=dt0/(am*am);integrate_force(dt0/2);
      for(State *s:{&dark,&bary})for(int i=0;i<n;++i){
        s->p[i]+=dt0/2*s->force[i];double old=a0*s->x[i];s->x[i]+=drift*s->p[i];
        if(s==&bary)sink.crossing(i,old,a1*s->x[i],t,dt0,s->p[i],bg);
      }
      t+=dt0;field(t);integrate_force(dt0/2);
      for(State *s:{&dark,&bary})for(int i=0;i<n;++i)s->p[i]+=dt0/2*s->force[i];
      if(!dark_cross && !std::is_sorted(dark.x.begin(),dark.x.end())){save(1,t);dark_cross=true;}
      if(!bary_cross && !std::is_sorted(bary.x.begin(),bary.x.end())){save(2,t);bary_cross=true;}
      if(!resolved && third(bary.x,a1)>2*std::max(dr,eps)){save(3,t);resolved=true;}
    }
    save(0,t);
  }
  return out.good()?0:4;
}
