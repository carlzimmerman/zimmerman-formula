// Continuous signed radial material sheets in an expanding flat matter+Lambda background.
// Input labels and launches are physical/comoving kpc as supplied by the driver.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
using Vec=std::vector<double>;

struct Background {
  double H0, Om;
  double a(double t) const {
    return std::cbrt(Om/(1-Om))*std::pow(std::sinh(1.5*H0*std::sqrt(1-Om)*t),2./3);
  }
};
struct State {
  Vec x, p, force;
  explicit State(int n):x(n),p(n),force(n) {}
};
struct Gravity {
  double h, eps, G, rho_factor, total_ratio, Mb, t0;
  Vec cell, node;
  const Vec &q;
  int split;
  double radius(int i) const {return h*(i<=split?i:split+8.*(i-split));}
  double index(double r) const {double u=r/h;return u<=split?u:split+(u-split)/8.;}
  Gravity(double dr,double soft,double grav,double rho,double bmass,double mc,double ti,
          const Vec &labels):h(dr),eps(soft),G(grav),rho_factor(rho),total_ratio(bmass),Mb(mc),t0(ti),q(labels),split(int(512./dr)){}
  // Mass on the affine signed radial map, with exact label weights d(q^3).
  static double cube_diff(double x,double y) {return std::abs(y-x)*(x*x+x*y+y*y);}
  void deposit(double a, double b, double qa, double qb, double weight) {
    if(b<a) { std::swap(a,b); std::swap(qa,qb); }
    int left=int(index(a)),right=int(index(b));
    if(left==right) { cell[left]+=weight*cube_diff(qa,qb); return; }
    double slope=(qb-qa)/(b-a), qleft=qa;
    for(int j=left;j<right;++j) {
      double qright=qa+slope*(radius(j+1)-a);
      cell[j]+=weight*cube_diff(qleft,qright);
      qleft=qright;
    }
    cell[right]+=weight*cube_diff(qleft,qb);
  }
  void add(const State &s,double a,double mass) {
    for(size_t i=1;i<q.size();++i) {
      double x=s.x[i-1]*a,y=s.x[i]*a;
      if(x*y<0) {
        double qzero=q[i-1]+(q[i]-q[i-1])*(x/(x-y));
        deposit(0,std::abs(x),qzero,q[i-1],mass);
        deposit(0,std::abs(y),qzero,q[i],mass);
      } else deposit(std::abs(x),std::abs(y),q[i-1],q[i],mass);
    }
  }
  void field(double a,double t,State &cold,State &bary,bool identical) {
    double maxx=std::max(std::abs(cold.x.back()), std::abs(bary.x.back()));
    for(const State *s:{&cold,&bary}) {
      for(double x:s->x) maxx=std::max(maxx,std::abs(x));
      if(identical) break;
    }
    int n=int(index(a*maxx))+2;
    cell.assign(n+1,0.); node.resize(n+1);
    if(identical) add(cold,a,rho_factor*(1+total_ratio));
    else {add(cold,a,rho_factor);add(bary,a,rho_factor*total_ratio);}
    double enclosed=0,core=std::clamp(t-t0,0.,1.);
    core=Mb*core*core*(3-2*core);
    node[0]=0;
    for(int j=1;j<=n;++j) {
      enclosed+=cell[j-1];
      double r=radius(j), qbar=r/a;
      // Exterior matter continued at the unperturbed density beyond each last shell.
      // Exact for an unperturbed cutoff and immaterial inside the outer labels.
      double exterior=0.;
      for(auto pair:{std::pair<double,double>{std::abs(cold.x.back()),rho_factor},
                     {std::abs(bary.x.back()),rho_factor*total_ratio}})
        if(qbar>pair.first) exterior+=pair.second*cube_diff(pair.first,qbar);
      double excess=enclosed+exterior-rho_factor*(1+total_ratio)*qbar*qbar*qbar;
      double s2=r*r+eps*eps;
      node[j]=-a*G*r*excess/(s2*std::sqrt(s2));
    }
    for(State *s:{&cold,&bary}) {
      for(size_t i=0;i<q.size();++i) {
        double x=s->x[i],r=a*std::abs(x),u=index(r);
        int j=int(u);
        double core2=r*r+1.; // exact native physical 1 kpc Plummer core and 1 Gyr ramp
        double acc=node[j]+(u-j)*(node[j+1]-node[j])-a*G*core*r/(core2*std::sqrt(core2));
        s->force[i]=x<0?-acc:acc;
      }
      if(identical) break;
    }
  }
};

int main(int argc,char**argv) {
  if(argc!=4) return 2;
  std::ifstream in(argv[1]),times(argv[2]); std::ofstream out(argv[3],std::ios::binary);
  int n, identical; double dt, h,eps,G,rho,ratio,mb,t0,H0,om;
  in>>n>>dt>>h>>eps>>G>>rho>>ratio>>mb>>t0>>H0>>om>>identical;
  Vec q(n);
  State cold(n),bary(n);
  for(int i=0;i<n;i++) in>>q[i]>>cold.x[i]>>cold.p[i]>>bary.x[i]>>bary.p[i];
  if(!in||!out) return 3;
  Background bg{H0,om}; Gravity grav(h,eps,G,rho,ratio,mb,t0,q);
  Vec passages(n,0.);
  double t=t0, target;
  grav.field(bg.a(t),t,cold,bary,identical);
  while(times>>target) {
    while(target-t>1e-12) {
      double step=std::min(dt,target-t);
      double amid=bg.a(t+step/2),drift=step/(amid*amid);
      for(State *s:{&cold,&bary}) {
        for(int i=0;i<n;++i) {
          s->p[i]+=.5*step*s->force[i];
          double old=s->x[i];
          s->x[i]+=drift*s->p[i];
          if((identical||s==&bary) && old*s->x[i]<0) passages[i]++;
        }
        if(identical) break;
      }
      t+=step;
      if(identical) bary.x.back()=cold.x.back();
      grav.field(bg.a(t),t,cold,bary,identical);
      for(State *s:{&cold,&bary}) {
        for(int i=0;i<n;++i) s->p[i]+=.5*step*s->force[i];
        if(identical) break;
      }
    }
    out.write(reinterpret_cast<const char*>(cold.x.data()),sizeof(double)*n);
    out.write(reinterpret_cast<const char*>((identical?cold:bary).x.data()),sizeof(double)*n);
    out.write(reinterpret_cast<const char*>(passages.data()),sizeof(double)*n);
  }
  return out.good()?0:4;
}
