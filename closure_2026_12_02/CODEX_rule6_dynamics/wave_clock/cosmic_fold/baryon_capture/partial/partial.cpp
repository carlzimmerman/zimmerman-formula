// Use the same continuous cold sheet, FLRW units and radial mesh as the parent experiment.
#define main original_cosmic_fold_main
#include "../../evolve.cpp"
#undef main

struct Sink {
  double radius,fraction,mass=0.,kinetic=0.;
  Vec weight,when;
  std::vector<int> sign;
  Sink(double rc,double f,const Vec &q,double rho):radius(rc),fraction(f),weight(q.size()),when(q.size(),0.),sign(q.size(),0) {
    for(size_t i=0;i<q.size();++i) {
      double l=i?(q[i-1]+q[i])/2:q.front();
      double u=i+1<q.size()?(q[i]+q[i+1])/2:q.back();
      weight[i]=fraction*rho*Gravity::cube_diff(l,u);
    }
  }
  void crossing(size_t i,double old_r,double new_r,double t,double dt,double p,const Background &bg) {
    if(fraction==0 || radius==0 || sign[i] || std::abs(old_r)<=radius) return;
    int side=old_r>0?1:-1;
    if(side*new_r>radius) return;
    double fraction=(side*radius-old_r)/(new_r-old_r);
    if(!(fraction>=0 && fraction<=1))throw std::runtime_error("inward crossing outside drift");
    double tc=t+fraction*dt, a=bg.a(tc);
    double H=bg.H0*std::sqrt(bg.Om/std::pow(a,3)+1-bg.Om);
    double vel=side*radius*H+p/a;
    sign[i]=side;when[i]=tc;
    mass+=weight[i];kinetic+=.5*weight[i]*vel*vel;
  }
};

struct CaptureGravity:Gravity {
  using Gravity::Gravity;
  void piece(double x,double y,double l,double u,double mass) {
    if(x*y<0) {
      double zero=l+(u-l)*(x/(x-y));
      deposit(0,std::abs(x),zero,l,mass);
      deposit(0,std::abs(y),zero,u,mass);
    } else deposit(std::abs(x),std::abs(y),l,u,mass);
  }
  void field_capture(double a,double t,State &c,State &b,const Sink &sink) {
    if(sink.mass==0.) {field(a,t,c,b,false);return;}
    double maxr=0;
    for(const State *s:{&c,&b}) for(double x:s->x)maxr=std::max(maxr,std::abs(x)*a);
    int n=int(index(maxr))+2;
    node.resize(n+1);cell.assign(n+1,0.);add(c,a,rho_factor);
    double rb=rho_factor*total_ratio;
    // The permanent collisionless cohort keeps its full baryon phase-space map.
    // Uncaptured gas occupies that *same* map and is deposited only once for its own mass.
    if(sink.fraction<1.) add(b,a,rb*(1.-sink.fraction));
    const double gas_weight=rb*sink.fraction;
    for(size_t i=1;i<q.size();++i) {
      double l=b.x[i-1]*a, u=b.x[i]*a;
      if(!sink.sign[i-1]&&!sink.sign[i]) piece(l,u,q[i-1],q[i],gas_weight);
      else{
        double mid=(l+u)/2, qm=(q[i-1]+q[i])/2;
        if(!sink.sign[i-1])piece(l,mid,q[i-1],qm,gas_weight);
        if(!sink.sign[i])piece(mid,u,qm,q[i],gas_weight);
      }
    }
    node[0]=0;double enclosed=0;
    for(int j=1;j<=n;++j) {
      enclosed+=cell[j-1];
      double r=radius(j),qb=r/a,exterior=0.;
      for(auto pair:{std::pair<double,double>{std::abs(c.x.back()),rho_factor},{std::abs(b.x.back()),rb}})
        if(qb>pair.first) exterior+=pair.second*cube_diff(pair.first,qb);
      double s2=r*r+eps*eps;
      node[j]=-a*G*r*(enclosed+exterior-(rho_factor+rb)*qb*qb*qb)/(s2*std::sqrt(s2));
    }
    for(State *s:{&c,&b}) for(size_t i=0;i<q.size();i++) {
      double x=s->x[i],r=a*std::abs(x),u=index(r);int j=int(u);
      double acc=node[j]+(u-j)*(node[j+1]-node[j]);
      if(r>sink.radius){double s2=r*r+eps*eps;acc-=a*G*sink.mass*r/(s2*std::sqrt(s2));}
      s->force[i]=x<0?-acc:acc;
    }
  }
};

int main(int argc,char **argv) {
  if(argc!=4)return 2;
  std::ifstream in(argv[1]), times(argv[2]);std::ofstream out(argv[3],std::ios::binary);
  int n;double dt,dr,eps,G,rho,ratio,rc,ti,H0,om,fraction;
  in>>n>>dt>>dr>>eps>>G>>rho>>ratio>>rc>>ti>>H0>>om>>fraction;
  Vec q(n);State c(n),b(n);
  for(int i=0;i<n;i++)in>>q[i]>>c.x[i]>>c.p[i]>>b.x[i]>>b.p[i];
  if(!in||!out)return 3;
  Background bg{H0,om};CaptureGravity grav(dr,eps,G,rho,ratio,0.,ti,q);Sink sink(rc,fraction,q,rho*ratio);
  double t=ti,target;grav.field_capture(bg.a(t),t,c,b,sink);
  while(times>>target) {
    while(target-t>1e-12) {
      double step=std::min(dt,target-t),a0=bg.a(t),a1=bg.a(t+step),am=bg.a(t+step/2), drift=step/(am*am);
      for(State *s:{&c,&b}) for(int i=0;i<n;i++) {
        bool is_b=s==&b;
        // Every residual baryon continues. Before gas capture its counterpart
        // at the same label has identical position and velocity by uniqueness.
        s->p[i]+=.5*step*s->force[i];double old=a0*s->x[i];s->x[i]+=drift*s->p[i];
        if(is_b)sink.crossing(i,old,a1*s->x[i],t,step,s->p[i],bg);
      }
      t+=step;grav.field_capture(bg.a(t),t,c,b,sink);
      for(State *s:{&c,&b})for(int i=0;i<n;i++)
        s->p[i]+=.5*step*s->force[i];
    }
    for(const auto *v:{&c.x,&b.x,&sink.when})
      out.write(reinterpret_cast<const char*>(v->data()),sizeof(double)*n);
    double diag[]={sink.mass,sink.kinetic};
    out.write(reinterpret_cast<const char*>(diag),sizeof(diag));
  }
  return out.good()?0:4;
}
