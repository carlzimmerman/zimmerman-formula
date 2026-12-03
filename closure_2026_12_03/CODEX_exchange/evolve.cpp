#include "capture_helpers.hpp"
#include <array>
#include <string>

// Comoving radius and radial canonical momentum per unit mass. L is
// physical specific angular momentum. Each packet represents a spherical
// average, while its representative angular momentum is tracked as a vector.
struct Particle {
    double x,p,force,lo,hi,q,m;
    std::array<double,3> L{};
};
#include "scatter.hpp"

double l2(const Particle &v) {
    return v.L[0]*v.L[0]+v.L[1]*v.L[1]+v.L[2]*v.L[2];
}

struct Solver : CaptureGravity {
    using CaptureGravity::CaptureGravity;
    double a0, field_scale, matter_to_vacuum;
    bool delayed;
    Vec bar,dark,total,induced;
    double soft(double r) const {
        double s=r*r+eps*eps;
        return G*r/(s*std::sqrt(s));
    }
    double extra(double mass, double r) const {
        if(mass==0 || r==0 || field_scale==0) return 0;
        double m=std::abs(mass);
        double b=250*std::sqrt(std::cbrt(m/5e10)), d=b+1430;
        return std::copysign(field_scale*std::sqrt(G*m*a0)
                              *(d*std::atan(r/d)-b*std::atan(r/b))/(r*r),mass);
    }
    double at(const Vec &data, double r) const {
        double u=index(r);
        size_t j=size_t(u);
        if(j+1>=data.size()) throw std::runtime_error("outside force mesh");
        return data[j]+(u-j)*(data[j+1]-data[j]);
    }
    void baryons(State &b, const Sink &sink, double a) {
        const double rb=rho_factor*total_ratio;
        if(sink.mass==0) {add(b,a,rb);return;}
        add(b,a,rb*(1-sink.fraction));
        for(size_t i=1;i<q.size();i++) {
            double l=a*b.x[i-1], u=a*b.x[i], m=rb*sink.fraction;
            if(!sink.sign[i-1] && !sink.sign[i]) piece(l,u,q[i-1],q[i],m);
            else {
                double mid=(l+u)*.5, qm=(q[i-1]+q[i])*.5;
                if(!sink.sign[i-1]) piece(l,mid,q[i-1],qm,m);
                if(!sink.sign[i]) piece(mid,u,qm,q[i],m);
            }
        }
    }
    void cumulative(Vec &out,double a,double weight,double edge) {
        out.resize(cell.size());
        double m=0.;
        out[0]=0.;
        for(size_t j=1;j<cell.size();j++) {
            m+=cell[j-1];
            double u=radius(j)/a;
            out[j]=m+(u>edge?weight*cube_diff(u,edge):0.);
        }
    }
    void field(double a,State &b,std::vector<Particle> &cold, const Sink &sink) {
        if(delayed) field_scale=std::clamp(2.-matter_to_vacuum/(a*a*a),0.,1.);
        double outer=0.;
        for(double x:b.x) outer=std::max(outer,std::abs(x));
        for(const auto &v:cold) outer=std::max(outer,v.x*(v.hi/v.q));
        int n=int(index(a*outer))+3;
        cell.assign(n,0.);
        baryons(b,sink,a);
        const double rb=rho_factor*total_ratio;
        cumulative(bar,a,rb,std::abs(b.x.back()));
        cell.assign(n,0.);
        // Positive volumes. Under homogeneous expansion these tile space
        // exactly, including the innermost packet.
        for(const auto &v:cold) {
            double stretch=a*v.x/v.q;
            deposit(v.lo*stretch,v.hi*stretch,v.lo,v.hi,rho_factor);
        }
        const auto &end=cold.back();
        cumulative(dark,a,rho_factor,end.x*end.hi/end.q);
        total.resize(n); induced.resize(n);
        for(int j=1;j<n;++j) {
            double r=radius(j), u=r/a, volume=u*u*u;
            double be=bar[j]-rb*volume, de=dark[j]-rho_factor*volume;
            total[j]=soft(r)*(be+de);
            double excess=be+(r>sink.radius?sink.mass:0.);
            induced[j]=extra(soft(r)*excess*r*r/G,r);
        }
        auto force=[&](double r) {
            return at(total,r)+(r>sink.radius?soft(r)*sink.mass:0.);
        };
        for(size_t i=0;i<b.x.size();i++) {
            double r=a*std::abs(b.x[i]);
            b.force[i]=-a*(b.x[i]>=0?1.:-1.)*(force(r)+at(induced,r));
        }
        for(auto &v:cold) v.force=-a*force(a*v.x);
    }
};

void write(std::ofstream &out,const Vec &vec) {
    for(double x:vec) if(!std::isfinite(x)) throw std::runtime_error("nonfinite output");
    out.write(reinterpret_cast<const char*>(vec.data()),sizeof(double)*vec.size());
}

int main(int argc,char **argv) {
    if(argc!=4)return 2;
    std::ifstream in(argv[1]),times(argv[2]);
    std::ofstream out(argv[3],std::ios::binary);
    int n,m,seed;
    double dt,h,eps,G,rho,ratio,t,H0,om,fraction,acc,scale,sigma,width;
    in>>n>>m>>dt>>h>>eps>>G>>rho>>ratio>>t>>H0>>om>>fraction>>acc>>scale>>sigma>>width>>seed;
    Vec q(n); State b(n);
    std::vector<Particle> cold(m);
    for(int i=0;i<n;i++) in>>q[i]>>b.x[i]>>b.p[i];
    for(auto &v:cold) {
        in>>v.lo>>v.hi>>v.q>>v.x>>v.p;
        v.m=rho*Gravity::cube_diff(v.lo,v.hi);
    }
    if(!in||!out||!times)return 3;
    Background bg{H0,om};
    Solver grav(h,eps,G,rho,ratio,0.,t,q);
    grav.a0=acc; grav.field_scale=scale;
    grav.delayed=scale<0; grav.matter_to_vacuum=om/(1-om);
    Sink sink(2.,fraction,q,rho*ratio);
    Scatter scatter(seed,sigma,width);
    grav.field(bg.a(t),b,cold,sink);
    double target;
    while(times>>target) {
        while(target-t>1e-12) {
            double step=std::min(dt,target-t), a=bg.a(t), ap=bg.a(t+step);
            double am=bg.a(t+step/2), drift=step/(am*am);
            for(int i=0;i<n;i++) {
                b.p[i]+=.5*step*b.force[i];
                double old=a*b.x[i];
                b.x[i]+=drift*b.p[i];
                sink.crossing(i,old,ap*b.x[i],t,step,b.p[i],bg);
            }
            for(auto &v:cold) {
                v.p+=.5*step*v.force;
                // Cartesian ballistic drift projected back to a radial
                // coordinate. It passes through zero at L=0 without a
                // singular centrifugal kick.
                double u=v.x+drift*v.p, pt2=v.x>0?l2(v)/(v.x*v.x):0.;
                double x=std::sqrt(u*u+drift*drift*pt2);
                v.p=x>0?(v.p*u+drift*pt2)/x:std::abs(v.p);
                v.x=x;
            }
            t+=step;
            grav.field(ap,b,cold,sink);
            for(int i=0;i<n;i++) b.p[i]+=.5*step*b.force[i];
            for(auto &v:cold) v.p+=.5*step*v.force;
            scatter.step(cold,ap,step,H0*std::sqrt(om/(ap*ap*ap)+1-om));
        }
        // Primitive states allow independent integration of the material
        // profile, instead of reading softened force or a fitted halo.
        write(out,b.x); write(out,sink.when);
        for(auto &v:cold) write(out,{v.x,v.p,v.L[0],v.L[1],v.L[2]});
        Vec diag=scatter.diagnostics();
        write(out,{sink.mass,sink.kinetic,double(diag.size())});
        write(out,diag);
    }
    return out.good()?0:4;
}
