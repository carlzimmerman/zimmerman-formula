#include <array>
#include <cassert>
#include <iostream>
struct Particle {
    double x,p,force,lo,hi,q,m;
    std::array<double,3> L{};
};
#include "scatter.hpp"

int main() {
    Scatter gen(1882,1,2);
    std::array<long double,5> maxerr{};
    double isotropic=0;
    for(int k=0;k<20000;++k) {
        double a=.1+.9*gen.uniform(), H=.3;
        auto make=[&](){
            Particle i{};
            i.m=1.e6*std::pow(1.e6,gen.uniform());
            i.p=200*(2*gen.uniform()-1);
            i.x=.001+1.999*gen.uniform();
            i.L=gen.sphere();
            return i;
        };
        Particle i=make(),j=make();
        if(k%3==1) j.L=i.L;
        if(k%3==2) i.L=j.L={0,0,0};
        if(k%2==0) i.x=j.x;
        auto total=[&](){
            std::array<long double,5> c{};
            for(const auto& u:{i,j}) {
                long double r=(long double)a*u.x,v=r*H+u.p/(long double)a;
                c[0]+=u.m*v*v;
                c[1]+=u.m*v;
                for(int d=0;d<3;++d) {
                    c[0]+=u.m*(u.L[d]/r)*(u.L[d]/r);
                    c[d+2]+=(long double)u.m*u.L[d];
                }
            }
            return c;
        };
        auto first=total();
        gen.collide(i,j,a,H);
        auto last=total();
        for(int d=0;d<5;++d) {
            long double scale = d==0 ? first[0] : std::sqrt((i.m+j.m)*first[0]);
            if(d>=2) scale *= a*std::max(i.x,j.x);
            maxerr[d]=std::max(maxerr[d],std::abs(last[d]-first[d])/scale);
            assert(maxerr[d]<1.e-12);
        }
        i=j=Particle{1.,1.,0,0,0,0,1.};
        j.p=-1.;
        gen.collide(i,j,1,0);
        isotropic+=i.p*i.p/20000;
    }
    assert(std::abs(isotropic-1./3)<.015);
    Particle i{1.,100.,0,0,0,0,1.e10}, j=i;
    j.p=-100;
    std::vector<Particle> ps{i,j};
    Scatter zero(1,0,2), one(1,1,2);
    zero.step(ps,1,1,0);
    assert(zero.diagnostics()[0]==0 && ps[0].p==100 && ps[1].p==-100);
    // For a coincident isolated pair, elastic relative speed is invariant.
    // Integrated Poisson intensity is analytically known.
    double mu=200*one.sigma*1.e10/(32.*Scatter::pi/3);
    one.step(ps,1,5000./mu,0);
    auto diag=one.diagnostics();
    assert(std::abs(diag[0]-5000)<6*std::sqrt(5000.));
    assert(diag[4]>0 && diag[7]<1.e-12);
    std::cout<<"errors ";
    for(auto x:maxerr) std::cout<<x<<" ";
    std::cout<<"isotropy "<<isotropic<<" events "<<diag[0]<<"\n";
    std::cout<<"mixed diagnostics ";
    for(auto x:gen.diagnostics()) std::cout<<x<<" ";
    std::cout<<"\n";
}
