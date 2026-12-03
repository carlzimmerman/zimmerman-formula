# Event-frame central impulses

[impulse.hpp](impulse.hpp) preserves the eight-entry API and positive-rate sampling convention of [the shell scatterer](exchange.md). For a negative input cross section it uses the **absolute** cross section multiplied by \((1+\rho_{\rm shell}/\rho_*)^{-2}\), with \(\rho_{\rm shell}\) the participating mass per shell volume and \(\rho_*=10^6 M_\odot/{\rm kpc}^3\). This exploratory change suppresses central transport at high density. The density scale and exponent are free choices. Zero bypasses scattering.

## Event geometry

Start with a radial unit vector along a randomly signed line of nodes perpendicular to both specific angular momenta. In a degenerate configuration choose a compatible random unit vector. At unequal radii rotate one randomly selected radial direction in its own orbital plane through a uniform signed angle of maximum magnitude \(\min(0.5,\Delta r_{\rm cell}/(2\max(r_i,r_j)))\) radians. With zero angular momentum any tangent direction works. The resulting directions \(e_i,e_j\) are perpendicular to the two given angular momenta. The physical velocity in this common event frame is
\[
v_i=(Hr_i+p_i/a)e_i+(L_i\times e_i)/r_i .
\]
Let \(s=r_i e_i-r_j e_j\), \(u=v_i-v_j\), and \(\mu=m_i m_j/(m_i+m_j)\). Transfer impulse
\[
I=-2\mu (u\cdot s)\,s/|s|^2
\]
to \(i\) and \(-I\) to \(j\). Total physical linear momentum is conserved. The angular impulse is \(s\times I=0\). The kinetic energy change is \(I\cdot u+|I|^2/(2\mu)=0\). When the radii are equal both representatives use the same point and an isotropic rotation of \(u\), with impulse \(\mu(u_{\rm out}-u)\). At fixed positions both prescriptions preserve gravitational potential energy as well. The radial components in different directions can have a changing scalar sum.

The first four diagnostics are accepted events and maximum scaled errors in kinetic energy, full linear momentum and vector angular momentum. The next three are cumulative one-partner angular momentum exchange magnitude, cumulative one-partner absolute physical kinetic energy exchange and proposal count. The eighth is the maximum scaled change in the scalar sum of radial momenta. The units and scales are as in [the original component](exchange.md).

The pair rate still uses relative velocities in the common unrotated line-of-nodes frame. Both approaching and separating pairs can be reflected. An impulse is exact in its selected frame. Spatial positions and orbital phases are reassigned at each event, so a sequence of events lacks a persistent three-dimensional linear momentum vector. The conserved orbital angular momentum does use common global axes throughout. This is a test of an alternative transport prescription. The rates, angle distribution, equal-radius rule and finite shell width affect transport. Detailed balance and convergence to a three-dimensional kinetic equation remain open.

## Reproduction

On 50,000 random pairs with equal and unequal radii and masses, parallel, nearly antiparallel, zero and general angular momenta, the independent physical-vector check gave maximum scaled residual \(2.96\,10^{-15}\). The internal maximum errors were \(3.29\,10^{-15}\), \(1.07\,10^{-15}\), \(2.53\,10^{-16}\) for energy, total momentum and angular momentum, respectively. The largest scalar radial-sum change was 0.243. For a fixed coincident pair at the threshold density, the zero, ordinary and suppressed models gave 0, 9,985 and 2,495 events at Poisson means 0, 10,000 and 2,500.

Apple Clang 21.0.0, ARM64, C++17, seeds 1734 and 234. SHA-256 of impulse.hpp is 85fb69fae62d0f040f757470fb5451ca10c21f33043f0fa7b16f067c3e107511. Its included scatter.hpp has SHA-256 54029bb5703ae2101182788394b47eb5f5edadc18e06be22f2875779d022a030.

Run from the repository root.

~~~sh
clang++ -std=c++17 -Wall -Wextra -pedantic -O2 -Iclosure_2026_12_03/CODEX_exchange -x c++ -o /tmp/check-impulse-1734 - <<'CPP'
#include <array>
#include <cassert>
#include <iostream>
struct Particle {double x,p,m; std::array<double,3> L{};};
#include "impulse.hpp"
int main(){
    Scatter g(1734,1,2);
    double error=0;
    for(int k=0;k<50000;++k){
        auto draw=[&](){return Particle{2*g.uniform()+.001,500*g.uniform()-250,
            1.e5*std::pow(1.e6,g.uniform()),g.sphere()};};
        Particle i=draw(),j=draw();
        if(k%2==0) i.x=j.x;
        if(k%5==0) j.L=i.L;
        if(k%5==1) i.L=j.L={0,0,0};
        if(k%5==2) i.L={0,0,0};
        if(k%5==3) j.L=g.mix(-1,i.L,1.e-12,j.L);
        auto oldi=i,oldj=j;
        Scatter::Vec e,f;
        double a=.1+.9*g.uniform();
        g.collide(i,j,a,.2,&e,&f);
        auto state=[&](Particle x,Particle y){
            std::array<double,7> sums{};
            for(int t:{0,1}){
                auto p=t ? x:y;
                auto n=t ? e:f;
                double r=a*p.x;
                std::array<double,3> vel{};
                for(int d=0;d<3;d++){
                    int l=(d+1)%3,h=(d+2)%3;
                    vel[d]=(.2*r+p.p/a)*n[d]+(p.L[l]*n[h]-p.L[h]*n[l])/r;
                    sums[d+1]+=p.m*vel[d];
                    sums[0]+=p.m*vel[d]*vel[d];
                }
                for(int d=0;d<3;d++){
                    int l=(d+1)%3,h=(d+2)%3;
                    sums[d+4]+=p.m*r*(n[l]*vel[h]-n[h]*vel[l]);
                }
            }
            return sums;
        };
        auto u=state(oldi,oldj),v=state(i,j);
        for(int d=0;d<7;d++){
            double scale=d==0 ? u[0]:std::sqrt((i.m+j.m)*u[0]);
            if(d>=4) scale*=a*std::max(i.x,j.x);
            error=std::max(error,std::abs(u[d]-v[d])/scale);
        }
    }
    assert(error<1.e-12);
    std::cout<<"independent "<<error<<" mixed ";
    for(auto d:g.diagnostics())std::cout<<d<<" ";
    std::cout<<"\n";
    double volume=32*g.pi/3, mass=.5e6*volume;
    for(double sigma:{0.,1.,-1.}){
        Scatter trial(234,sigma,2);
        std::vector<Particle> ps{{1.,-100.,mass},{1.,100.,mass}};
        trial.step(ps,1.,1.e4*volume/(200*mass*g.sigma),0.);
        double expected=sigma==0 ? 0 : (sigma>0 ? 10000 : 2500);
        double events=trial.diagnostics()[0];
        assert(std::abs(events-expected)<=6*std::sqrt(expected));
        std::cout<<sigma<<" "<<events<<"\n";
    }
}
CPP
/tmp/check-impulse-1734
~~~
