#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <stdexcept>
#include <vector>

// Include after declaring Particle. Units are Msun, physical kpc, Gyr.
struct Scatter {
    using Vec = std::array<double,3>;
    static constexpr double pi = 3.14159265358979323846;
    std::mt19937_64 rng;
    double sigma, width;
    std::vector<std::vector<int>> bins;
    std::vector<double> sums;
    std::array<double,8> diag{};

    Scatter(int seed, double sigma_cm2_g, double width_kpc)
        : rng(seed), sigma(sigma_cm2_g*1.98847e33/(3.08567758e21*3.08567758e21)),
          width(width_kpc) {
        if (!(width>0 && sigma>=0)) throw std::invalid_argument("bad scattering parameters");
        bins.resize(std::ceil(300./width));
    }
    static Vec mix(double a, const Vec& u, double b, const Vec& v) {
        return {a*u[0]+b*v[0], a*u[1]+b*v[1], a*u[2]+b*v[2]};
    }
    static Vec cross(const Vec& u, const Vec& v) {
        return {u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]};
    }
    static double square(const Vec& u) {return u[0]*u[0]+u[1]*u[1]+u[2]*u[2];}
    static double norm(const Vec& u) {return std::sqrt(square(u));}
    static Vec unit(const Vec& u) {return mix(1/norm(u),u,0,u);}
    double uniform() {return std::generate_canonical<double,53>(rng);}
    Vec sphere() {
        double z=2*uniform()-1, phi=2*pi*uniform(), s=std::sqrt(1-z*z);
        return {s*std::cos(phi),s*std::sin(phi),z};
    }
    static double speed2(const Particle& i, double a, double H) {
        double r=a*i.x, v=H*r+i.p/a;
        return v*v+square(i.L)/(r*r);
    }

    void collide(Particle& i, Particle& j, double a, double H) {
        double r=a*i.x, s=a*j.x, m=i.m, n=j.m;
        double v=H*r+i.p/a, w=H*s+j.p/a;
        Vec L=i.L, J=j.L;
        double ei=m*speed2(i,a,H), ej=n*speed2(j,a,H);
        // Work in angular coordinates L/r, a common ninety-degree rotation
        // of tangential velocities around the shared radial axis.
        Vec u=square(L)>square(J) ? L : J;
        u = square(u)>0 ? unit(u) : sphere();
        Vec other = square(L)>square(J) ? J : L;
        Vec axis=cross(u,other);
        if (square(axis)<=1.e-28*square(other)) {
            do {axis=cross(u,sphere());} while (square(axis)<1.e-20);
        }
        Vec t=unit(cross(axis,u));
        // Each component is orthogonal to its conserved weighted sum.
        double dr=std::sqrt(m*n/(m+n)), dl=std::sqrt(m*n/(m*r*r+n*s*s));
        double radial=dr*(v-w);
        Vec angular=mix(dl*s/r,L,-dl*r/s,J);
        double size=std::sqrt(radial*radial+square(angular));
        Vec draw=sphere();
        double impulse=dr*(size*draw[2]-radial);
        Vec delta=mix(size*draw[0],u,size*draw[1],t);
        delta=mix(dl*r*s,delta,-dl*r*s,angular);
        i.p+=a*impulse/m;
        j.p-=a*impulse/n;
        i.L=mix(1,L,1/m,delta);
        j.L=mix(1,J,-1/n,delta);
        double after=m*speed2(i,a,H);
        double energy=std::max(ei+ej,1.e-200);
        double pscale=std::sqrt((m+n)*energy);
        double lscale=std::sqrt((m*r*r+n*s*s)*energy);
        Vec di=mix(1,i.L,-1,L), dj=mix(1,j.L,-1,J);
        ++diag[0];
        diag[1]=std::max(diag[1],std::abs(after+n*speed2(j,a,H)-ei-ej)/energy);
        diag[2]=std::max(diag[2],std::abs(m*(H*r+i.p/a-v)+n*(H*s+j.p/a-w))/pscale);
        diag[3]=std::max(diag[3],norm(mix(m,di,n,dj))/lscale);
        diag[4]+=norm(delta);
        diag[5]+=std::abs(after-ei)/2;
        diag[7]=std::max(diag[7],norm(mix(m/r,di,n/s,dj))/pscale);
    }

    void step(std::vector<Particle>& ps, double a, double dt, double H) {
        if (sigma==0 || dt<=0) return;
        for (auto& bin:bins) bin.clear();
        for (int k=0;k<static_cast<int>(ps.size());++k) {
            double r=a*ps[k].x;
            if (ps[k].m>0 && r>0 && r<300.) bins[int(r/width)].push_back(k);
        }
        for (int b=0;b<static_cast<int>(bins.size());++b) {
            const auto& bin=bins[b];
            int count=static_cast<int>(bin.size());
            if (count<2) continue;
            double low=b*width,high=std::min(300.,(b+1)*width);
            double volume=4*pi/3*(high*high*high-low*low*low);
            double max2=0, mass=0;
            sums.clear();
            for (int idx:bin) {
                max2=std::max(max2,speed2(ps[idx],a,H));
                mass+=ps[idx].m;
                sums.push_back(mass);
            }
            double time=0;
            while (max2>0) {
                double maxspeed=std::sqrt(max2);
                double rate=(count-1)*mass*sigma*maxspeed/volume;
                if (!std::isfinite(rate)) throw std::runtime_error("invalid scattering rate");
                time+=-std::log1p(-uniform())/rate;
                if (time>=dt) break;
                ++diag[6];
                int f=std::lower_bound(sums.begin(),sums.end(),uniform()*mass)-sums.begin();
                int g=std::uniform_int_distribution<int>(0,count-2)(rng);
                if (g>=f) ++g;
                Particle& i=ps[bin[f]];
                Particle& j=ps[bin[g]];
                double r=a*i.x,s=a*j.x;
                double vr=H*(r-s)+(i.p-j.p)/a;
                double rel2=vr*vr+square(mix(1/r,i.L,-1/s,j.L));
                double cut=2*maxspeed*uniform();
                if (cut*cut>=rel2) continue;
                collide(i,j,a,H);
                max2=std::max({max2,speed2(i,a,H),speed2(j,a,H)});
            }
        }
    }
    std::vector<double> diagnostics() {return {diag.begin(),diag.end()};}
};
