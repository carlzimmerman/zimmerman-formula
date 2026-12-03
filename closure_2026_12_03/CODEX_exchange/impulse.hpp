#pragma once
#define Scatter ScatterBase
#include "scatter.hpp"
#undef Scatter

// The signed parameter chooses a rate model. A negative sign enables
// suppression in dense shells, with a positive scattering cross section.
struct Scatter : ScatterBase {
    bool attenuate;
    Scatter(int seed, double sigma_cm2_g, double width_kpc)
        : ScatterBase(seed,std::abs(sigma_cm2_g),width_kpc),
          attenuate(sigma_cm2_g<0) {}

    static double dot(const Vec& u, const Vec& v) {
        return u[0]*v[0]+u[1]*v[1]+u[2]*v[2];
    }
    Vec perpendicular(const Vec& normal) {
        Vec u;
        do {u=cross(normal,sphere());} while (square(u)<1.e-20);
        return unit(u);
    }
    Vec nodes(const Vec& L, const Vec& J) {
        if (square(L)==0) return square(J)==0 ? sphere() : perpendicular(unit(J));
        if (square(J)==0) return perpendicular(unit(L));
        Vec u=unit(L), axis=cross(u,unit(J));
        if (square(axis)<1.e-28) return perpendicular(u);
        // Reorthogonalize against L when the planes are nearly parallel.
        axis=unit(mix(1,axis,-dot(axis,u),u));
        return mix(uniform()<.5 ? -1 : 1,axis,0,axis);
    }
    Vec rotate(const Vec& e, const Vec& L, double angle) {
        Vec t=square(L)==0 ? perpendicular(e) : unit(cross(L,e));
        return unit(mix(std::cos(angle),e,std::sin(angle),t));
    }
    static Vec velocity(const Particle& u, const Vec& e, double a, double H) {
        double r=a*u.x;
        return mix(H*r+u.p/a,e,1/r,cross(u.L,e));
    }

    // The optional arguments expose the event frame to the independent checks.
    void collide(Particle& i, Particle& j, double a, double H,
                 Vec* frame1=nullptr, Vec* frame2=nullptr) {
        double r=a*i.x, s=a*j.x, m=i.m, n=j.m;
        Vec e=nodes(i.L,j.L), f=e;
        if (r!=s) {
            double limit=std::min(.5,width/(2*std::max(r,s)));
            double angle=(2*uniform()-1)*limit;
            if (uniform()<.5) e=rotate(e,i.L,angle);
            else f=rotate(f,j.L,angle);
        }
        if (frame1) *frame1=e;
        if (frame2) *frame2=f;
        Vec u=velocity(i,e,a,H), v=velocity(j,f,a,H);
        Vec relative=mix(1,u,-1,v);
        double reduced=m*n/(m+n);
        Vec sep=mix(r,e,-s,f);
        Vec impulse;
        if (r==s || square(sep)==0) {
            // A common point has no preferred separation vector.
            impulse=mix(reduced*norm(relative),sphere(),-reduced,relative);
        } else {
            impulse=mix(-2*reduced*dot(relative,sep)/square(sep),sep,0,sep);
        }
        Vec L=i.L,J=j.L;
        double ei=m*speed2(i,a,H),ej=n*speed2(j,a,H);
        i.p+=a*dot(impulse,e)/m;
        j.p-=a*dot(impulse,f)/n;
        i.L=mix(1,L,r/m,cross(e,impulse));
        j.L=mix(1,J,-s/n,cross(f,impulse));
        Vec du=mix(1,velocity(i,e,a,H),-1,u);
        Vec dv=mix(1,velocity(j,f,a,H),-1,v);
        Vec dL=mix(1,i.L,-1,L), dJ=mix(1,j.L,-1,J);
        double after=m*speed2(i,a,H),energy=std::max(ei+ej,1.e-200);
        double pscale=std::sqrt((m+n)*energy), lscale=std::sqrt((m*r*r+n*s*s)*energy);
        ++diag[0];
        diag[1]=std::max(diag[1],std::abs(after+n*speed2(j,a,H)-ei-ej)/energy);
        diag[2]=std::max(diag[2],norm(mix(m,du,n,dv))/pscale);
        diag[3]=std::max(diag[3],norm(mix(m,dL,n,dJ))/lscale);
        diag[4]+=m*norm(dL);
        diag[5]+=std::abs(after-ei)/2;
        diag[7]=std::max(diag[7],std::abs(m*dot(e,du)+n*dot(f,dv))/pscale);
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
            double factor = attenuate ? 1 / std::pow(1 + mass/(1.e6*volume),2) : 1.;
            double time=0;
            while (max2>0) {
                double maxspeed=std::sqrt(max2);
                double rate=(count-1)*mass*sigma*factor*maxspeed/volume;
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
};
