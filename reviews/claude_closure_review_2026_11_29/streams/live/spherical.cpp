// Each mass label keeps its own orbital plane. Radius-only forces exert zero torque.
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

extern "C" int evolve(int n, int nstep, int stride, double dt, const double* p,
                      const double* initial, const int* exterior, double* curve,
                      double* diagnostics, double* residence, double* first_accel, double* continuous) {
    const double G=p[0], a0=p[1], compact=p[2], diffuse=p[3], rs=p[4], turn=p[5],
                 edge=p[6], mass=p[8], eps=p[9], ramp=p[10], dt_gyr=8./nstep;
    const double norm=std::log1p(turn/rs)-turn/(rs+turn);
    const double outer_log=std::log1p(turn/rs)/turn, gm=G*mass;
    std::vector<double> x(n), y(n,0), vx(n), vy(n), q(n), acc(n), initial_j(n), d(n);
    std::vector<int> sorted(n), hits(n,0);
    std::iota(sorted.begin(),sorted.end(),0);
    for(int i=0;i<n;++i) {
        x[i]=initial[3*i]; vx[i]=initial[3*i+1]; vy[i]=initial[3*i+2];
        initial_j[i]=x[i]*vy[i];
        d[i]=std::sqrt(gm*(i+.5)/a0);
    }
    double max_s=0, energy0=0, escale=0, residual=0, work=0, previous_field=0,
           previous_amp=0, max_j_error=0, max_initial_j=0;
    int late=0;
    for(int it=0;it<=nstep;++it) {
        const bool output=it%stride==0;
        const double time=it*dt_gyr, u=std::min(1.,time/ramp), amp=u*u*(3-2*u);
        const bool need_field=output || previous_amp<1;
        for(int i=0;i<n;++i) q[i]=std::sqrt(x[i]*x[i]+y[i]*y[i]+eps*eps);
        std::sort(sorted.begin(),sorted.end(),[&](int i,int j){return q[i]<q[j];});
        double U=0, kinetic=0, phi=0, energy_abs=0;
        for(int rank=0;rank<n;++rank) {
            const int i=sorted[rank]; const double r=q[i], inv=1/r, s=d[rank]*d[rank]*inv*inv;
            max_s=std::max(max_s,s);
            if(s>=1){ diagnostics[0]=max_s;return 1; }
            const bool interior=r<turn;
            const double logr=interior ? std::log1p(r/rs) : 0.;
            const double diff=interior ? diffuse*(logr-r/(r+rs))/norm : diffuse;
            acc[i]=(-G*(compact+diff+mass*rank)*inv*inv+amp*a0*s/(1-s))*inv;
            if(it==0) first_accel[i]=acc[i]*x[i];
            const double pol=need_field ? a0*d[rank]*std::atanh(d[rank]*inv): 0.;
            U+=pol;
            if(output) {
                const double psi=G*diffuse*(interior ? 1/turn+(logr*inv-outer_log)/norm : inv);
                // Each pair contributes once: the label at larger q bears the pair energy.
                const double pair=-gm*rank*inv, external=-G*compact*inv-psi+amp*pol;
                phi+=pair+external; energy_abs+=-pair+std::abs(external);
            }
        }
        if(it) {
            for(int i=0;i<n;++i) {
                vx[i]+=.5*dt*acc[i]*x[i]; vy[i]+=.5*dt*acc[i]*y[i];
            }
            work+=(amp-previous_amp)*(U+previous_field)/2;
        }
        previous_field=U;previous_amp=amp;
        if(output) {
            double* row=curve+(it/stride)*10;
            row[0]=time; row[9]=amp;
            if(time>4) ++late;
            for(int i=0;i<n;++i) {
                const double r2=x[i]*x[i]+y[i]*y[i];
                const bool inside=r2<edge*edge;
                row[1]+=r2<.25*.25*edge*edge; row[2]+=r2<.5*.5*edge*edge; row[3]+=inside;
                row[4]+=inside && exterior[i]; row[5]+=inside && initial[3*i]>=edge;
                row[6]+=r2<turn*turn;
                if(time>4 && inside) ++hits[i];
                kinetic+=.5*(vx[i]*vx[i]+vy[i]*vy[i]);
                max_j_error=std::max(max_j_error,std::abs(x[i]*vy[i]-y[i]*vx[i]-initial_j[i]));
                max_initial_j=std::max(max_initial_j,initial_j[i]);
            }
            if(it==0) {energy0=kinetic+phi;escale=kinetic+energy_abs;}
            row[7]=work/n;row[8]=(kinetic+phi-energy0-work)/escale;
            residual=std::max(residual,std::abs(row[8]));
        }
        if(it<nstep) {
            for(int i=0;i<n;++i) {
                vx[i]+=.5*dt*acc[i]*x[i]; vy[i]+=.5*dt*acc[i]*y[i];
                const double dx=dt*vx[i], dy=dt*vy[i], xx=x[i]+dx, yy=y[i]+dy;
                if(it>=nstep/2) {
                    // Exact time fraction of this kick-drift-kick straight drift inside the edge.
                    const double r0=x[i]*x[i]+y[i]*y[i], r1=xx*xx+yy*yy, b2=edge*edge;
                    double frac=0.;
                    if(r0<b2 && r1<b2) frac=1.;
                    else if(r0<b2 || r1<b2 || (x[i]*dx+y[i]*dy<0 && xx*dx+yy*dy>0)) {
                        const double len2=dx*dx+dy*dy;
                        if(len2>0) {
                            const double tmin=-(x[i]*dx+y[i]*dy)/len2;
                            const double cross=x[i]*dy-y[i]*dx, depth=b2-cross*cross/len2;
                            if(depth>0) {
                                const double width=std::sqrt(depth/len2);
                                frac=std::max(0.,std::min(1.,tmin+width)-std::max(0.,tmin-width));
                            }
                        }
                    }
                    continuous[i]+=frac/(nstep/2);
                }
                x[i]=xx; y[i]=yy;
            }
        }
    }
    for(int i=0;i<n;++i) residence[i]=hits[i]/double(late);
    diagnostics[0]=max_s;diagnostics[1]=residual;diagnostics[2]=max_j_error/max_initial_j;
    return 0;
}
