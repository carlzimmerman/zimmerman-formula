// Conservative cold monopole, dipole and quadrupole about the fixed baryonic centre.
// Positions in kpc, velocities in km/s. All tracers carry the same positive mass.
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <vector>
#include <thread>

using Basis = std::array<double, 10>;
using Vector = std::array<double, 3>;
constexpr double sqrt15 = 1.2247448713915890491;
constexpr double sqrt3 = 1.7320508075688772935;

// Full Plummer pair potential. Each target's ordered reduction is thread-independent.
static void direct_gravity(int n, double gm, double eps, const double *x,
                           double *acc, double *self) {
    std::vector<double> px(n), py(n), pz(n);
    for (int i=0; i<n; ++i) { px[i]=x[3*i]; py[i]=x[3*i+1]; pz[i]=x[3*i+2]; }
    auto evaluate = [&](int lo, int hi) {
        for (int i=lo; i<hi; ++i) {
            const double a=px[i], b=py[i], c=pz[i];
            double pot=0, ax=0, ay=0, az=0;
#ifdef __clang__
#pragma clang loop vectorize(enable)
#endif
            for (int j=0; j<n; ++j) {
                const double dx=px[j]-a, dy=py[j]-b, dz=pz[j]-c;
                const double u=1/std::sqrt(dx*dx+dy*dy+dz*dz+eps*eps), v=u*u*u;
                pot+=u; ax+=v*dx; ay+=v*dy; az+=v*dz;
            }
            // Subtract the self term from the potential. Its force is already zero.
            self[i]=-gm*(pot-1/eps);
            acc[3*i]+=gm*ax; acc[3*i+1]+=gm*ay; acc[3*i+2]+=gm*az;
        }
    };
    const int workers=std::min(4,n);
    std::vector<std::thread> threads;
    for (int k=1; k<workers; ++k) threads.emplace_back(evaluate,n*k/workers,n*(k+1)/workers);
    evaluate(0,n/workers);
    for (auto &t:threads) t.join();
}

extern "C" int field(int count, int order, int blind, const double *params,
                    const double *x, double *acc, double *self, double *external,
                    double *s_peak) {
    const double G=params[0], a0=params[1], mb=params[2], diffuse=params[3],
        rs=params[4], turn=params[5], edge=params[6], cj=params[7], m=params[8], eps=params[9];
    const double norm=std::log1p(turn/rs)-turn/(turn+rs), rm=std::sqrt(G*mb/a0);
    const double de=std::sqrt(G*cj/a0);
    const int terms = order<0 ? 0 : (order==2 ? 10 : (order==1 ? 4 : 1));
    std::vector<int> index(count);
    std::vector<double> q(count);
    std::vector<Basis> values(count);
    std::vector<std::array<double,3>> inverse(count);
    std::iota(index.begin(),index.end(),0);
    for (int i=0; i<count; ++i) {
        const double a=x[3*i], b=x[3*i+1], c=x[3*i+2];
        const double r2=a*a+b*b+c*c;
        q[i]=std::sqrt(r2+eps*eps);
        const double v=1/q[i], v3=v*v*v;
        inverse[i]={v,v3,v3*v*v};
        values[i]={1,a,b,c, sqrt15*(a*a-r2/3),sqrt15*(b*b-r2/3),sqrt15*(c*c-r2/3),
                       sqrt3*a*b,sqrt3*a*c,sqrt3*b*c};
    }
    std::sort(index.begin(), index.end(), [&](int i,int j){return q[i]<q[j];});
    // Exclusive suffix avoids subtracting large nearly equal exterior moments.
    std::vector<Basis> outside(count);
    Basis suffix{}, inside{};
    for (int rank=count-1; rank>=0; --rank) {
        int i=index[rank];
        outside[rank]=suffix;
        for (int k=0; k<terms; ++k) {
            const int l = k==0 ? 0 : (k<4 ? 1 : 2);
            suffix[k]+=values[i][k]*inverse[i][l];
        }
    }
    *s_peak=0;
    for (int rank=0; rank<count; ++rank) {
        const int i=index[rank];
        const double a=x[3*i], b=x[3*i+1], c=x[3*i+2], y=q[i];
        double inner_slope=0, potential=0;
        Basis d{};
        for (int k=0; k<terms; ++k) {
            const int l=k==0 ? 0 : (k<4 ? 1 : 2);
            const double inner=inside[k]*inverse[i][l];
            d[k]=inner+outside[rank][k];
            potential+=values[i][k]*d[k];
            inner_slope+=(2*l+1)*values[i][k]*inner/(y*y);
            inside[k]+=values[i][k];
        }
        // Gradient of each solid harmonic plus radial derivative of the inner kernel.
        const double diagonal_mean=(d[4]+d[5]+d[6])/3;
        Vector gradient={d[1]+2*sqrt15*a*(d[4]-diagonal_mean)+sqrt3*(b*d[7]+c*d[8]),
                         d[2]+2*sqrt15*b*(d[5]-diagonal_mean)+sqrt3*(a*d[7]+c*d[9]),
                         d[3]+2*sqrt15*c*(d[6]-diagonal_mean)+sqrt3*(a*d[8]+b*d[9])};
        const double yt=std::min(y,turn);
        const double fd=(std::log1p(yt/rs)-yt/(yt+rs))/norm;
        const double psi_diff=G*diffuse*(y>=turn ? 1/y :
            1/turn+(std::log1p(y/rs)/y-std::log1p(turn/rs)/turn)/norm);
        double radial=-G*diffuse*fd/(y*y);
        double phi=-psi_diff;
        if (blind) {
            const double d2=G*m*(rank+0.5)/a0, dpol=std::sqrt(d2);
            const double s=d2/(y*y);
            *s_peak=std::max(*s_peak,s);
            if (s>=1) return 1;
            radial+=-G*mb/(y*y)+a0*s/(1-s);
            phi+=-G*mb/y+a0*dpol*std::atanh(dpol/y);
        } else if (y>=edge) {
            radial+=-G*mb/(y*y)+a0*de*de/(y*y-de*de);
            phi+=-G*mb/y+a0*de*std::atanh(de/y);
        } else {
            const double cold=mb*(y/rm)*(y/rm)/(std::hypot(0.5,y/rm)+0.5);
            radial+=G*cold/(y*y);
            phi+=-G*mb/edge+a0*de*std::atanh(de/edge)+G*(-cj/edge+cold/y+
                  mb/rm*(std::asinh(2*edge/rm)-std::asinh(2*y/rm)));
        }
        for (int j=0; j<3; ++j)
            acc[3*i+j]=G*m*(gradient[j]-inner_slope*x[3*i+j])+radial*x[3*i+j]/y;
        self[i]=-G*m*potential;
        external[i]=phi;
    }
    if (order<0) direct_gravity(count,G*m,eps,x,acc,self);
    return 0;
}
