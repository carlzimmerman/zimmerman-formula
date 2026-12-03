// Relax the baryon flux on the fixed physical gravity mesh. The compact
// surface and the exterior monopole are advanced separately, exactly as
// the parent treats the two contributions in the instantaneous force.
struct ContrastGravity : CaptureGravity {
    using CaptureGravity::CaptureGravity;
    double a_scale, slope;  // slope slot stores the delay in Gyr
    double previous = -1., compact = 0., monopole = 0.;
    Vec lag;
    double smooth(double r) const {
        double s = r*r+eps*eps;
        return G*r/(s*std::sqrt(s));
    }
    void field_capture(double a, double t, State &dark, State &bary, const Sink &sink) {
        CaptureGravity::field_capture(a,t,dark,bary,sink);
        std::fill(cell.begin(),cell.end(),0.);
        add(dark,a,rho_factor);
        double w = slope==0. ? 1. : previous<0. ? 0. : -std::expm1(-(t-previous)/slope);
        previous = t;
        size_t populated = lag.size();
        lag.resize(std::max(populated,node.size()));
        double dm = 0.;
        double edge = std::abs(dark.x.back());
        double be = std::abs(bary.x.back());
        double exterior = rho_factor*total_ratio*(q.back()*q.back()*q.back()-be*be*be)-sink.mass;
        for (size_t j=1; j<lag.size(); ++j) {
            double r = radius(j), u = r/a, soft = smooth(r);
            if (j>=populated) lag[j] = monopole*soft;
            double target = exterior*soft;
            if (j<node.size()) {
                dm += cell[j-1];
                double outside = u>edge ? rho_factor*cube_diff(u,edge) : 0.;
                target = -node[j]/a - soft*(dm+outside-rho_factor*u*u*u);
            }
            lag[j] = (1.-w)*lag[j]+w*target;
        }
        compact = (1.-w)*compact+w*sink.mass;
        monopole = (1.-w)*monopole+w*exterior;
        for (size_t i=0; i<q.size(); ++i) {
            double x = bary.x[i], r = a*std::abs(x), u = index(r);
            int j = int(u);
            double y = lag[j]+(u-j)*(lag[j+1]-lag[j]);
            if (r>sink.radius) y += compact*smooth(r);
            if (r==0. || y==0.) continue;
            double m = std::abs(y)*r*r/G, b=250.*std::sqrt(std::cbrt(m/5.e10));
            double force = std::sqrt(std::abs(y)*a_scale)*
                ((b+1430.)*std::atan(r/(b+1430.))-b*std::atan(r/b))/r;
            bary.force[i] -= a*std::copysign(force,x*y);
        }
    }
    void save(const char* path) const {
        std::ofstream out(std::string(path)+".flux",std::ios::binary);
        out.write(reinterpret_cast<const char*>(&compact),sizeof(double));
        for (size_t j=1; j<lag.size(); ++j) {
            double r = radius(j);
            double pair[] = {r,lag[j]/smooth(r)};
            out.write(reinterpret_cast<const char*>(pair),sizeof(pair));
        }
        if (!out.good()) throw std::runtime_error("flux output failed");
    }
};
