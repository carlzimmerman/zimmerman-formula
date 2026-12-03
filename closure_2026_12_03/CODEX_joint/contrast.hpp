// Uses the parent solver's signed material maps, Plummer force and expansion.
struct ContrastGravity : CaptureGravity {
    using CaptureGravity::CaptureGravity;
    double a_scale = 0., slope = 0.;

    void field_capture(double a, double t, State &dark, State &bary, const Sink &sink) {
        CaptureGravity::field_capture(a, t, dark, bary, sink);
        if (slope == 0.) return;

        // The parent leaves the inward total peculiar acceleration times -a
        // on node[], without the compact surface. Subtract (1+1/X) times
        // the dark peculiar acceleration to recover the signed imbalance.
        std::fill(cell.begin(), cell.end(), 0.);
        add(dark, a, rho_factor);
        double mass = 0.;
        for (size_t j = 1; j < node.size(); ++j) {
            mass += cell[j-1];
            double r = radius(j), qr = r/a;
            double edge = std::abs(dark.x.back());
            double outside = qr > edge ? rho_factor*cube_diff(qr, edge) : 0.;
            double excess = mass + outside - rho_factor*qr*qr*qr;
            double s2 = r*r + eps*eps;
            node[j] = -node[j]/a - (1.+total_ratio)*G*r*excess/(s2*std::sqrt(s2));
        }
        for (State *sheet : {&dark, &bary}) {
            double coupling = sheet == &bary ? 1. : -total_ratio;
            for (size_t i = 0; i < q.size(); ++i) {
                double x = sheet->x[i], r = a*std::abs(x), u = index(r);
                int j = int(u);
                double flux = node[j] + (u-j)*(node[j+1]-node[j]);
                double s2 = r*r + eps*eps;
                if (r > sink.radius) flux += G*r*sink.mass/(s2*std::sqrt(s2));
                double y = std::abs(flux);
                double p = slope*y;
                if (y > a_scale/(slope*(1.+slope)))
                    p = 2*a_scale/(1.+std::sqrt(1.+4*a_scale/y));
                double correction = -a*coupling*std::copysign(p,flux);
                sheet->force[i] += x < 0 ? -correction : correction;
            }
        }
    }
};
