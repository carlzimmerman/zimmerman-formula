#!/usr/bin/env python3
"""NWT20: copy CLASS 3.3.4 to a scratch folder (argv[1] = its source tree, argv[2] = target), add the extra pull between cold and cold (a_cc) and
between cold and baryons (a_cb) to the Newtonian-gauge equations, build with one job.  Strengths are read from the environment variable NWT20:
ln a nodes and values.  Nothing is written in the repository."""
import sys, os, shutil, subprocess
src, dst = sys.argv[1], sys.argv[2]
if os.path.exists(dst): sys.exit("target exists")
shutil.copytree(src, dst); f = os.path.join(dst, "source/perturbations.c"); s = open(f).read()
def rep(old, new):
    global s
    assert s.count(old) == 1, (s.count(old), old); s = s.replace(old, new)
FUN = r'''
/* NWT20: extra pull, piecewise linear in ln a, flat outside the nodes; env NWT20="cc1 cc2 cc3 cc4 cb1 cb2" */
static volatile double nwt20_v[6]; static volatile int nwt20_init = 0;
static double nwt20_lin(double x, const double *X, const double *Y, int n) {
  int i; if (x <= X[0]) return Y[0];
  for (i = 1; i < n; i++) if (x <= X[i]) return Y[i-1] + (Y[i]-Y[i-1])*(x-X[i-1])/(X[i]-X[i-1]);
  return Y[n-1]; }
static void nwt20_get(double a, double *cc, double *cb) {
  if (!nwt20_init) { double v[6] = {0.,0.,0.,0.,0.,0.}; int i; char *e = getenv("NWT20");   /* D3: every thread writes the same values */
    if (e) sscanf(e, "%lf %lf %lf %lf %lf %lf", v,v+1,v+2,v+3,v+4,v+5); for (i=0;i<6;i++) nwt20_v[i]=v[i]; nwt20_init = 1; }
  double Xc[4] = {-log(1.0e4), -log(2000.), -log(800.), -log(100.)}, Xb[2] = {-log(3000.), -log(500.)}; double x = log(a);
  double w[6]; int j; for (j=0;j<6;j++) w[j]=nwt20_v[j]; *cc = nwt20_lin(x, Xc, w, 4); *cb = nwt20_lin(x, Xb, w+4, 2);
  *cc += 1.e-6; *cb += 1.e-6;   /* D3: never exactly zero, so that the solver's sparse Jacobian always holds these entries */ }

int perturbations_derivs('''
i = s.rindex("int perturbations_derivs("); s = s[:i] + FUN.lstrip("\n") + s[i + len("int perturbations_derivs("):]
rep("    /** - ---> baryon velocity (depends on tight-coupling approximation=tca) */\n", r'''    double nwt20_c = 0., nwt20_b = 0.;
    if ((ppt->gauge == newtonian) && (pba->has_cdm == _TRUE_)) {
      double cc, cb; nwt20_get(a, &cc, &cb);
      double S = 1./(1. + a_prime_over_a*a_prime_over_a/k2); S = S*S;  /* D3: steeper cut at the horizon */
      double rc = pvecback[pba->index_bg_rho_cdm]*y[pv->index_pt_delta_cdm], rb = pvecback[pba->index_bg_rho_b]*delta_b;
      nwt20_c = -1.5*a2*S*(cc*rc + cb*rb); nwt20_b = -1.5*a2*S*cb*rc;
    }
    /** - ---> baryon velocity (depends on tight-coupling approximation=tca) */
''')
rep("        + R*pvecthermo[pth->index_th_dkappa]*(theta_g-theta_b);\n\n      if (pth->has_idm_b",
    "        + R*pvecthermo[pth->index_th_dkappa]*(theta_g-theta_b) + nwt20_b;\n\n      if (pth->has_idm_b")
rep("         +R*ppw->tca_slip)/(1.+R)\n        +metric_euler;", "         +R*ppw->tca_slip + nwt20_b)/(1.+R)\n        +metric_euler;")
rep("s2_squared*ppw->tca_shear_g)+(1.+R)/R*metric_euler;", "s2_squared*ppw->tca_shear_g)+(1.+R)/R*metric_euler + nwt20_b/R;")
rep("- a_prime_over_a*y[pv->index_pt_theta_cdm] + metric_euler; /* cdm velocity */", "- a_prime_over_a*y[pv->index_pt_theta_cdm] + metric_euler + nwt20_c; /* cdm velocity */")
rep("dy[pv->index_pt_delta_cdm] = -(y[pv->index_pt_theta_cdm]+metric_continuity); /* cdm density */\n\n        dy", "dy[pv->index_pt_delta_cdm] = -(y[pv->index_pt_theta_cdm]+metric_continuity) - 3.*a_prime_over_a*nwt20_c/k2; /* cdm density; D3: the carrier's pressure keeps energy conserved */\n\n        dy")
i = s.index("    /** - ---> baryon velocity (depends"); j = s.index("    if (ppw->approx", i)
s = s[:j] + "    dy[pv->index_pt_delta_b] -= 3.*a_prime_over_a*nwt20_b/k2;   /* D3 */\n" + s[j:]
open(f, "w").write(s)
shutil.rmtree(os.path.join(dst, "build"), ignore_errors=True)
r = subprocess.run(["nice", "-n", "10", "make", "-j1", "class"], cwd=dst, capture_output=True, text=True)
print(r.stdout[-300:], r.stderr[-600:]); sys.exit(r.returncode)
