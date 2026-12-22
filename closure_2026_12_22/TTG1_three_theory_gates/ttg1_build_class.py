#!/usr/bin/env python3
"""TTG1: copy CLASS 3.3.4 to a scratch folder (argv[1] = source tree, argv[2] = target) and put the action's linear equations into its Newtonian gauge.  Nothing is written in the repository.
The law's field u (eta of the action) obeys, on scales inside the horizon,   k^2 u (1 + a^2 W T/(4 k^2)) = - 4 pi G a^2 rho_b delta_b W,
W = mean slope of the law at the web's typical pull, T = second derivative of the range term. Both come from a table: env TTG1_TAB, first line n and a floor, then ln a, W, T/4 [1/Mpc^2].
Metric felt by light, neutrinos, baryons: psi = psi_G + u, phi = phi_G + u (no slip added). Cold dark energy: Euler equation with psi_G only. CLASS's own phi variable stays phi_G and keeps its own equation.
u is an algebraic function of delta_b, so its time derivative (ISW) is exact.  Build pattern: NWT20 build_class.py (credit)."""
import sys, os, shutil, subprocess
src, dst = sys.argv[1], sys.argv[2]
if os.path.exists(dst): sys.exit("target exists")
shutil.copytree(src, dst); f = os.path.join(dst, "source/perturbations.c"); s = open(f).read()
def rep(old, new, n=1):
    global s
    assert s.count(old) == n, (s.count(old), old); s = s.replace(old, new)
FUN = r'''/* TTG1 table: ln a, ln W, ln(T/4); loaded once before the wavenumbers are shared out */
#include <ctype.h>
static int ttg1_n = 0; static double ttg1_x[5000], ttg1_w[5000], ttg1_t[5000], ttg1_floor = 0.;
static int ttg1_load(void) {
  char *e = getenv("TTG1_TAB"); FILE *q; int i; double w, t; ttg1_n = 0;
  if ((e == NULL) || (e[0] == '\0')) return 0;
  q = fopen(e, "r"); if (q == NULL) { fprintf(stderr, "TTG1: no table %s\n", e); exit(3); }
  if (fscanf(q, "%d %lf", &i, &ttg1_floor) != 2 || i > 5000 || i < 2) { fprintf(stderr, "TTG1: bad table\n"); exit(3); }
  for (int j = 0; j < i; j++) { if (fscanf(q, "%lf %lf %lf", ttg1_x + j, &w, &t) != 3) { fprintf(stderr, "TTG1: bad table\n"); exit(3); } ttg1_w[j] = log(w); ttg1_t[j] = log(t); }
  fclose(q); ttg1_n = i; return 0; }
/* u / delta_b at ln a = x; rb1 = CLASS density of baryons times a^3 */
static double ttg1_A(double x, double k2, double rb1) {
  int n = ttg1_n; double d = (ttg1_x[n-1] - ttg1_x[0]) / (n - 1), g = (x - ttg1_x[0]) / d; int i = (int)g; if (g < 0) i = 0; if (i > n - 2) i = n - 2; g -= i;
  double W = exp(ttg1_w[i] + g * (ttg1_w[i+1] - ttg1_w[i])), T = exp(ttg1_t[i] + g * (ttg1_t[i+1] - ttg1_t[i])), a = exp(x);
  return -1.5 * rb1 / a * (W / (k2 + a * a * W * T) + ttg1_floor / k2); }

int perturbations_init('''
i = s.index("int perturbations_init("); s = s[:i] + FUN + s[i + len("int perturbations_init("):]
rep("  /** - perform preliminary checks */\n\n  if (ppt->has_perturbations == _FALSE_) {", "  ttg1_load();\n\n  /** - perform preliminary checks */\n\n  if (ppt->has_perturbations == _FALSE_) {")
rep("+ 1.5 * (a2/k2) * ppw->rho_plus_p_theta;\n\n      /* eventually, infer radiation", r'''+ 1.5 * (a2/k2) * ppw->rho_plus_p_theta;

      ppw->ttg_u = 0.; ppw->ttg_up = 0.;   /* TTG1 */
      if (ttg1_n > 0) {
        double x = log(a), rb1 = ppw->pvecback[pba->index_bg_rho_b]*a2*a, A = ttg1_A(x, k2, rb1), dA = (ttg1_A(x+1.e-3, k2, rb1) - ttg1_A(x-1.e-3, k2, rb1))/2.e-3*a_prime_over_a;
        double db = y[ppw->pv->index_pt_delta_b], tb = y[ppw->pv->index_pt_theta_b];
        ppw->ttg_u = A*db; ppw->ttg_up = (dA*db + A*(-tb + 3.*ppw->pvecmetric[ppw->index_mt_phi_prime]))/(1. - 3.*A);
        ppw->pvecmetric[ppw->index_mt_psi] += ppw->ttg_u; ppw->pvecmetric[ppw->index_mt_phi_prime] += ppw->ttg_up;
      }

      /* eventually, infer radiation''')
rep("(y[ppw->pv->index_pt_phi]-pvecmetric[ppw->index_mt_psi])", "(y[ppw->pv->index_pt_phi]+ppw->ttg_u-pvecmetric[ppw->index_mt_psi])", 2)
rep("(pvecmetric[ppw->index_mt_psi]-y[ppw->pv->index_pt_phi])", "(pvecmetric[ppw->index_mt_psi]-y[ppw->pv->index_pt_phi]-ppw->ttg_u)", 2)
rep("          y[ppw->pv->index_pt_phi] + pvecmetric[ppw->index_mt_psi];", "          y[ppw->pv->index_pt_phi] + ppw->ttg_u + pvecmetric[ppw->index_mt_psi];")
rep("_set_source_(ppt->index_tp_phi) = y[ppw->pv->index_pt_phi];", "_set_source_(ppt->index_tp_phi) = y[ppw->pv->index_pt_phi] + ppw->ttg_u;")
rep("_set_source_(ppt->index_tp_phi_prime) = dy[ppw->pv->index_pt_phi];", "_set_source_(ppt->index_tp_phi_prime) = dy[ppw->pv->index_pt_phi] + ppw->ttg_up;")
rep("      phi = y[ppw->pv->index_pt_phi];", "      phi = y[ppw->pv->index_pt_phi] + ppw->ttg_u;")
rep("+ metric_euler; /* cdm velocity */", "+ metric_euler - k2*ppw->ttg_u; /* cdm velocity; TTG1: the cold part does not feel u */")
rep("      dy[pv->index_pt_phi] = pvecmetric[ppw->index_mt_phi_prime];", "      dy[pv->index_pt_phi] = pvecmetric[ppw->index_mt_phi_prime] - ppw->ttg_up;")
i = s.index("int perturbations_rsa_delta_and_theta("); j = s.index("  /* synchronous gauge */", i); b = s[i:j]; assert b.count("y[ppw->pv->index_pt_phi]") == 3; s = s[:i] + b.replace("y[ppw->pv->index_pt_phi]", "(y[ppw->pv->index_pt_phi]+ppw->ttg_u)") + s[j:]
open(f, "w").write(s)
g = os.path.join(dst, "include/perturbations.h"); t = open(g).read(); k = "struct perturbations_workspace\n{\n"; assert t.count(k) == 1; open(g, "w").write(t.replace(k, k + "\n  double ttg_u;  /**< TTG1: the law's field */\n  double ttg_up; /**< TTG1: its conformal-time derivative */\n"))
shutil.rmtree(os.path.join(dst, "build"), ignore_errors=True)
r = subprocess.run(["nice", "-n", "10", "make", "-j3", "class"], cwd=dst, capture_output=True, text=True)
print(r.stdout[-200:], r.stderr[-900:]); sys.exit(r.returncode)
