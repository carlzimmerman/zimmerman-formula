"""HTG1 part 4: GWP14's own galaxy program with one line added: after the meetings of a step every charge that has turned gets a random push, p(r) x step of energy per mass. python3 -W ignore -B htg1_run.py FOOT M FACTOR SEED N1
p(r) = FACTOR x the power that by hand holds the bell of FROZEN_CRITERIA.md (0.12 dex less pull at the last ring); on for the last 6 Gyr. GWP14's files are read, never changed; the program with the added line is built in _external_data/htg1.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, time, json; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "closure_2026_12_23", "GWP16_light_of_lone_galaxies")]
import htg1 as H, numpy as np, ctypes as C; ARG = sys.argv[1:]; import gwp16_runs as R; from gwp16_runs import P, Q, S, T, put, num, rep, index, LAW
BIG = T.ROOT + "/_external_data/htg1"; os.makedirs(BIG, exist_ok=True)
HEATC = r"""
double HF = 0, HT0 = 0, HIN = 0; static double HP[4001]; double *hp(void) { return HP; } /* power per mass on a grid of log10 r from -1 to 3 */
static double gau(void) { double a_; while ((a_ = rnd()) <= 0) ; return sqrt(-2 * log(a_)) * cos(2 * M_PI * rnd()); }
static void heat_(int n, const double *R, double *v, double *L2, const double *m, double h, double t) { if (HF <= 0 || t < HT0) return; for (int i = 0; i < n; i++) { if (L2[i] < 0) continue; double x_ = (log10(R[i]) + 1) * 1000; if (x_ < 0) x_ = 0; if (x_ >= 4000) continue; double p_ = HF * HP[(int)x_]; if (p_ <= 0) continue;
  double s_ = sqrt(2. / 3 * p_ * h), e_ = v[i] * v[i] + L2[i] / (R[i] * R[i]), u1_ = sqrt(L2[i]) / R[i] + s_ * gau(), u2_ = s_ * gau(); v[i] += s_ * gau(); L2[i] = R[i] * R[i] * (u1_ * u1_ + u2_ * u2_); HIN += .5 * m[i] * (v[i] * v[i] + u1_ * u1_ + u2_ * u2_ - e_); } }
"""
c14 = P.change
def change(name, s): s = c14(name, s); s = rep(s, "long slow(const Par *P,", HEATC + "long slow(const Par *P,"); return rep(s, "    EVAL(t); EVEN(n, id, R, v, m,", "    heat_(n, R, v, L2, m, h, t);\n    EVAL(t); EVEN(n, id, R, v, m,")
P.change, P.BIG = change, BIG; OLDG = P.NEW[1]; g = P.build("gwp_galaxy.c", "galh.dylib", [])
g.slow.argtypes, g.slow.restype = OLDG.slow.argtypes, C.c_long; g.sg_now.restype = C.POINTER(C.c_double); g.sct_now.restype = C.c_double; g.books_reset.argtypes = [C.c_ulonglong]; g.th_now.restype = C.POINTER(C.c_int); g.hp.restype = C.POINTER(C.c_double)
for k in ("tr_now", "node_calm", "node_y", "node_q", "node_n", "al_now", "y_now", "cf_now", "wmx", "warm", "rbr"): getattr(g, k).restype = C.POINTER(C.c_double)
for k in ("books_lost", "books_thrown", "books_pool"): getattr(g, k).restype = C.c_double
P.NEW = S.NEW = (P.NEW[0], g); TG = .97779
def run(foot, M, fac, seed, n1, X=20., a=1.):
    d = H.Disc(M, foot); _, rho, p = d.warm(d.bell()); lam = H.Q * (2 - H.Q) * .75 * H.B0; x = 10 ** (np.arange(4001) / 1000. - 1); np.ctypeslib.as_array(g.hp(), (4001,))[:] = lam * np.interp(x, d.r, p, right=0.); put(g, HF=fac, HT0=7.8 / TG); C.c_double.in_dll(g, "HIN").value = 0.
    gro = Q.grown; Q.grown = lambda *z, **y: gro(*z, **{**y, "n1": n1}); keep = {}; tell_ = P.tell
    def tell(x, r, m, Rs): keep.update(r=np.array(r), m=np.array(m)); return tell_(x, r, m, Rs)
    P.tell = tell; t = time.time(); o = P.galaxy(foot, M, index(X, a), equal=1, seed=seed, **LAW); o["rr"], o["d"] = np.asarray(o["rr"]), np.asarray(o["d"]); k = np.abs(np.log10(o["rr"] / d.R)) < .1; i = o["rr"] < d.R / 3
    z = dict(foot=foot, M=M, fac=fac, seed=seed, n1=n1, ring=float(np.mean(o["d"][k])), inside=float(np.mean(o["d"][i])), given=num(g, "HIN") * H.PW / (6 / TG), asked=fac * d.need(d.bell()), sec=time.time() - t, broken=o["nbrk"])
    r, m = keep["r"], keep["m"]; z["far"] = [float(m[r < q].sum()) for q in (30, 100, 300)]; np.savez("%s/%s_%g_%g_%d_%d.npz" % (BIG, foot, M, fac, seed, n1), rr=o["rr"], d=o["d"], r=r, m=m); return z
if __name__ == "__main__":
    z = run(ARG[0], float(ARG[1]), float(ARG[2]), int(ARG[3]), int(ARG[4])); print("%(foot)s %(M).0e heating x %(fac).3g seed %(seed)d, %(n1)d parts: pull against the law at the last ring %(ring)+.3f dex, inside a third of it %(inside)+.3f; power given %(given).2e erg/s (asked %(asked).2e); %(sec).0f s" % z + "; charge inside 30, 100, 300 kpc %.3e %.3e %.3e" % tuple(z["far"]), flush=True)
    open(os.path.join(HERE, "htg1_run.jsonl"), "a").write(json.dumps(z) + "\n")
