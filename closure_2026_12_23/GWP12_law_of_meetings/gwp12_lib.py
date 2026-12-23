"""GWP12 library: one law of meetings in place of every rule by hand (FROZEN_CRITERIA.md section 2). Only calm charge meets calm charge, at the rate density x KX x relative speed w.
Below WB the two part with REST w, the rest of the motion becomes warmth inside them. From WB on both turn free for good and the push's energy at their places goes into their motion against each other.
The programs are GWP9's (state carried by each charge) with the loss, the pools, the throws and the change of state taken out and the meetings put in; each replaced line is found exactly once.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, subprocess, math, ctypes as C; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); sys.path[:0] = [os.path.join(ROOT, "closure_2026_12_23", "GWP9_switch_that_follows_the_depth"), os.path.join(ROOT, "closure_2026_12_22", "GWP1_push_that_gives_way")]
import gwp9s_lib as S, numpy as np; W7, W4, W5, L, T, Q, FT, GG, fine = S.W7, S.W7.W4, S.W7.W5, S.L, S.T, S.Q, S.FT, S.GG, S.fine; arr, num, put = S.arr, S.num, S.put
BIG = T.ROOT + "/_external_data/gwp12"; [os.makedirs(BIG + x, exist_ok=True) for x in ("/cl", "/gal")]; CM2G = 2.0891e-10  # 1 cm^2/g in kpc^2/Msun
END = "GWP12; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
MEET = r"""
double KX = 0, WB = 1e9, REST = 0, CHAIN = 0, BINS = 1, FREES = 1, HEAT = 0, GAIN = 0, NSOFT = 0, NBRK = 0, ODDS = 0; static double WMX[NSH], WARM[NSH], RBR[NSH]; static int LST_[NSH];
double *wmx(void) { return WMX; } double *warm(void) { return WARM; } double *rbr(void) { return RBR; } void meet0(void) { HEAT = GAIN = NSOFT = NBRK = ODDS = 0; memset(WMX, 0, sizeof WMX); memset(WARM, 0, sizeof WARM); memset(RBR, 0, sizeof RBR); }
/* every pair of calm shells of a place (10 per cent in radius, over BINS) meets with the odds KX w h / volume times the heavier one's charge; the heavier one is changed with the odds of the two charges */
#define TURN(n, id, r, v, m, V, sg, h, SIDE2, SET) { for (int s_ = 0; s_ < n; s_++) { int i = id[s_]; DF[i] = 0; YB[i] = YI[i]; A1_[i] = NPU[i]; } double st_ = pow(1.1, 1. / BINS), hi_ = .02 * st_, lo_ = 0; for (int s_ = 0; s_ < n; ) { while (r[id[s_]] >= hi_) { lo_ = hi_; hi_ *= st_; } int e_ = s_, N_ = 0; double mm_ = 0, um_ = 0, sm_ = 0, su_ = 0; \
  while (e_ < n && r[id[e_]] < hi_) { int i = id[e_++]; if (CF[i] > .5 || CHAIN > .5) { LST_[N_++] = i; if (m[i] > mm_) mm_ = m[i]; sm_ += m[i]; su_ += m[i] * v[i]; } } \
  if (N_ > 1) { su_ /= sm_; for (int k_ = 0; k_ < N_; k_++) { int i = LST_[k_]; double u_ = v[i] - su_, q_ = sqrt(u_ * u_ + (SIDE2)); if (q_ > um_) um_ = q_; } double left_ = .5 * N_ * (N_ - 1.) * KX * mm_ * (h) / (4. / 3 * M_PI * (hi_ * hi_ * hi_ - lo_ * lo_ * lo_)); if (4 * left_ * um_ / N_ > ODDS) ODDS = 4 * left_ * um_ / N_; \
    while (left_ > 0 && um_ > 0) { double wm_ = 2 * um_; if (left_ * wm_ < 1 && rnd() > left_ * wm_) break; left_ -= 1 / wm_; int a_ = LST_[(int)(rnd() * N_)], d_ = LST_[(int)(rnd() * N_)]; if (a_ == d_) { left_ += 1 / wm_; continue; } int ca_ = CF[a_] > .5, cd_ = CF[d_] > .5; if (!ca_ && !cd_) continue; if (m[a_] > m[d_]) { int z_ = a_; a_ = d_; d_ = z_; z_ = ca_; ca_ = cd_; cd_ = z_; } double ta_, td_; { int i = a_; ta_ = sqrt(SIDE2); } { int i = d_; td_ = sqrt(SIDE2); } \
      double ph_ = 2 * M_PI * rnd(), t1_ = td_ * cos(ph_), t2_ = td_ * sin(ph_), x_ = v[a_] - v[d_], w2_ = x_ * x_ + (ta_ - t1_) * (ta_ - t1_) + t2_ * t2_, w_ = sqrt(w2_); if (rnd() * wm_ * mm_ > w_ * m[d_]) continue; int br_ = w_ >= WB; if (!(ca_ && cd_) && !(CHAIN > .5 && br_)) continue; \
      int hit_ = rnd() * m[d_] < m[a_]; if (w_ > WMX[a_]) WMX[a_] = w_; if (hit_ && w_ > WMX[d_]) WMX[d_] = w_; double p2_; if (br_) { double y_ = (ca_ ? YI[a_] : 0) + (cd_ ? YI[d_] : 0); p2_ = w2_ + 4 * y_ * FREES; GAIN += m[a_] * y_; NBRK += m[a_]; } else { p2_ = REST * REST * w2_; HEAT += .25 * m[a_] * (w2_ - p2_); NSOFT += m[a_]; } \
      double p_ = .5 * sqrt(p2_), mu_ = 2 * rnd() - 1, sn_ = sqrt(1 - mu_ * mu_), ps_ = 2 * M_PI * rnd(), C0_ = .5 * (v[a_] + v[d_]), C1_ = .5 * (ta_ + t1_), C2_ = .5 * t2_, n1_ = sn_ * cos(ps_), n2_ = sn_ * sin(ps_); \
      for (int z_ = 0; z_ < 2; z_++) { if (z_ && !hit_) continue; int i = z_ ? d_ : a_; double sg_ = z_ ? -1 : 1, u1_ = C1_ + sg_ * p_ * n1_, u2_ = C2_ + sg_ * p_ * n2_, l2 = u1_ * u1_ + u2_ * u2_, q_; v[i] = C0_ + sg_ * p_ * mu_; SET; q_ = sqrt((v[i] - su_) * (v[i] - su_) + l2); if (q_ > um_) um_ = q_; if (!br_) WARM[i] += .125 * (w2_ - p2_); else if (CF[i] > .5) { CF[i] = 0; DF[i] = -m[i]; RBR[i] = r[i]; } } } } s_ = e_; } }
/* the depth itself moved while charges broke free: half of that is owed too, and those that broke pay it from their own motion */
#define EVEN(n, id, r, v, m, SIDE2, SCALE) { for (int s_ = 0; s_ < n; s_++) { int i = id[s_]; if (DF[i] != 0) { double k_ = .5 * m[i] * (v[i] * v[i] + (SIDE2)), o_ = .5 * DF[i] * (YI[i] - YB[i]) * FREES; if (k_ > 0) { double q_ = 1 - o_ / k_, z = sqrt(q_ > 0 ? q_ : 0); v[i] *= z; SCALE; GAIN -= o_; } } } }
"""
rep = S.rep
def change(name, s):
    s = S.change(name, s); a, b = s.index("/* every shell goes toward the state"), s.index("#define NM 20000" if name == "gwp_galaxy.c" else "static inline double p8(double x)"); s = s[:a] + MEET + s[b:]
    if name == "gwp_galaxy.c":
        s = rep(s, "if (L2[i] > 0) L2[i] *= z * z)", "{ L2[i] = R[i] * R[i] * l2; met[i] = 1; })"); s = rep(s, "EVEN(n, id, R)", "EVEN(n, id, R, v, m, L2[i] > 0 ? L2[i] / (R[i] * R[i]) : 0, if (L2[i] > 0) L2[i] *= z * z)")
        s = rep(s, "CF[j] = 1 / (1 + pow(SG[j] / SCT, 8));", "CF[j] = 1;"); s = rep(s, "exp(-h / tau * CF[i])", "1"); return s + BOX
    s = rep(s, "L[i] *= z)", "{ L[i] = r[i] * sqrt(l2); st[i] = 2; })"); s = rep(s, "EVEN(nc, o, r)", "EVEN(nc, o, r, v, m, L[i] * L[i] / (r[i] * r[i]), L[i] *= z)"); s = rep(s, "CF[j] = 1 / (1 + p8(sg[j] / SCT));", "CF[j] = 1;"); return rep(s, "exp(-dt / p->tau * CF[i])", "1")
BOX = r"""
/* known answer: the same text of a meeting, in a gas at rest in one place. v and side speed as given, state as given; out: nothing moves but by meetings */
void box(int n, double *R, double *v, double *L2, const double *m, double *cf, const double *y, double h, long steps) { static int id[NM]; static double met[NM], V[NM]; for (int i = 0; i < n; i++) { id[i] = i; CF[i] = cf[i]; YI[i] = y[i]; NPU[i] = 0; }
  for (long k = 0; k < steps; k++) TURN(n, id, R, v, m, V, SG, h, L2[i] > 0 ? L2[i] / (R[i] * R[i]) : 0, { L2[i] = R[i] * R[i] * l2; met[i] = 1; }) for (int i = 0; i < n; i++) cf[i] = CF[i]; }
"""
def build(name, so, flags):
    s = change(name, open(W7.BIG + "/" + name.replace("gwp_", "gwp7_")).read()); c, o = BIG + "/" + name.replace("gwp_", "gwp12_"), BIG + "/" + so
    if not (os.path.exists(c) and open(c).read() == s and os.path.exists(o)):
        q = c + str(os.getpid()) + ".c"; open(q, "w").write(s); subprocess.check_call(["clang", "-O3", *flags, "-shared", "-fPIC", "-o", o + str(os.getpid()), q, "-lm"]); os.replace(o + str(os.getpid()), o); os.replace(q, c)
    return C.CDLL(o)
NEW = build("gwp_cluster.c", "cl12.dylib", ["-ffast-math"]), build("gwp_galaxy.c", "gal12.dylib", [])
NEW[0].gwp_run.restype = C.c_long; NEW[1].slow.argtypes, NEW[1].slow.restype = S.NEW[1].slow.argtypes, C.c_long; NEW[1].sg_now.restype = C.POINTER(C.c_double)
for x in NEW:
    x.sct_now.restype = C.c_double; x.books_reset.argtypes = [C.c_ulonglong]; x.th_now.restype = C.POINTER(C.c_int)
    for k in ("tr_now", "node_calm", "node_y", "node_q", "node_n", "al_now", "y_now", "cf_now", "wmx", "warm", "rbr"): getattr(x, k).restype = C.POINTER(C.c_double)
    for k in ("books_lost", "books_thrown", "books_pool"): getattr(x, k).restype = C.c_double
OLD, S.NEW = S.NEW, NEW; f0 = W4.fall; W4.fall = lambda q: f0(0); f0(0)  # nothing in the law of meetings changes with time
OPT = dict(k=50., wb=1e9, rest=0., chain=0., bins=1., frees=1.); TH = (400., 500., 600., 700., 800., 900., 1000., 1200., 1500.)
def law(x, o): p = {**OPT, **o}; put(x, KX=p["k"] * CM2G, WB=p["wb"], REST=p["rest"], CHAIN=p["chain"], BINS=p["bins"], FREES=p["frees"]); x.meet0()
def tell(x, r, m, Rs):
    cf, w, u = (arr(x, k, len(r)) for k in ("cf_now", "wmx", "warm")); sh = lambda k: [float(m[(r < R) & k].sum() / m[r < R].sum()) for R in Rs]
    return dict(Rs=list(Rs), free=sh(cf < .5), hard=[sh(w > z) for z in TH], warmth=[float((m * u)[r < R].sum() / m[r < R].sum()) for R in Rs], **{k.lower(): num(x, k) for k in ("HEAT", "GAIN", "NSOFT", "NBRK", "ODDS")})
def galaxy(foot, M, i, seed=1, nodes=5., equal=0, **o):
    """GWP7's galaxy run (12 histories, passing streams), the meetings in place of the rest. equal: all shells of the galaxy's own region the same charge"""
    law(NEW[1], o); keep = {}; fol, gro = Q.follow, Q.grown
    def follow(s, *z, **y): keep["s"] = s; return fol(s, *z, **y)
    def grown(*z, **y): return gro(*z, **{**y, **(dict(fine=1., n1=1200) if equal else {})})
    Q.follow, Q.grown = follow, grown
    try: p = S.galaxy(foot, M, i, 1., sc=1e7, tau=1e7, vtf=1e6, seed=seed, nodes=nodes)
    finally: Q.follow, Q.grown = fol, gro
    s = keep["s"]; return dict(on=p["on"], worst=p["worst"], at=p["at"], R=p["R"], rr=p["rr"], d=p["d"], g=p["g"], **tell(NEW[1], s.R, s.m, (p["R"] / 4, p["R"] / 2, p["R"])))
def cluster(kind, foot, e, seed=1, nodes=3., **o): law(NEW[0], o); p = S.cluster(kind, foot, e, 1., sc=1e7, tau=1e7, vtf=1e6, seed=seed, nodes=nodes); return dict(q=p["q"], b=p["b"], K=p["K"], done=p["done"], steps=p["steps"], **tell(NEW[0], W5.LAST["r"], W5.LAST["m"], (100., 200., 300., 500., 700.)))
