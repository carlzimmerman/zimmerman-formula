#!/usr/bin/env python3
"""WEB1 compute stage (FROZEN_CRITERIA.md, committed alone first). Writes one JSON per finished unit to parts/
(git-ignored), so it can be stopped (SIGTERM) and resumed at any time. Disk watchdog: pauses below 15 GB free.
  nice -n 15 python3 -I -B web1_run.py STAGE      STAGE in: controls r1 r2 conv mutate all
Reading 1 (graded): the law of the total inside R_set. Reading 2 (information): the law to every radius.
Footings never pooled. kappa = 1/2 and 5.41 FITTED. Cold dark energy is never a particle. Adopts nothing."""
import json, math, os, shutil, signal, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "4"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import web1_core as C
import web1_harness

PARTS = os.path.join(HERE, "parts"); os.makedirs(PARTS, exist_ok=True)
T0 = time.time()
def P(*a):
    s = " ".join(str(x) for x in a); print(f"[{time.time() - T0:7.0f} s] " + s, flush=True)
CUR_LOCK = [None]
def _term(sig, frm):
    if CUR_LOCK[0] and os.path.exists(CUR_LOCK[0]): os.remove(CUR_LOCK[0])
    P("SIGTERM: exiting; every finished unit is already saved."); sys.exit(3)
def lock(name):
    """per-unit lock so two processes can share the work (execution only)."""
    lp = os.path.join(PARTS, name + ".lock")
    try: os.close(os.open(lp, os.O_CREAT | os.O_EXCL)); CUR_LOCK[0] = lp; return True
    except FileExistsError: return False
def unlock():
    if CUR_LOCK[0] and os.path.exists(CUR_LOCK[0]): os.remove(CUR_LOCK[0])
    CUR_LOCK[0] = None
signal.signal(signal.SIGTERM, _term)
def watchdog():
    while shutil.disk_usage(HERE).free < 15e9:
        P(f"disk watchdog: {shutil.disk_usage(HERE).free / 1e9:.1f} GB free < 15 GB, paused 120 s"); time.sleep(120)
def done(name): return os.path.exists(os.path.join(PARTS, name + ".json"))
def save(name, obj):
    tmp = os.path.join(PARTS, name + ".tmp")
    json.dump(obj, open(tmp, "w"), default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o)); os.replace(tmp, os.path.join(PARTS, name + ".json"))

H = web1_harness.load(); NS = H["NS"]
BINS, NCNT, MJ, SC, A0SI, HC = NS["BINS"], NS["NCNT"], NS["MJ"], NS["SC"], NS["A0"], NS["HC"]
FOOTS = ("canonical", "alt"); DALL, DIMF = 0.095, 0.15; DNB = DALL + 0.5 * DIMF     # CENTRAL corner
EN = {"canonical": 0.000160, "alt": 0.000110}                                       # actual-field reading (Carl 11-12)
EDGES = np.exp(np.linspace(math.log(0.020), math.log(3.0), 13)); PMAT = C.deproj_matrix(EDGES)
MCN = MJ * 10 ** DNB                                                                 # neighbour baryon masses (CENTRAL)
P(f"WEB1 run. harness loaded: {len(BINS)} bins, NCNT {NCNT[0].shape}, KRR1 KA pass {NS['KA_OK']}")

def a0_of(f, mut=1.0): return C.a0_mpc(f) * mut
def e_vec(f, e, mut=1.0): return (0.0, 0.0, e * a0_of(f, mut))

# ---------------- Reading 2 inputs: per-bin annulus counts -> deprojected shells (NFS1's frozen route)
def r2_shells(ib):
    H_ = NCNT[ib]; ann = np.zeros((12, len(MJ)))
    for s in range(len(SC)):
        j = np.searchsorted(EDGES, SC[s]) - 1
        if 0 <= j < 12: ann[j] += H_[s]
    Mann = ann @ MCN; dM = np.linalg.solve(PMAT, Mann)
    pmf = np.abs(ann) / np.maximum(np.abs(ann).sum(1, keepdims=True), 1e-30)
    return dM, pmf, ann
def lens_draw(ib, rng):
    b = BINS[ib]; w, lg = [], []
    for t in (0, 1):
        wg = b["h"][t][0]
        for j in np.where(wg > 0)[0]: w.append(wg[j]); lg.append(HC[j] + DALL + (DIMF if t == 1 else 0.0))
    w = np.array(w) / np.sum(w); return float(lg[rng.choice(len(w), p=w)])

class Templates:
    """lone QUMOND rho_eff(k) per neighbour mass bin (complex64), translated by phases at use."""
    def __init__(self, box, f, e, mut=1.0):
        self.box, self.f, self.e, self.mut, self.T = box, f, e, mut, {}
    def get(self, j):
        if j not in self.T:
            self.T[j] = C.qumond(self.box, [(0, 0, 0)], [MCN[j]], e_vec(self.f, self.e, self.mut)).astype(np.complex64)
        return self.T[j]

def r2_unit(tag, box, tpl, f, e, ib, k, r, mut=1.0, lensc=None):
    """one mock: joint QUMOND vs the linear sum of lone fields, lens-centred flux masses."""
    name = f"R2_{tag}_{f}_e{e:g}_b{ib + 1}_k{k}"
    if done(name) or not lock(name): return
    watchdog(); t = time.time()
    rng = np.random.default_rng(1000 * (ib + 1) + k)                 # the same seeds on every grid / footing / e
    lgL = lens_draw(ib, rng); dM, pmf, _ = r2_shells(ib)
    pos, mb, sg = C.draw_bodies(dM, pmf, MCN, EDGES, rng)
    ML = 10 ** lgL; ev = e_vec(f, e, mut)
    Fj = C.qumond(box, [(0, 0, 0)] + pos, [ML] + [s * MCN[j] for j, s in zip(mb, sg)], ev)
    Mj = C.flux_M(box, Fj, r); del Fj
    key = round(lgL, 4)
    if lensc is not None and key in lensc: Ml = lensc[key]
    else:
        Ml = C.flux_M(box, C.qumond(box, [(0, 0, 0)], [ML], ev), r)
        if lensc is not None: lensc[key] = Ml
    Mn = np.zeros(len(r))
    for p_, j, s in zip(pos, mb, sg):                                   # D3: each body's lone field at its own position
        Mn += C.flux_M(box, C.qumond(box, [p_], [s * MCN[j]], ev), r)
    save(name, dict(f=f, e=e, bin=ib + 1, k=k, lgL=lgL, nbody=len(pos), npos=int(sum(1 for s in sg if s > 0)),
                    mbody=float(sum(s * MCN[j] for j, s in zip(mb, sg))), r=r, M_joint=Mj, M_lens=Ml, M_nb=Mn,
                    L=box.L, N=box.N, sigma=box.sigma, mut=mut, sec=time.time() - t)); unlock()
    P(f"  {name}: lens 10^{lgL:.2f}, {len(pos)} bodies (net {sum(s * MCN[j] for j, s in zip(mb, sg)):+.2e}), "
      f"joint/lin at 0.8 / 2 Mpc {np.interp(0.8, r, Mj) / np.interp(0.8, r, Ml + Mn):.4f} / {np.interp(2.0, r, Mj) / np.interp(2.0, r, Ml + Mn):.4f} [{time.time() - t:.0f} s]")

def run_r2(tag, L, N, foots, es, bins, K, mut=1.0, kind="law"):
    for f in foots:
        for e in es:
            box = C.make_box(L, N, a0_of(f, mut), kind=kind, sigma=max(1.5 * L / N, 0.015))
            tpl = None; lensc = {}
            r = np.geomspace(0.02, 0.42 * L, 72)
            for ib in bins:
                for k in range(K): r2_unit(tag, box, tpl, f, e, ib, k, r, mut, lensc)
            del tpl, box

# ---------------- Reading 1: the law of the total inside R_set (per-body expectation; D1 in DEPARTURES.md)
def r1_geom(f, ib):
    b = BINS[ib]; lg = b["lmG_med"] + DALL + b["fe"] * DIMF; p = H["node"](f, "c", lg)
    rM = NS["rM_Mpc"](10 ** lg, A0SI[f]); return lg, p, rM, p["xset"] * rM, p["xta"] * rM

def run_r1(tag, L, N, foots, es, bins, npos):
    for f in foots:
        for e in es:
            box = C.make_box(L, N, a0_of(f), sigma=0.015)
            for ib in bins:
                name = f"R1_{tag}_{f}_e{e:g}_b{ib + 1}"
                if done(name): continue
                watchdog(); t = time.time()
                lg, p, rM, Rset, rta = r1_geom(f, ib); ML = 10 ** lg; ev = e_vec(f, e)
                r = np.geomspace(0.004, Rset, 40)
                Ml = C.flux_M(box, C.qumond(box, [(0, 0, 0)], [ML], ev), r)
                ins = SC < Rset; n_in = NCNT[ib][ins].sum(0)                 # per-lens excess counts at s < R_set (signed)
                js = [j for j in range(len(MJ)) if abs(n_in[j]) > 0]
                rng = np.random.default_rng(7 + ib)
                U = rng.normal(size=(npos, 3)); U /= np.linalg.norm(U, axis=1)[:, None]
                RAD = Rset * rng.random(npos) ** (1 / 3); PS = [tuple(U[i] * RAD[i]) for i in range(npos)]
                dMj = {}
                for j in js:
                    acc = np.zeros(len(r))
                    for ps in PS:
                        Mjt = C.flux_M(box, C.qumond(box, [(0, 0, 0), ps], [ML, MCN[j]], ev), r)
                        d = math.sqrt(sum(x * x for x in ps))
                        acc += Mjt - Ml - MCN[j] * C.gauss_frac_inside(r, d, box.sigma)
                    dMj[int(j)] = acc / npos
                dM = sum(n_in[j] * dMj[j] for j in js) if js else np.zeros(len(r))
                save(name, dict(f=f, e=e, bin=ib + 1, lg=lg, Rset=Rset, rta=rta, x_set=p["xset"], mode=p["mode"], r=r,
                                M_lens=Ml, n_in=n_in, js=js, dMj={str(k_): v for k_, v in dMj.items()}, dM=dM,
                                m_in=float((n_in * MCN).sum()), L=L, N=N, npos=npos, sec=time.time() - t))
                P(f"  {name}: log M_b {lg:.3f}, R_set {Rset * 1e3:.0f} kpc, excess baryons inside {float((n_in * MCN).sum()):+.3e} "
                  f"({float((n_in * MCN).sum()) / ML:+.4f} of the lens), law mass inside {Ml[-1]:.3e}, delta M {dM[-1]:+.3e} "
                  f"({dM[-1] / Ml[-1]:+.5f}) [{time.time() - t:.0f} s]")

# ---------------- controls
def controls():
    out = {}
    from importlib import util as _u
    spec = _u.spec_from_file_location("efg1_core", os.path.join(os.path.dirname(web1_harness.EFG), "efg1_core.py"))
    EC = _u.module_from_spec(spec); spec.loader.exec_module(EC)
    for (L, N, lo, hi, nm) in ((24.0, 512, 0.3, 2.7, "R2grid"), (1.5, 256, 0.03, 0.2, "R1grid")):
        for f in FOOTS:
            for e in (0.0, EN[f]):
                sig = max(1.5 * L / N, 0.015) if nm == "R2grid" else 0.015
                box = C.make_box(L, N, a0_of(f), sigma=sig); M = 10 ** 10.7; r = np.geomspace(lo, hi, 16)
                Mg = C.flux_M(box, C.qumond(box, [(0, 0, 0)], [M], e_vec(f, e)), r)
                rM = math.sqrt(C.G * M / a0_of(f)); fr = C.gauss_frac_inside(r, 0.0, sig)
                Ma = np.array([M * fr[i] * float(np.atleast_1d(EC.Meff(r[i] / (rM * math.sqrt(fr[i])), e))[0]) for i in range(len(r))])
                dev = float(np.max(np.abs(Mg / Ma - 1)))
                out[f"K1|{nm}|{f}|e{e:g}"] = dict(dev=dev, pass_=dev <= 0.03)
                P(f"K1 {nm} {f} e {e:g}: max |grid / analytic - 1| over {lo}-{hi} Mpc = {dev:.4f} -> {'PASS' if dev <= 0.03 else 'FAIL'}")
    # K2: Newton, exact superposition (G11a mock, bin 2, and the G13a cluster mock)
    L, N = 24.0, 512
    box = C.make_box(L, N, a0_of("canonical"), kind="newton", sigma=max(1.5 * L / N, 0.015)); r = np.geomspace(0.05, 0.42 * L, 40)
    rng = np.random.default_rng(2002); lgL = lens_draw(1, rng); dM, pmf, _ = r2_shells(1)
    pos, mb, sg = C.draw_bodies(dM, pmf, MCN, EDGES, rng); ML = 10 ** lgL
    Mj = C.flux_M(box, C.qumond(box, [(0, 0, 0)] + pos, [ML] + [s * MCN[j] for j, s in zip(mb, sg)]), r)
    Ml = C.flux_M(box, C.qumond(box, [(0, 0, 0)], [ML]), r); Mn = np.zeros(len(r))
    for p_, j, s in zip(pos, mb, sg): Mn += C.flux_M(box, C.qumond(box, [p_], [s * MCN[j]]), r)
    k2a = float(np.max(np.abs(Mj - Ml - Mn)) / np.max(np.abs(Mj)))
    rng = np.random.default_rng(1313); Mc = 10 ** 14.3
    cp = []; cm = []
    for _ in range(20):
        u = rng.normal(size=3); u /= np.linalg.norm(u); cp.append(tuple(u * 3.0 * rng.random() ** (1 / 3))); cm.append(10 ** rng.uniform(11, 13))
    Mjc = C.flux_M(box, C.qumond(box, [(0, 0, 0)] + cp, [Mc] + cm), r)
    Mlc = C.flux_M(box, C.qumond(box, [(0, 0, 0)], [Mc]), r) + sum(C.flux_M(box, C.qumond(box, [p_], [m_]), r) for p_, m_ in zip(cp, cm))
    k2b = float(np.max(np.abs(Mjc - Mlc)) / np.max(np.abs(Mjc)))
    # the same cluster mock under the law (information: size of the cross term a law would add around a cluster)
    boxL = C.make_box(L, N, a0_of("canonical"), sigma=max(1.5 * L / N, 0.015))
    Mjl = C.flux_M(boxL, C.qumond(boxL, [(0, 0, 0)] + cp, [Mc] + cm), r)
    Mll = C.flux_M(boxL, C.qumond(boxL, [(0, 0, 0)], [Mc]), r) + sum(C.flux_M(boxL, C.qumond(boxL, [p_], [m_]), r) for p_, m_ in zip(cp, cm))
    out["K2"] = dict(g11a_mock=k2a, g13a_mock=k2b, nbody=len(pos), pass_=k2a <= 1e-8 and k2b <= 1e-8)
    out["info_cluster_law_cross"] = dict(r=r, ratio=Mjl / Mll)
    P(f"K2 Newton: G11a mock ({len(pos)} bodies) max |joint - linear| / max|joint| {k2a:.1e}; G13a cluster mock {k2b:.1e} -> {'PASS' if out['K2']['pass_'] else 'FAIL'}")
    P("info: cluster mock under the law, joint / linear flux mass at 0.5, 1, 2, 3 Mpc: " + ", ".join(f"{np.interp(x, r, Mjl / Mll):.4f}" for x in (0.5, 1, 2, 3)))
    save("controls", out)

KM = 6                                                                              # D4: frozen fallback K = 6
if __name__ == "__main__":
    st = sys.argv[1] if len(sys.argv) > 1 else "all"
    if st in ("controls", "all") and not done("controls"): controls()
    if st in ("r1", "all"):
        for f in FOOTS:
            run_r1("main", 1.5, 256, (f,), (EN[f],), range(4), 12)
            run_r1("main", 1.5, 256, (f,), (0.0,), range(4), 4)
    if st in ("r2", "all"):
        for f in (FOOTS[::-1] if os.environ.get("WEB1_REV") else FOOTS):
            run_r2("main", 24.0, 512, (f,), (EN[f], 0.0), range(4), KM)
    if st in ("conv", "all"):
        run_r2("n384", 24.0, 384, ("canonical",), (EN["canonical"],), (1, 3), KM)
        run_r2("l32", 32.0, 576, ("canonical",), (EN["canonical"],), (1, 3), KM)
        run_r1("n192", 1.5, 192, ("canonical",), (EN["canonical"],), range(4), 12)
    if st in ("mutate", "all"):
        run_r2("mut", 24.0, 512, ("canonical",), (EN["canonical"],), (1,), KM, mut=10.0)
    P("stage done.")
