#!/usr/bin/env python3
"""RAD1 source S-PL, POST HOC A3 copy (AMENDMENTS.md A3): the same dynamics as rad1_pl.py (A2 set-up); arms f_osc0 in
{1e-4, 1e-3} (linear, clip-free) and {0.1, 0.3} (as frozen); the source is recorded four times with u evaluated at
s <= CAP for CAP in (0.999999 as frozen, 0.99, 0.95, 0.85 = the static law's maximum); the dynamics is untouched.
Outputs rad1_pl_A3.out/.json and SCRATCH/plA3/*.npz. Original docstring follows.
RAD1 source S-PL (FROZEN_CRITERIA.md section 4; AMENDMENTS A2): a held law that oscillates. Copy-and-modify of STP1's shell code
(closure_2026_11_22/STP1_stopping_term/stp1_shells_A3.py: forces(), energy(), the kick-drift-kick step and KA-S's
discrete-equilibrium bisection; STP1 untouched). All 500 shells are HELD from the start (no switch), on the discrete
equilibrium of the Plummer law (b = 0.3) out to x_k, Q from 0.01 to Qlaw(x_k) (central fixed charge 0.01 in gravity).
Arms: f_osc0 = eps^2 in {0 (KA-PL), 0.1, 0.3}: every shell kicked outward in phase, v_i = eps sqrt(g_i r_i).
Run T_w = 2 Gyr. The held sector's scalar source sigma_i = u(s)/(4 pi) (run units) is binned onto 320 log bins in
[0.02, 4 x_k] (8-point Gauss-Legendre per bin; s from the sorted held charge, the field's tail beyond the last shell
included) at N_t = 4096 uniform times; also the 160-bin coarse version (pairs merged) for the resolution check.
Usage: nice -n 19 python3 -I -B rad1_pl.py SCRATCH_DIR [NPROC]  -> rad1_pl.out/.json here, histories in SCRATCH_DIR
Units G = a0 = M_b = 1. Cold dark energy is a gravitating field component, never a particle. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
B = 0.3; RC = 0.005; NSH = 500; QIN = 1e-4; ETA = 0.01; SCLIP = 0.999999   # AMENDMENTS A2: held central charge QIN, RC 0.005
NT = 4096; NB = 320; TW_GYR = 2.0; CAPS = (0.999999, 0.99, 0.95, 0.85)
GLX, GLW = np.polynomial.legendre.leggauss(8)
def Mb(r): return r**3 / (r * r + B * B) ** 1.5
def Phib(r): return -1.0 / np.sqrt(r * r + B * B)
def w(s): return -s - np.log1p(-s)
def u(s): return 2 * w(s) - s * s / (1 - s)                 # w - wstar
def Qlaw(r):
    y = Mb(r) / r**2; return r**2 * (-y + np.sqrt(y * y + 4 * y)) / 2

def forces(r, v, dq, Qc, held, stats):                      # copy of STP1's forces() (Gam = gam = 0 branch); A2: Qc is HELD
    n = r.size; o = np.argsort(r, kind="stable"); rs = r[o]; dqs = dq[o]; hs = held[o]
    cg = np.cumsum(dqs) - dqs
    acc_s = -(Mb(rs) + Qc + cg + dqs / 2) / rs**2
    hq = dqs * hs; Sb = Qc + np.cumsum(hq) - hq; Sa = Sb + hq
    sb = Sb / rs**2; sa = Sa / rs**2
    stats["clip"] += int(np.sum((sa > SCLIP) & hs)); stats["heldsteps"] += int(hs.sum())
    sb = np.minimum(sb, SCLIP); sa = np.minimum(sa, SCLIP)
    push = np.where(hs, rs**2 * (w(sa) - w(sb)) / np.where(hs, dqs, 1.0), 0.0)
    a = np.empty(n); a[o] = acc_s + push
    return a

def energy(r, v, dq, Qc, held):                              # copy of STP1's energy()
    o = np.argsort(r); rs = r[o]; dqs = dq[o]; cg = np.cumsum(dqs) - dqs
    KE = 0.5 * float(np.sum(dq * v * v))
    PE = float(np.sum(dqs * (Phib(rs) - Qc / rs))) - float(np.sum(dqs * (cg + dqs / 2) / rs))
    hs = held[o]; EW = 0.0
    rh = rs[hs]; hq = dqs[hs]; S = Qc + np.concatenate([[0.0], np.cumsum(hq)])
    a_ = rh[:-1]; b_ = rh[1:]; mid = 0.5 * (a_ + b_); half = 0.5 * (b_ - a_)
    rr = mid[:, None] + half[:, None] * GLX[None, :]
    sv = np.minimum(S[1:-1, None] / rr**2, SCLIP)
    EW = float(np.sum(half * np.sum(GLW[None, :] * rr**2 * w(sv), axis=1)))
    rcut = math.sqrt(Qc / SCLIP); x_, w_ = np.polynomial.legendre.leggauss(64)      # A2: held field of the central charge inside the first shell
    rin = 0.5 * (rh[0] + rcut) + 0.5 * (rh[0] - rcut) * x_
    EW += float(0.5 * (rh[0] - rcut) * np.sum(w_ * rin**2 * w(np.minimum(Qc / rin**2, SCLIP))))
    St, Rt = S[-1], rh[-1]
    if St < Rt**2:
        nn = np.arange(2, 120); EW += float(Rt**3 * np.sum((St / Rt**2) ** nn / (nn * (2 * nn - 3))))
    return KE, PE, EW

class Binner:
    """bin contents Int_bin u(s(r)) r^2 dr on log bins, s(r) = Q_held(<r)/r^2 from the sorted held shells."""
    def __init__(self, rmin, rmax, nb):
        self.edges = np.geomspace(rmin, rmax, nb + 1)
        a_ = self.edges[:-1]; b_ = self.edges[1:]; self.mid = 0.5 * (a_ + b_); self.half = 0.5 * (b_ - a_)
        self.rg = (self.mid[:, None] + self.half[:, None] * GLX[None, :])
    def __call__(self, r, dq, held):
        rh = np.sort(r[held]); qh = dq[held][np.argsort(r[held])]; cum = QIN + np.concatenate([[0.0], np.cumsum(qh)])   # A2
        idx = np.searchsorted(rh, self.rg.ravel(), side="left")
        s0 = cum[idx].reshape(self.rg.shape) / self.rg**2
        return np.stack([self.half * np.sum(GLW[None, :] * self.rg**2 * u(np.minimum(s0, cap)), axis=1) for cap in CAPS])

def equilibrium(xk):
    Qe = np.geomspace(QIN, Qlaw(xk), NSH + 1); dq = np.diff(Qe); Qc = QIN
    below = Qc + np.concatenate([[0.0], np.cumsum(dq)[:-1]])            # A2: the central charge is held
    def F0(rr):                                              # STP1 KA-S's discrete balance
        sb = np.minimum(below / rr**2, SCLIP); sa = np.minimum((below + dq) / rr**2, SCLIP)
        return rr**2 * (w(sa) - w(sb)) / dq - (Mb(rr) + below + dq / 2) / rr**2
    lo = np.log(np.sqrt((below + dq) / SCLIP) * 1.0000001 + 1e-9); hi = np.log(np.full(NSH, 50.0 * xk))
    for _ in range(200):
        mid = 0.5 * (lo + hi); fm = F0(np.exp(mid)); lo = np.where(fm > 0, mid, lo); hi = np.where(fm > 0, hi, mid)
    return np.exp(0.5 * (lo + hi)), dq, Qc

def run(cfg):
    T0 = time.time()
    xk, f0, tunit = cfg["x_k"], cfg["f_osc0"], cfg["t_unit_Gyr"]
    r0, dq, Qc = equilibrium(xk); r = r0.copy(); held = np.ones(NSH, bool)
    gfull = (Mb(r) + Qc + np.cumsum(dq) - dq / 2) / r**2
    eps = math.sqrt(f0); v = eps * np.sqrt(gfull * r)
    stats = dict(clip=0, heldsteps=0)
    E_osc = 0.5 * float(np.sum(dq * v * v))
    KE0, PE0, EW0 = energy(r, v, dq, Qc, held); E0 = KE0 + PE0 + EW0
    T = TW_GYR / tunit; ts = np.linspace(0.0, T, NT)
    fine = Binner(0.02, 4 * xk, NB)
    hist = np.zeros((len(CAPS), NT, NB)); S_t = np.zeros(NT); KE_t = np.zeros(NT); drift = 0.0; maxdev = 0.0
    a = forces(r, v, dq, Qc, held, stats); t = 0.0; j = 0; step = 0
    while j < NT:
        if t >= ts[j] - 1e-12:
            hh = fine(r, dq, held); hist[:, j, :] = hh; S_t[j] = hh[0].sum(); KE_t[j] = 0.5 * float(np.sum(dq * v * v))
            if j % 64 == 0 or j == NT - 1:
                KE, PE, EW = energy(r, v, dq, Qc, held); drift = max(drift, abs(KE + PE + EW - E0))
            maxdev = max(maxdev, float(np.max(np.abs(r / r0 - 1))))
            j += 1
            continue
        g = (Mb(r) + Qc + np.cumsum(dq[np.argsort(r)])[np.argsort(np.argsort(r))] - dq / 2) / r**2
        dt = ETA * float(np.min(np.minimum(r / (np.abs(v) + 1e-12), np.sqrt(r / np.abs(g)))))
        dt = min(max(dt, 1e-7), 0.5, ts[j] - t if ts[j] > t else 0.5)
        v = v + 0.5 * dt * a; r = r + dt * v
        low = r < RC
        if low.any(): r[low] = 2 * RC - r[low]; v[low] = -v[low]
        t += dt; a = forces(r, v, dq, Qc, held, stats); v = v + 0.5 * dt * a; step += 1
    tag = f"plA3_{cfg['footing']}_{cfg['logMb']:g}_k{cfg['k']}_f{f0:g}"
    np.savez(os.path.join(cfg["scratch"], tag + ".npz"), hist=hist.astype(np.float32), caps=np.array(CAPS), edges=fine.edges, ts=ts, S_t=S_t, KE_t=KE_t)
    return dict(tag=tag, footing=cfg["footing"], logMb=cfg["logMb"], k=cfg["k"], x_k=xk, f_osc0=f0, T_run=T, t_unit_Gyr=tunit,
                E_osc=E_osc, E_drift_abs=drift, drift_over_Eosc=(drift / E_osc if E_osc > 0 else float("nan")), max_dev=maxdev,
                S0=float(S_t[0]), S_min=float(S_t.min()), S_max=float(S_t.max()), S_rms_dev=float(np.std(S_t - S_t[0])),
                KE_end=float(KE_t[-1]), clip_frac=stats["clip"] / max(1, stats["heldsteps"]), steps=step, seconds=round(time.time() - T0, 1),
                held_charge=float(dq.sum()), r0_min=float(r0.min()), r0_max=float(r0.max()))

def main():
    scratch = sys.argv[1]; nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    os.makedirs(scratch, exist_ok=True)
    rrg = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
    st = json.load(open(os.path.join(HERE, "rad1_static.json")))["cells"]
    cfgs = []
    for c in st:
        for f0 in (1e-4, 1e-3, 0.1, 0.3):
            cfgs.append(dict(footing=c["footing"], logMb=c["logMb"], k=c["k"], x_k=c["x_k"], t_unit_Gyr=c["t_unit_Gyr"], f_osc0=f0, scratch=scratch))
    T0 = time.time()
    with Pool(nproc) as pool: rows = pool.map(run, cfgs)
    out = dict(lane="RAD1", source="S-PL", criteria_sha256=open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0], rows=rows)
    kk = [x for x in rows if x["f_osc0"] > 0]
    out["KA_PL"] = dict(drift_over_Eosc_max=max(x["drift_over_Eosc"] for x in kk), drift_pass=bool(all(x["drift_over_Eosc"] <= 0.05 for x in kk)))
    out["KA_PL"]["pass_"] = bool(out["KA_PL"]["drift_pass"])
    lines = []
    for x in rows:
        lines.append(f"[{x['footing']}] log M_b {x['logMb']} k {x['k']} f_osc0 {x['f_osc0']}: T_run {x['T_run']:.1f} E_osc {x['E_osc']:.4f} drift/E_osc {x['drift_over_Eosc']:.2e} "
                     f"max|r/r0-1| {x['max_dev']:.2e} S0 {x['S0']:+.4f} S range [{x['S_min']:+.4f}, {x['S_max']:+.4f}] rms dev {x['S_rms_dev']:.4f} clip {x['clip_frac']:.1e} steps {x['steps']} ({x['seconds']} s)")
    lines.append(f"KA-PL (kicked drift only; the static check is rad1_pl.out): drift/E_osc max {out['KA_PL']['drift_over_Eosc_max']:.2e} (line 0.05) -> {'PASS' if out['KA_PL']['pass_'] else 'FAIL'}")
    lines.append(f"wall {time.time() - T0:.0f} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
    out["log"] = lines
    json.dump(out, open(os.path.join(HERE, "rad1_pl_A3.json"), "w"), indent=1)
    open(os.path.join(HERE, "rad1_pl_A3.out"), "w").write("\n".join(lines) + "\n"); print("\n".join(lines))

if __name__ == "__main__":
    main()
