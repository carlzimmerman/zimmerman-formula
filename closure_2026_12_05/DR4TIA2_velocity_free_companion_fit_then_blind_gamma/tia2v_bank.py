#!/usr/bin/env python3
"""DR4TIA2 stage 1: the simulation bank on the fit half (FROZEN_CRITERIA.md section 3). Velocity-free (tia2v_audit.py).
  python3 -I -B tia2v_bank.py ROUND PART NPARTS      ROUND 1 (Sobol prior), 2 or 3 (weighted normal from the earlier rounds)
Chunks of 250 mocks in work/bank/rR_cCCC.npz (resumable; a SIGTERM finishes the current mock and exits). Prints counts only.
POST HOC, information only. The registered label stays UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Adopts nothing.
"""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import time
import numpy as np
import tia2v_audit
import tia2v_lib as L

N_R = {1: 8000, 2: 4000, 3: 4000}
SEED_R = {1: 20261205900000, 2: 20261205920000, 3: 20261205940000}
CH = 250
BANK = os.path.join(L.WORK, "bank")
LO = np.array([L.BOUNDS[k][0] for k in L.PARAMS]); HI = np.array([L.BOUNDS[k][1] for k in L.PARAMS])


def setup():
    st = L.build_real()
    (o, c, fl, fc), X, R = L.real_observables(st, 0)
    B = L.base_inputs(X, R)
    return st, X, B, o, c


def load_rounds(rs):
    th, s, chi = [], [], []
    for r in rs:
        for i in range(0, N_R[r], CH):
            p = os.path.join(BANK, f"r{r}_c{i // CH:03d}.npz")
            if not os.path.exists(p):
                raise RuntimeError(f"round {r} incomplete: {p}")
            z = np.load(p)
            th.append(z["theta"]); s.append(z["sims"]); chi.append(z["chi2"])
    return np.concatenate(th), np.concatenate(s), np.concatenate(chi)


def weighted_normal(th, chi):
    w = np.exp(-(chi - chi.min()) / 2)
    w /= w.sum()
    mu = (w[:, None] * th).sum(0)
    d = th - mu
    cov = (w[:, None, None] * d[:, :, None] * d[:, None, :]).sum(0)
    return mu, cov * 4.0, w


def tnorm_draw(mu, cov, n, seed):
    rng = np.random.default_rng(seed)
    out = []
    while sum(len(x) for x in out) < n:
        x = rng.multivariate_normal(mu, cov, 4 * n)
        out.append(x[np.all((x >= LO) & (x <= HI), 1)])
    return np.concatenate(out)[:n]


def tnorm_Z(mu, cov, seed):
    x = np.random.default_rng(seed).multivariate_normal(mu, cov, 400000)
    return float(np.mean(np.all((x >= LO) & (x <= HI), 1)))


def proposal(r):
    """the points of round r (deterministic from the earlier rounds' files) and the proposal's description."""
    if r == 1:
        from scipy.stats import qmc
        u = qmc.Sobol(d=len(L.PARAMS), scramble=True, seed=20261205901).random(N_R[1])
        return LO + u * (HI - LO), None
    th, _, chi = load_rounds(range(1, r))
    mu, cov, _ = weighted_normal(th, chi)
    return tnorm_draw(mu, cov, N_R[r], 20261205900 + r), dict(mu=mu, cov=cov, Z=tnorm_Z(mu, cov, 20261205910 + r))


def main():
    r, part, nparts = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    ok, bad = tia2v_audit.audit()
    if not ok:
        raise SystemExit(f"velocity-free audit FAILS: {bad}")
    st, X, B, o, c = setup()
    pts, _ = proposal(r)
    os.makedirs(BANK, exist_ok=True)
    t0 = time.time()
    pct, disk, sw = L.wait_for_machine()
    print(f"round {r} part {part}/{nparts}: {len(pts)} points; machine: memory free {pct:.0f} %, disk {disk:.1f} GB, swap {sw:.0f} MB", flush=True)
    for ci in range(part, (N_R[r] + CH - 1) // CH, nparts):
        p = os.path.join(BANK, f"r{r}_c{ci:03d}.npz")
        if os.path.exists(p):
            continue
        if ci % 2 == part % 2:
            L.wait_for_machine()
        idx = np.arange(ci * CH, min((ci + 1) * CH, N_R[r]))
        sims = np.zeros((len(idx), len(L.OBS_NAMES))); flows = np.zeros((len(idx), len(L.FLOW_NAMES))); chi = np.zeros(len(idx))
        for j, i in enumerate(idx):
            if L.stopping():
                raise SystemExit("SIGTERM: stopping cleanly (finished chunks are kept)")
            v, _, fl, _ = L.simulate(X, L.theta_of(pts[i]), SEED_R[r] + int(i), B)
            sims[j], flows[j] = v, fl
            chi[j] = L.chi2(o, c, v)
        tmp = p + ".tmp.npz"
        np.savez(tmp, theta=pts[idx], sims=sims, flows=flows, chi2=chi, idx=idx)
        os.replace(tmp, p)
        print(f"  chunk {ci} done ({time.time() - t0:.0f} s, max RSS {L.maxrss_gb():.2f} GB)", flush=True)
    print(f"round {r} part {part} finished in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
